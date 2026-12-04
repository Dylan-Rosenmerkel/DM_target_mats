"""dmchain stages. Each stage: run(spec, ws) -> dict of outputs (paths relative to the workspace). Contracts between stages are files:

structure.json   {symbols, cell, scaled_positions, volume_A3, mass_eV, density_g_cm3, formula, n_atoms, source}
response.npz     elf_repro format: omega, q_c, weights, qG_n, elf_n, elf0_n, eps_lf_n, eps_nolf_n, gap_dft, eshift, egap, eta, K, ecut, nq
*.mrp.h5         dmtargets material response package (src/dmtargets/material_response.py)
*_lq.mrp.h5      the package with the large-q impulse-approximation tail (large_q stage); preferred downstream when present
ccdarksens/      rate CSVs (CCDarkSens contract), P(n_e|E) tables, material card, scan-config skeleton
limits.json      CCDarkSens C++ upper limits sigma_UL(m_chi) per analysis, mediator and ionization variant (+ limits.png)
"""
from __future__ import annotations

try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json
import os
import subprocess
import sys

import numpy as np

from . import spec as S

STAGES = ['structure', 'relax', 'validate', 'assess', 'gw', 'response', 'package', 'soc', 'large_q', 'ionization', 'transport', 'ccdarksens', 'limits']
_UP = ('structure', 'relax', 'validate', 'response')
DEPENDS = {'structure': ('structure',), 'relax': ('structure', 'relax'), 'validate': ('structure', 'relax', 'validate'),
           # assess / gw decide the response gap target; they are 'soft' (dmchain.__main__.SOFT): rerunning them makes the downstream
           # stages stale only if the gap target changes, so finished workspaces are not recomputed for nothing
           'assess': ('structure', 'relax', 'validate', 'response', 'assess', 'gw'),
           'gw': ('structure', 'relax', 'validate', 'response', 'assess', 'gw'),
           'response': _UP,
           'package': _UP + ('package', 'material'),
           'soc': _UP + ('soc',),
           'large_q': _UP + ('package', 'material', 'soc', 'large_q'),
           'ionization': _UP + ('package', 'material', 'large_q', 'ionization'),
           'transport': _UP + ('package', 'material', 'large_q', 'ionization', 'transport'),
           'ccdarksens': _UP + ('package', 'material', 'soc', 'large_q', 'ionization', 'ccdarksens'),
           'limits': _UP + ('package', 'material', 'soc', 'large_q', 'ionization', 'transport', 'ccdarksens', 'limits')}
MPI_STAGES = {'relax', 'validate', 'gw', 'response', 'soc'}
OPTIONAL = {'relax', 'validate', 'assess', 'gw', 'soc', 'large_q', 'ionization', 'transport', 'limits'}             # skipped unless <stage>.enabled is true


# ------------------------------------------------------------------ structure
def run_structure(spec, ws):
    sys.path.insert(0, os.path.join(S.REPO, 'src'))
    from dmtargets.material_response import cell_props
    at = S.build_structure(spec)
    vol, mass_eV, rho, formula, nat = cell_props(at)
    out = dict(symbols=at.get_chemical_symbols(), cell=np.asarray(at.cell).tolist(), scaled_positions=at.get_scaled_positions().tolist(),
               pbc=[bool(v) for v in at.pbc], volume_A3=vol, mass_eV=mass_eV, density_g_cm3=rho, formula=formula, n_atoms=nat,
               source=json.dumps(spec['structure']))
    json.dump(out, open(os.path.join(ws, 'structure.json'), 'w'), indent=1)
    return {'structure': 'structure.json'}


def atoms_from_ws(ws, relaxed=True):
    """Structure for the downstream stages: structure_relaxed.json if the relax stage ran (and relaxed=True), else structure.json."""
    from ase import Atoms
    f = os.path.join(ws, 'structure_relaxed.json')
    d = json.load(open(f if (relaxed and os.path.exists(f)) else os.path.join(ws, 'structure.json')))
    at = Atoms(d['symbols'], cell=d['cell'], scaled_positions=d['scaled_positions'], pbc=d['pbc'])
    return to_primitive(at)


def to_primitive(at, symprec=1e-3):
    """Primitive cell if it has fewer atoms (e.g. a hexagonal-setting R-3m cell from COD: 15 -> 5 atoms, ~27x cheaper full
    diagonalisation); otherwise the input unchanged, so cells that are already primitive keep their orientation and k-grids."""
    import spglib
    from ase import Atoms
    cell, pos, num = spglib.standardize_cell((at.cell[:], at.get_scaled_positions(), at.numbers), to_primitive=True,
                                             no_idealize=True, symprec=symprec) or (None, None, None)
    if cell is None or len(num) >= len(at):
        return at
    return Atoms(numbers=num, cell=cell, scaled_positions=pos, pbc=True)


# ------------------------------------------------------------------ relax (optional; MPI)
def _ref_positions(rx):
    """Measured internal coordinates for the autorelax comparison: relax.reference_structure = a structure spec (same forms as
    spec.structure) whose scaled positions are compared atom by atom; None if not given."""
    if not rx.get('reference_structure'):
        return None
    return S.build_structure({'structure': rx['reference_structure']}).get_scaled_positions().tolist()


def run_relax(spec, ws):
    """Relax the input structure with spec.relax.xc: mode 'z' (internal coordinates, cell fixed) or 'cell' (cell + internal; stress,
    FrechetCellFilter), or mode 'auto' (dftkit.autorelax: cutoff/k convergence, several functionals, z and cell, restartable, symmetry
    and optional rattle checks; options in spec.relax.auto, reference lattice in spec.relax.reference_cellpar). Symmetry is kept (FixSymmetry). Writes structure_relaxed.json (used by all later stages) and relax.json.
    Functional choice: r2SCAN / PBEsol reproduce the measured SrSn2As2 internal coordinates to ~1 sigma, PBE is 2x off (T7)."""
    sys.path.insert(0, os.path.join(S.REPO, 'src'))
    from ase.constraints import FixSymmetry
    from ase.filters import FrechetCellFilter
    from ase.optimize import BFGS
    from gpaw import GPAW, PW, FermiDirac
    from gpaw.mpi import world
    from dftkit.gpaw_gap import XC
    from dmtargets.material_response import cell_props
    rx = spec['relax']
    at = atoms_from_ws(ws, relaxed=False)
    at0 = at.copy()
    if rx['mode'] == 'auto':                                   # dftkit.autorelax: convergence ladder, multi-functional, restartable
        from dftkit.autorelax import autorelax
        rep, at = autorelax(at, os.path.join(ws, 'autorelax'), dict(rx.get('auto') or {}, reference=rx.get('reference_cellpar'),
                                                                     reference_positions=_ref_positions(rx)))
        vol, mass_eV, rho, formula, nat = cell_props(at)
        if world.rank == 0:
            json.dump(dict(symbols=at.get_chemical_symbols(), cell=np.asarray(at.cell).tolist(), scaled_positions=at.get_scaled_positions().tolist(),
                           pbc=[bool(v) for v in at.pbc], volume_A3=vol, mass_eV=mass_eV, density_g_cm3=rho, formula=formula, n_atoms=nat,
                           source=json.dumps({'relaxed_from': spec['structure'], 'autorelax_chosen': rep['chosen']})),
                      open(os.path.join(ws, 'structure_relaxed.json'), 'w'), indent=1)
            json.dump({k: v for k, v in rep.items() if k != 'config'}, open(os.path.join(ws, 'relax.json'), 'w'), indent=1, default=float)
        return {'structure_relaxed': 'structure_relaxed.json', 'relax': 'relax.json', 'chosen': rep['chosen'],
                'symmetry_kept': rep['symmetry_kept']}
    ecut = max(rx['ecut'], 800) if rx['mode'] == 'cell' else rx['ecut']
    at.calc = GPAW(mode=PW(ecut), xc=XC.get(rx['xc'], rx['xc']), kpts={'size': tuple(rx['kpts']), 'gamma': True},
                   occupations=FermiDirac(rx['smearing']), txt=os.path.join(ws, 'relax.txt'))
    at.set_constraint(FixSymmetry(at))
    opt = BFGS(FrechetCellFilter(at) if rx['mode'] == 'cell' else at, logfile=os.path.join(ws, 'relax.log'))
    opt.run(fmax=rx['fmax'], steps=300)
    at.set_constraint()
    vol, mass_eV, rho, formula, nat = cell_props(at)
    disp = (at.get_scaled_positions() - at0.get_scaled_positions() + 0.5) % 1.0 - 0.5
    rel = dict(xc=rx['xc'], mode=rx['mode'], steps=opt.nsteps, fmax=float(np.abs(at.get_forces()).max()),
               cellpar_in=[float(v) for v in at0.cell.cellpar()], cellpar_out=[float(v) for v in at.cell.cellpar()],
               max_displacement_A=float(np.abs(disp @ np.asarray(at.cell)).max()))
    if world.rank == 0:
        json.dump(dict(symbols=at.get_chemical_symbols(), cell=np.asarray(at.cell).tolist(), scaled_positions=at.get_scaled_positions().tolist(),
                       pbc=[bool(v) for v in at.pbc], volume_A3=vol, mass_eV=mass_eV, density_g_cm3=rho, formula=formula, n_atoms=nat,
                       source=json.dumps({'relaxed_from': spec['structure'], 'relax': rx})),
                  open(os.path.join(ws, 'structure_relaxed.json'), 'w'), indent=1)
        json.dump(rel, open(os.path.join(ws, 'relax.json'), 'w'), indent=1)
    return {'structure_relaxed': 'structure_relaxed.json', 'relax': 'relax.json'}


# ------------------------------------------------------------------ validate (optional; MPI): multi-functional SOC gaps vs experiment
def _use_setups(path):
    if path:
        from gpaw import setup_paths
        if path == 'gpaw_data':          # the setups shipped with the gpaw-data pip package, wherever it is installed
            import gpaw_data
            path = os.path.join(os.path.dirname(gpaw_data.__file__), 'setups')
        setup_paths.insert(0, dmt_expand(path))


def _reusable_gpw(gpw, atoms, kpts):
    """True if gpw is a complete SCF of these atoms on this k-grid (a validate stage killed after its SCF can skip it on restart)."""
    if not os.path.exists(gpw):
        return False
    try:
        from gpaw import GPAW
        c = GPAW(gpw, txt=None)
        k = getattr(getattr(c, 'params', None), 'kpts', None)          # new GPAW: InputParameters.kpts = MonkhorstPack(size=...)
        if k is None:
            k = c.parameters.get('kpts', {})
        size = getattr(k, 'size', None)
        if size is None:
            size = k.get('size', ()) if isinstance(k, dict) else k
        size = tuple(int(x) for x in size)
        same = (len(c.atoms) == len(atoms) and np.allclose(c.atoms.cell, atoms.cell, atol=1e-6)
                and np.allclose(c.atoms.get_scaled_positions(), atoms.get_scaled_positions(), atol=1e-6) and size == tuple(kpts))
        if same:
            print(f'validate: reusing {os.path.basename(gpw)}', flush=True)
        return bool(same)
    except Exception as e:                       # noqa: BLE001  (truncated or foreign file: redo the SCF)
        print(f'validate: not reusing {os.path.basename(gpw)} ({type(e).__name__})', flush=True)
        return False


def _edge_char_at(gpw, k_vbm, k_cbm):
    """Band-edge orbital character (dftkit.gpaw_gap.edge_character) at the VBM and CBM k-points of a validate SCF; None on failure."""
    try:
        from gpaw import GPAW
        from dftkit.gpaw_gap import edge_character
        c0 = GPAW(gpw, txt=None)
        nb = int(round(c0.get_number_of_electrons())) // 2 + 12
        c = c0.fixed_density(kpts=np.array([k_vbm, k_cbm]), symmetry='off', nbands=nb + 8, convergence={'bands': nb}, maxiter=400,
                             txt=gpw.replace('.gpw', '_edgechar.txt'))
        return edge_character(c, nb=nb)
    except Exception as e:                                   # noqa: BLE001  (diagnostic only: never fail validation on it)
        print(f'validate: edge character skipped ({type(e).__name__}: {e})', flush=True)
        return None


def run_validate(spec, ws):
    """SOC band gaps with each functional in validate.functionals, same structure as the response:
    pbe / r2scan: SCF on validate.kpts, SOC on the high-symmetry points of the cell (ASE bandpath special points) + 3^3 cubes;
    tb09: SCF grid (fixed_density loses the TB09 potential); hse06: SCF grid (hse_kpts) + SOC, corrected for off-grid band edges with the
    r2scan (else pbe) difference between its point-set gap and its gap restricted to the same grid. -> validation.json (meV, vs expt)."""
    sys.path.insert(0, os.path.join(S.REPO, 'src'))
    from gpaw import GPAW, PW, FermiDirac
    from gpaw.mpi import world
    from gpaw.spinorbit import soc_eigenstates
    from dftkit.gpaw_gap import robust_scf, soc_gap, kset_around
    v = spec['validate']
    at = atoms_from_ws(ws)
    pts = {k: tuple(float(x) for x in p) for k, p in at.cell.bandpath(npoints=0).special_points.items()}
    lab, kset = kset_around(pts, d=0.02, n=1)
    res = {'expt_gap_eV': v['expt_gap_eV'], 'special_points': list(pts), 'gaps': {}}

    def grid_gap(calc):
        nel = int(round(calc.get_number_of_electrons())); e = soc_eigenstates(calc).eigenvalues()
        return float(e[:, nel].min() - e[:, nel - 1].max())

    gridref = {}
    for xc in v['functionals']:
        _use_setups(v['setup_paths'].get(xc))
        if xc in ('pbe', 'r2scan', 'pbesol', 'scan'):
            gpw = os.path.join(ws, f'validate_{xc}.gpw')
            done = os.path.join(ws, f'validate_{xc}_gap.json')     # per-functional checkpoint: a restarted stage (container reset)
            if os.path.exists(done):                               # resumes instead of redoing hours of SCF + band work
                c = json.load(open(done)); res['gaps'][xc] = c['gap']; gridref[xc] = tuple(c['gridref']); continue
            if not _reusable_gpw(gpw, at, v['kpts']):
                robust_scf(at, xc, gpw, kpts=tuple(v['kpts']))
            r = soc_gap(gpw, kset, lab)
            res['gaps'][xc] = dict(indirect=r['indirect'], direct=r['direct'], vbm_at=r['vbm_at'], cbm_at=r['cbm_at'], method='points+cubes',
                                   k_vbm=r['k'][r['labels'].index(r['vbm_at'])], k_cbm=r['k'][r['labels'].index(r['cbm_at'])])
            res['gaps'][xc]['edge_char'] = _edge_char_at(gpw, res['gaps'][xc]['k_vbm'], res['gaps'][xc]['k_cbm'])
            g_hse = None
            if 'hse06' in v['functionals'] and r['indirect'] > 0:   # its gap on the HSE grid, now, before another functional's setups
                b = at.copy()                                       # are put first on the setup path (rereading later mixes setups)
                b.calc = GPAW(gpw, txt=None).fixed_density(kpts={'size': tuple(v['hse_kpts']), 'gamma': True}, symmetry='off')
                g_hse = grid_gap(b.calc)
            gridref[xc] = (r['indirect'], g_hse)
            if world.rank == 0:
                json.dump({'gap': res['gaps'][xc], 'gridref': list(gridref[xc])}, open(done + '.tmp', 'w'), default=float)
                os.replace(done + '.tmp', done)
            world.barrier()
        elif xc == 'tb09':
            gpw = os.path.join(ws, 'validate_tb09.gpw')
            done = os.path.join(ws, 'validate_tb09_gap.json')       # checkpoint, as for the other functionals (container resets)
            if os.path.exists(done):
                res['gaps'][xc] = json.load(open(done))['gap']; continue
            calc = None
            if _reusable_gpw(gpw, at, v['kpts']):                   # SCF finished before a reset: reuse it (mode='all', see below)
                try:
                    calc = GPAW(gpw, txt=None); grid_gap(calc)
                    print('validate: reusing validate_tb09.gpw', flush=True)
                except Exception as e:                              # noqa: BLE001  (unreadable / no wave functions: redo the SCF)
                    print(f'validate: tb09 gpw not reusable ({type(e).__name__}: {e})', flush=True); calc = None
            if calc is None:
                calc = robust_scf(at, 'tb09', gpw, kpts=tuple(v['kpts']), mode_all=True)
            res['gaps'][xc] = dict(indirect=grid_gap(calc), method=f"SCF grid {v['kpts']}")
            try:                                                    # band-edge character on the SCF grid (for dmchain.assess)
                from dftkit.gpaw_gap import edge_character
                res['gaps'][xc]['edge_char'] = edge_character(calc)
            except Exception as e:                                  # noqa: BLE001  (diagnostic only: never fail validation on it)
                print(f'validate: tb09 edge character skipped ({type(e).__name__}: {e})', flush=True)
            if world.rank == 0:
                json.dump({'gap': res['gaps'][xc]}, open(done + '.tmp', 'w'), default=float); os.replace(done + '.tmp', done)
            world.barrier()
        elif xc == 'hse06':
            a = at.copy()
            a.calc = GPAW(mode=PW(v['hse_ecut']), xc='HSE06', kpts={'size': tuple(v['hse_kpts']), 'gamma': True}, nbands='150%',
                          occupations=FermiDirac(0.05), convergence={'density': 1e-6, 'eigenstates': 1e-8},
                          txt=os.path.join(ws, 'validate_hse06.txt'))
            a.get_potential_energy()
            g = grid_gap(a.calc); corr = None
            ref = next((x for x in ('r2scan', 'pbe') if x in gridref and gridref[x][1] is not None), None)
            if ref and gridref[ref][0] > 0 and gridref[ref][1] is not None:   # reference must be gapped for the dispersion correction
                corr = gridref[ref][0] - gridref[ref][1]
            res['gaps'][xc] = dict(grid=g, indirect=g + (corr or 0.0), off_grid_correction=corr, correction_from=ref,
                                   method=f"SCF grid {v['hse_kpts']}")
        else:
            raise ValueError(f'validate: functional {xc!r} not supported')
    if v['expt_gap_eV']:
        for xc, d in res['gaps'].items():
            d['error_meV'] = 1e3 * (d['indirect'] - v['expt_gap_eV']); d['rel_error'] = d['indirect'] / v['expt_gap_eV'] - 1
    if world.rank == 0:
        json.dump(res, open(os.path.join(ws, 'validation.json'), 'w'), indent=1)
        for f in os.listdir(ws):
            if f.startswith('validate_') and (f.endswith('.gpw') or f.endswith('_gap.json')):
                os.remove(os.path.join(ws, f))
    return {'validation': 'validation.json'}


def _explicit_gap(spec):
    t = spec['response']['gap_target_eV']
    return float(t) if isinstance(t, (int, float)) and not isinstance(t, bool) else None


def run_assess(spec, ws):
    """Decide how far the computed gap can be trusted and whether GW must run (dmchain.assess). Runs twice in effect: before gw
    (decision) and, via run_gw, again after it (final gap). -> assess.json"""
    from .assess import assess_gap
    try:
        from gpaw.mpi import world
    except ImportError:
        class world: rank = 0                                # noqa: N801  (assess runs without GPAW too)
    val = json.load(open(os.path.join(ws, 'validation.json'))) if os.path.exists(os.path.join(ws, 'validation.json')) else {'gaps': {}}
    fg = os.path.join(ws, 'gw.json')
    gwr = json.load(open(fg)) if os.path.exists(fg) else None
    t = spec['response']['gap_target_eV']
    res = assess_gap(val['gaps'], expt_gap=spec['validate'].get('expt_gap_eV'), explicit_target=_explicit_gap(spec),
                     gw_mode=(spec.get('gw') or {}).get('enabled', False), gw_result=gwr if gwr and not gwr.get('skipped') else None)
    if isinstance(t, dict):                                  # from_validation: the user chose a functional; record, do not override
        res['reasons'].append(f"response.gap_target_eV = {t}: the response uses that functional's gap, not the assessed one")
    if world.rank == 0:
        json.dump(res, open(os.path.join(ws, 'assess.json'), 'w'), indent=1, default=float)
    print('[assess] ' + res['decision'] + (f" gap {res['gap_target_eV']:.3f} eV" if res.get('gap_target_eV') is not None else '')
          + ' | ' + '; '.join(res['reasons']), flush=True)
    return {'assess': 'assess.json', 'decision': res['decision'], 'run_gw': res['run_gw']}


def _label_to_k(label, pts):
    """'G-0.020,+0.020,+0.000' -> special point G + offset (crystal coordinates), the labels of dftkit.gpaw_gap.kset_around."""
    import re
    m = re.match(r'^(.*?)([+-]\d+\.\d+,[+-]\d+\.\d+,[+-]\d+\.\d+)?$', label)
    base = np.array(pts[m.group(1)], float)
    return base + (np.array([float(x) for x in m.group(2).split(',')]) if m.group(2) else 0.0)


def run_gw(spec, ws):
    """G0W0@PBE + SOC band gap, run when assess asks for it (gw.enabled 'auto') or always (true). Method as dft/SrSn2As2/gw_run.py
    (C2DB recipe): scalar PBE ground state with many bands; one-shot G0W0 quasiparticle corrections for nwin bands either side of the
    gap at the grid k-points nearest the validate PBE band edges; SOC diagonalised on the GW-corrected bands; the GW-minus-PBE change
    of that SOC gap is added to the validate PBE+SOC edge gap (which locates off-grid edges). Band-edge characters of PBE vs GW flag a
    reversed band order (one-shot GW on inverted states is then at its limit). -> gw.json; then assess.json is updated."""
    sys.path.insert(0, os.path.join(S.REPO, 'src'))
    from gpaw import GPAW, PW, FermiDirac
    from gpaw.mpi import world
    from dftkit.gpaw_gap import gpaw_parallel, edge_character
    from .assess import ordering_swapped
    fa = os.path.join(ws, 'assess.json')
    a = json.load(open(fa)) if os.path.exists(fa) else {'run_gw': False, 'reasons': ['no assess.json (assess disabled)']}
    out = os.path.join(ws, 'gw.json')
    if not a.get('run_gw'):
        if world.rank == 0:
            json.dump({'skipped': True, 'reason': 'assess did not ask for GW: ' + '; '.join(a.get('reasons', []))}, open(out, 'w'), indent=1)
        return {'gw': 'gw.json', 'skipped': True}
    g = spec['gw']; Ha, Bohr = 27.211386245988, 0.529177210903
    at = atoms_from_ws(ws)
    val = json.load(open(os.path.join(ws, 'validation.json')))
    ref = 'pbe' if 'pbe' in val['gaps'] else next(x for x in ('r2scan',) if x in val['gaps'])
    pts = {k: tuple(float(x) for x in p) for k, p in at.cell.bandpath(npoints=0).special_points.items()}
    gv = val['gaps'][ref]
    kv = np.array(gv.get('k_vbm') or _label_to_k(gv['vbm_at'], pts)); kc = np.array(gv.get('k_cbm') or _label_to_k(gv['cbm_at'], pts))
    if g.get('kpts'):
        K = tuple(int(x) for x in g['kpts'])
    else:
        rec = 2 * np.pi * np.linalg.norm(at.cell.reciprocal(), axis=1)
        K = tuple(int(max(1, np.ceil(x / g['kspacing_invA']))) for x in rec)
    _use_setups(g.get('setup_path'))
    gs = os.path.join(ws, f'gw_gs_k{"x".join(map(str, K))}.gpw')
    if not os.path.exists(gs):
        b = at.copy()
        b.calc = GPAW(mode=PW(g['ecut_gs']), xc='PBE', kpts={'size': K, 'gamma': True}, occupations=FermiDirac(0.01),
                      convergence={'density': 1e-6}, txt=gs.replace('.gpw', '.txt'), **gpaw_parallel())
        b.get_potential_energy()
        npw = b.get_volume() / Bohr ** 3 * (2 * g['ecut_gw'] / Ha) ** 1.5 / (6 * np.pi ** 2)   # plane waves at ecut_gw
        b.calc.diagonalize_full_hamiltonian(nbands=int(g['nb_mult'] * npw), expert=True)
        b.calc.write(gs + '.tmp', mode='all')
        if world.rank == 0:
            os.replace(gs + '.tmp', gs)
        world.barrier()
    calc = GPAW(gs, txt=None, parallel={'domain': 1})
    nocc = int(round(calc.get_number_of_electrons())) // 2
    b0, b1 = nocc - g['nwin'], nocc + g['nwin']
    kd = calc.wfs.kd; bzk = kd.bzk_kc

    def ibz_of(k):
        d = bzk - k; d -= np.round(d)
        return int(kd.bz2ibz_k[int(np.argmin(np.linalg.norm(d, axis=1)))])
    kidx = sorted({ibz_of(kv), ibz_of(kc)})
    from gpaw.response.g0w0 import G0W0
    kw = dict(bands=(b0, b1), kpts=kidx, ecut=g['ecut_gw'], ecut_extrapolation=False, filename=os.path.join(ws, 'g0w0'),
              integrate_gamma='sphere', nblocksmax=True)
    if g.get('ppa', True):
        kw['ppa'] = True
    else:
        kw['frequencies'] = {'type': 'nonlinear', 'domega0': 0.025, 'omega2': 10.0}
    cwd = os.getcwd(); os.chdir(ws)                                    # G0W0 writes its per-q cache (qcache_*/) in the cwd
    try:
        r = G0W0(gs, **kw).calculate()
    finally:
        os.chdir(cwd)
    qp, eks = np.asarray(r['qp'])[0], np.asarray(r['eps'])[0]          # (selected k, band window)
    nibz = len(calc.get_ibz_k_points())
    e = np.array([[calc.get_eigenvalues(kpt=k, spin=0) for k in range(nibz)]])
    e_gw = e.copy()
    for j, k in enumerate(kidx):
        dq = qp[j] - eks[j]
        e_gw[0, k, b0:b1] += dq
        e_gw[0, k, :b0] += dq[nocc - b0 - 1]                           # deeper valence bands: rigid VBM shift
        e_gw[0, k, b1:] += dq[nocc - b0]                               # higher conduction bands: rigid CBM shift
    bzsel = [int(kd.ibz2bz_k[k]) for k in kidx]
    n2 = min(nocc + 20, calc.get_number_of_bands())
    from gpaw.spinorbit import soc_eigenstates
    soc_gap_ = {}
    for lab, ee in (('pbe', e), ('gw', e_gw)):
        E = soc_eigenstates(calc, n1=0, n2=n2, eigenvalues=ee[:, :, :n2]).eigenvalues()
        vb = max(E[i, 2 * nocc - 1] for i in bzsel); cb = min(E[i, 2 * nocc] for i in bzsel)
        soc_gap_[lab] = float(cb - vb)
    ch = {}
    for lab, ee in (('pbe', e), ('gw', e_gw)):
        try:
            E = soc_eigenstates(calc, n1=0, n2=n2, eigenvalues=ee[:, :, :n2]).eigenvalues()
            iv = max(bzsel, key=lambda i: E[i, 2 * nocc - 1]); ic = min(bzsel, key=lambda i: E[i, 2 * nocc])
            ch[lab] = edge_character(calc, nb=n2, eigenvalues=ee, k_vbm=iv, k_cbm=ic)
        except Exception as ex:                                         # noqa: BLE001
            print(f'gw: edge character skipped ({type(ex).__name__}: {ex})', flush=True)
    delta = soc_gap_['gw'] - soc_gap_['pbe']
    res = dict(K=list(K), ecut_gs=g['ecut_gs'], ecut_gw=g['ecut_gw'], ppa=bool(g.get('ppa', True)), bands=[b0, b1], k_ibz=kidx,
               reference=ref, ref_gap_eV=float(gv['indirect']), soc_gap_grid_pbe=soc_gap_['pbe'], soc_gap_grid_gw=soc_gap_['gw'],
               delta_gw_eV=delta, gap_eV=float(gv['indirect']) + delta, qp=qp.tolist(), eps=eks.tolist(), edge_char=ch,
               inverted_vs_pbe=bool(len(ch) == 2 and ordering_swapped(ch['pbe'], ch['gw'])),
               note='G0W0@PBE (one-shot, ' + ('plasmon pole' if g.get('ppa', True) else 'full frequency') + f', {K} k, ecut {g["ecut_gw"]} eV, '
                    'no ecut extrapolation: SrSn2As2 tests put these at <~0.05 eV of converged for the gap change)')
    if world.rank == 0:
        json.dump(res, open(out, 'w'), indent=1, default=float)
    world.barrier()
    run_assess(spec, ws)                                                # final decision with the GW gap
    return {'gw': 'gw.json', 'gap_eV': res['gap_eV']}


def resolve_gap_target(spec, ws):
    """response.gap_target_eV: a number (eV), null (no scissor), {'from_validation': '<functional>'} (a computed gap from
    validation.json, for materials without a measured gap), or 'auto': validate.expt_gap_eV if given, else the mean of the TB09 and
    HSE06 gaps in validation.json (GPAW HSE06 is 19% low for GaAs, TB09 +3%; TB09 is 34% low for SrCd2Sb2 and too high for InAs/PbTe;
    their spread is the gap uncertainty), else r2SCAN."""
    t = spec['response']['gap_target_eV']
    if t == 'auto':
        if spec['validate'].get('expt_gap_eV'):
            return float(spec['validate']['expt_gap_eV'])
        fa = os.path.join(ws, 'assess.json')
        if (spec.get('assess') or {}).get('enabled') and os.path.exists(fa):   # dmchain.assess decision (DFT, or GW once it ran)
            a = json.load(open(fa))
            if a.get('gap_target_eV') is not None:
                return float(a['gap_target_eV'])
            raise ValueError(f"gap_target_eV auto: assess decided {a.get('decision')!r} with no gap ({'; '.join(a.get('reasons', []))})")
        f = os.path.join(ws, 'validation.json')
        if not os.path.exists(f):
            raise ValueError("gap_target_eV 'auto' without a measured gap needs the validate stage (validate.enabled: true)")
        gaps = json.load(open(f))['gaps']
        best = [float(gaps[x]['indirect']) for x in ('tb09', 'hse06') if x in gaps and gaps[x]['indirect'] > 0]
        if best:                                                # mean of TB09 and HSE06: GaAs -8% (HSE06 alone -19%, TB09 +3%);
            return float(np.mean(best))                         # spread between them = gap uncertainty (validation.json)
        if 'r2scan' in gaps and gaps['r2scan']['indirect'] > 0:
            return float(gaps['r2scan']['indirect'])
        raise ValueError('gap_target_eV auto: no positive computed gap in validation.json')
    if isinstance(t, dict):
        val = json.load(open(os.path.join(ws, 'validation.json')))
        return float(val['gaps'][t['from_validation']]['indirect'])
    return t


# ------------------------------------------------------------------ response (GPAW RPA; runs under mpiexec ... gpaw python)
def _pass_done(path, eta, imode, K, ecut, egap, nq):
    """True if a response pass file exists from identical settings (a container restart mid-stage then only redoes the missing pass)."""
    if not os.path.exists(path):
        return False
    try:
        d = np.load(path)
        return (abs(float(d['eta']) - eta) < 1e-9 and str(d['integrationmode']) == imode and tuple(d['K']) == tuple(K)
                and abs(float(d['ecut']) - ecut) < 1e-9 and abs(float(d['egap']) - egap) < 1e-6 and int(d['nq']) == nq)
    except Exception:
        return False


def run_response(spec, ws):
    """Ground state (xc, kpts, ecut, nbands) + gap on the grid + scissor to gap_target_eV (if given) + RPA eps/ELF with local fields at
    all irreducible q of the ground-state grid. TB09 gpw files cannot be re-read, so the live calculator is used (one process)."""
    r = spec['response']
    if r['method'] != 'gpaw_rpa':
        raise NotImplementedError(f"response method {r['method']!r} (available: gpaw_rpa)")
    sys.path.insert(0, os.path.join(S.REPO, 'src'))
    from gpaw.mpi import world, serial_comm
    from dftkit.gpaw_elf import ground_state, elf_at_q
    _use_setups(spec['run'].get('setup_path'))                  # e.g. semicore LDA setups for TB09 (Ga/Ge 3d; T6)
    at = atoms_from_ws(ws)
    K = tuple(r['kpts'])
    # ground state redundantly on every rank (serial communicator, not written): the response code needs single-process wfs and
    # parallelises itself over the MPI world
    # The converged ground state is saved (rank 0) and reused after a restart: a TB09 SCF of a 12-atom cell takes ~4 h and was lost at
    # every container reset (ZrTe5, 2026-12-03/04). TB09 files need make_mgga_gpw_readable before the new GPAW reader accepts them;
    # tested on Si TB09: reloaded eigenvalues identical, loss function equal to 3e-15.
    from gpaw import GPAW
    from dftkit.gpaw_elf import make_mgga_gpw_readable
    gsf = os.path.join(ws, 'response_gs.gpw')
    gsmeta = dict(xc=r['xc'], kpts=list(K), ecut=r['ecut'], nbands=r['nbands'], natoms=len(at),
                  cell=np.round(at.cell[:], 6).tolist(), pos=np.round(at.get_scaled_positions(), 6).tolist())
    calc = None
    if os.path.exists(gsf) and os.path.exists(gsf + '.json') and json.load(open(gsf + '.json')) == json.loads(json.dumps(gsmeta)):
        try:
            calc = GPAW(gsf, txt=None, communicator=serial_comm)
            print('[response] reusing the saved ground state response_gs.gpw', flush=True)
        except Exception as e:                                  # noqa: BLE001  (unreadable file: recompute)
            print(f'[response] saved ground state not reusable ({type(e).__name__}: {e})', flush=True); calc = None
    if calc is None:
        # Ground state parallel over k on all ranks (world), written, then re-read with serial_comm on every rank (the response code
        # needs a calculator whose wave functions live on one process). Until 2026-12-04 each rank ran the whole ground state itself
        # (serial_comm): ZrTe5 was OOM-killed in diagonalize_full_hamiltonian (4 ranks x dense H of ~10^4 plane waves per k on 16 GB).
        gcalc = ground_state(at, None, xc=r['xc'], kpts=K, ecut=r['ecut'], nbands=r['nbands'],
                             txt=os.path.join(ws, 'gs.txt'), communicator=world)
        gcalc.write(gsf + '.part', mode='all')                  # collective
        del gcalc
        import gc; gc.collect()
        if world.rank == 0:
            make_mgga_gpw_readable(gsf + '.part')
            os.replace(gsf + '.part', gsf)
            json.dump(gsmeta, open(gsf + '.json', 'w'))
        world.barrier()
        calc = GPAW(gsf, txt=None, communicator=serial_comm)
    nv = int(round(calc.get_number_of_electrons())) // 2
    e = np.array([calc.get_eigenvalues(kpt=i) for i in range(len(calc.get_ibz_k_points()))])
    gap = float(e[:, nv].min() - e[:, nv - 1].max())
    target = resolve_gap_target(spec, ws)
    eshift = (float(target) - gap) if target is not None else None
    qibz = calc.get_ibz_k_points()
    mode = r.get('broadening', 'extrapolate')
    # fractional occupations (Fermi smearing across a tiny or zero scalar gap) also make GPAW's response refuse eshift: SrSn2As2 primitive
    # cell, TB09 scalar bands (2026-11-04). Integer occupations are exact for the insulator we emulate.
    frac = any(np.any((kpt.f_n / kpt.weight > 1e-6) & (kpt.f_n / kpt.weight < 1 - 1e-6)) for kpt in calc.wfs.kpt_u)
    forced = bool((gap <= 0 or frac) and eshift is not None)
    if forced:
        # no gap without SOC (band-inverted Sn/Sb pnictides: the gap opens only with SOC, validation.json gaps include it). GPAW's
        # response treats the scalar bands as a metal and refuses eshift. Emulate the SOC insulator: integer band-index occupations
        # (lowest N/2 bands full) and a rigid scissor of the bands >= N/2 so that min(CB) - max(VB) = target. SOC band mixing is not
        # included here (the soc stage corrects the response for it).
        for kpt in calc.wfs.kpt_u:                              # f_n is read-only in new GPAW; its setter writes the occupations
            f = np.zeros(len(kpt.eps_n)); f[:nv] = kpt.weight
            kpt.f_n = f
    if (mode == 'tetrahedron' or forced) and eshift is not None:   # GPAW refuses eshift with tetrahedra / forced occupations
        from dftkit.gpaw_elf import scissor_eigenvalues
        scissor_eigenvalues(calc, eshift)
        eshift_resp = None
    else:
        eshift_resp = eshift
    runs = {'lorentzian': [('response.npz', r['eta'], 'point integration')],
            'extrapolate': [('response.npz', r['eta'], 'point integration'), ('response_eta2.npz', 2 * r['eta'], 'point integration')],
            'tetrahedron': [('response.npz', r['eta'], 'tetrahedron integration')]}[mode]
    for fname, eta, imode in runs:
        if _pass_done(os.path.join(ws, fname), eta=eta, imode=imode, K=K, ecut=r['ecut_resp'], egap=float(target) if target is not None else gap,
                      nq=len(qibz)):
            print(f'[response] {fname} already complete with these settings: kept (resume after a restart)', flush=True)
            continue
        blocks = elf_at_q(calc, qibz, ecut=r['ecut_resp'], eshift=eshift_resp, eta=eta, nbands=r['nbands'], omegamax=r['omegamax'],
                          txt=os.path.join(ws, fname.replace('.npz', '.txt')), integrationmode=imode,
                          xc_kernel=r.get('xc_kernel', 'RPA'),   # opt-in key (not a default: finished workspaces keep their hash)
                        cache=os.path.join(ws, fname.replace('.npz', '_q')),   # one file per q: a container reset loses one q
                        cache_meta=dict(eta=eta, imode=imode, K='x'.join(map(str, K)), ecut=r['ecut_resp'], eshift=eshift or 0.0,
                                        nbands=r['nbands'], omegamax=r['omegamax'], xc_kernel=r.get('xc_kernel', 'RPA'), nq=len(qibz)))
        if world.rank == 0:
            arrs = dict(gap_dft=gap, forced_insulating=forced, eshift=eshift if eshift is not None else 0.0, egap=float(target) if target is not None else gap,
                        K=np.array(K), ecut=r['ecut_resp'], eta=eta, omega=blocks[0]['omega'], nq=len(blocks),
                        q_c=np.array([b['q_c'] for b in blocks]), weights=calc.get_k_point_weights(), xc=r['xc'], integrationmode=imode)
            for n, b in enumerate(blocks):
                for key in ('qG', 'elf', 'elf0', 'eps_lf', 'eps_nolf'):
                    arrs[f'{key}_{n}'] = b[key]
            np.savez_compressed(os.path.join(ws, fname), **arrs)
    return {'response': [f for f, _, _ in runs], 'broadening': mode}


# ------------------------------------------------------------------ package
def klein_e_eh(gap_eV):
    """Mean e-h pair energy from the band gap with the empirical Klein-type relation used by CCDarkSens (docs, Sec. 4.1):
    eps = 2.67 Eg + 0.87 eV (Klein 1968 originally gives 2.8 Eg + 0.6 eV). Override with material.e_eh_eV when measured."""
    return 2.67 * gap_eV + 0.87


def run_package(spec, ws):
    sys.path.insert(0, os.path.join(S.REPO, 'src')); sys.path.insert(0, os.path.join(S.REPO, 'src', 'analysis'))
    from dmtargets.material_response import from_shell_blocks
    from elf_repro_compare import load_blocks
    sf = os.path.join(ws, 'structure_relaxed.json')
    st = json.load(open(sf if os.path.exists(sf) else os.path.join(ws, 'structure.json')))
    d, blocks = load_blocks(os.path.join(ws, 'response.npz'))
    pk, m, r = spec['package'], spec['material'], spec['response']
    e = pk['k_edges_invA']; edges = np.arange(e['start'], e['stop'], e['step'])
    egap = float(d['egap'])
    e_eh = m['e_eh_eV'] if m['e_eh_eV'] is not None else klein_e_eh(egap)
    rho = m['density_g_cm3'] if m['density_g_cm3'] is not None else st['density_g_cm3']
    from ase import Atoms
    at = atoms_from_ws(ws)
    mrp = from_shell_blocks(spec['name'], blocks, d['omega'], edges, density_g_cm3=rho, E_gap_eV=egap, convention=pk['convention'],
                            weights=d['weights'], e_eh_eV=e_eh, formula=st['formula'], cell_volume_A3=st['volume_A3'],
                            cell_mass_eV=st['mass_eV'], n_atoms=st['n_atoms'], scissor_eV=float(d['eshift']), xc=str(d['xc']),
                            code='GPAW', method=f"RPA{'+LFE'}, scissor to {egap:.3f} eV (DFT gap {float(d['gap_dft']):.3f})",
                            eta_eV=float(d['eta']), k_grid=tuple(int(v) for v in np.atleast_1d(d['K'])),
                            structure=dict(cell=st['cell'], symbols=st['symbols'], scaled_positions=st['scaled_positions'], source=st['source']),
                            provenance=dict(spec=os.path.relpath(spec['_path'], S.REPO), spec_sections={k: spec[k] for k in ('structure', 'response', 'package', 'material')},
                                            e_eh_source='spec' if m['e_eh_eV'] is not None else 'Klein-type 2.67 Eg + 0.87 (CCDarkSens convention)'))
    out = {}
    if os.path.exists(os.path.join(ws, 'response_eta2.npz')) and spec['response'].get('broadening', 'extrapolate') == 'extrapolate':
        from dmtargets.material_response import richardson_eta0
        d2, blocks2 = load_blocks(os.path.join(ws, 'response_eta2.npz'))
        mrp2 = from_shell_blocks(spec['name'], blocks2, d2['omega'], edges, density_g_cm3=rho, E_gap_eV=egap, convention=pk['convention'],
                                 weights=d2['weights'], eta_eV=float(d2['eta']))
        n1 = f"{spec['name']}_{spec['run']['tag']}_eta{float(d['eta']):g}.mrp.h5"
        mrp.save(os.path.join(ws, n1)); out['mrp_eta'] = n1                    # finite-eta package kept for comparison
        mrp = richardson_eta0(mrp, mrp2)
    name = f"{spec['name']}_{spec['run']['tag']}.mrp.h5"
    mrp.save(os.path.join(ws, name))
    return {'mrp': name, **out}


# ------------------------------------------------------------------ soc (optional; MPI): SOC correction factor for the response
def run_soc(spec, ws):
    """SOC/scalar joint-DOS ratio f(omega) of this material (dftkit.soc_jdos), both scissored to the response gap; applied to the loss
    function by the large_q stage (or written as <name>_<tag>_soc.mrp.h5 when large_q is off). An estimate with constant matrix
    elements: use it as a variant (e.g. a second spec tag) unless the material's SOC is known to matter near the gap. -> soc.json"""
    sys.path.insert(0, os.path.join(S.REPO, 'src'))
    from gpaw.mpi import world
    from dftkit.soc_jdos import soc_factor
    sc = spec['soc']
    egap = float(np.load(os.path.join(ws, 'response.npz'))['egap'])
    _use_setups(spec['run'].get('setup_path'))
    res = soc_factor(atoms_from_ws(ws), egap, sc.get('kpts') or spec['ionization']['kpts'], nbands_extra=sc.get('nbands_extra', 40),
                     xc=sc.get('xc', 'TB09'), txt=os.path.join(ws, 'soc.txt') if world.rank == 0 else None)
    if world.rank == 0:
        json.dump(res, open(os.path.join(ws, 'soc.json'), 'w'))
        if not spec['large_q'].get('enabled'):
            from dmtargets.material_response import MaterialResponse
            name = f"{spec['name']}_{spec['run']['tag']}"
            m = MaterialResponse.load(os.path.join(ws, f'{name}.mrp.h5'))
            apply_soc(m, res).save(os.path.join(ws, f'{name}_soc.mrp.h5'))
        return {'soc': 'soc.json', 'cumulative_ratio_above_gap': res['cumulative_ratio_above_gap'], 'gaps_dft_eV': res['gaps_dft_eV']}
    return {}


def apply_soc(m, res):
    """Loss function x f(omega) from soc.json (the package is modified in place and returned)."""
    fac = np.interp(m.omega_eV, res['omega_eV'], res['factor'], right=1.0)
    m.elf = m.elf * fac[None, :]
    m.notes = (m.notes + ' | ' if m.notes else '') + 'x SOC joint-DOS factor (dmchain soc stage, estimate)'
    m.provenance = dict(m.provenance or {}, soc=dict(model='joint-DOS ratio, constant matrix elements', kpts=res['kpts'], xc=res['xc'],
                                                     cumulative_ratio_above_gap=res['cumulative_ratio_above_gap']))
    return m


# ------------------------------------------------------------------ large-q tail (optional, default on)
def binding_levels(spec, symbols, ws=None):
    """Semicore binding energies (eV below the VBM) for the impulse-approximation tail and where each comes from.
    levels 'table': dmtargets.large_q.SEMICORE_EB; 'auto': this material's own DFT (dmtargets.semicore); binding_eV overrides win."""
    from dmtargets.large_q import SEMICORE_EB
    lq = spec['large_q']
    table, src = {}, {}
    if lq.get('levels') == 'auto':
        from dmtargets.semicore import levels_from_dft
        auto = levels_from_dft(atoms_from_ws(ws), os.path.join(ws, 'semicore'))
        for k, v in auto.items():
            table[k] = v['level_eV']; src[k] = v['source']
    for k, v in SEMICORE_EB.items():
        if k.split()[0] in symbols and k not in table:
            table[k] = v; src[k] = 'SEMICORE_EB (measured, other compound)'
    for k, v in (lq.get('binding_eV') or {}).items():
        table[k] = float(v); src[k] = 'spec large_q.binding_eV'
    return table, src


def run_large_q(spec, ws):
    """Append the impulse-approximation tail (atomic X2C-ROHF Compton profiles, dmtargets.large_q) above the DFT table's last q up to
    large_q.q_max_invA. Writes <name>_<tag>_lq.mrp.h5 and large_q.json: the shells inside the table's omega window with their binding
    energies and sources; shells using the aligned atomic HF level (no measured/DFT value) are flagged, because Koopmans HF overbinds
    semicore d shells by ~10 eV (T8). Rates with/without the tail at a few masses are recorded."""
    sys.path.insert(0, os.path.join(S.REPO, 'src')); sys.path.insert(0, os.path.join(S.REPO, 'integrations', 'ccdarksens', 'python'))
    from dmtargets.material_response import MaterialResponse
    from dmtargets.large_q import extend_large_q, binding_energies, atomic_orbitals, orbital_label
    lq = spec['large_q']
    name = f"{spec['name']}_{spec['run']['tag']}"
    m = MaterialResponse.load(os.path.join(ws, f'{name}.mrp.h5'))
    symbols = list(m.structure.get('symbols'))
    table, src = binding_levels(spec, set(symbols), ws)
    out = extend_large_q(m, q_max_invA=lq['q_max_invA'], n_extra=lq['n_extra'], basis=lq['basis'], binding_eV=table)
    if spec['soc'].get('enabled') and os.path.exists(os.path.join(ws, 'soc.json')):   # SOC factor on the whole final package
        apply_soc(out, json.load(open(os.path.join(ws, 'soc.json'))))
    out.save(os.path.join(ws, f'{name}_lq.mrp.h5'))
    shells, flagged = {}, []
    wmax = float(np.max(m.omega_eV))
    for el in sorted(set(symbols)):
        orb = atomic_orbitals(el, lq['basis'])
        eb = binding_energies(el, m.E_gap_eV, table, lq['basis'])
        for i in range(len(orb['occ'])):                       # degenerate atomic orbitals are summed into one shell entry
            key = f"{el} {orbital_label(orb, i)}"
            if eb[i] <= wmax:
                srci = src.get(key, 'valence (aligned at the gap)' if eb[i] <= m.E_gap_eV + 1e-6 else 'aligned atomic HF (uncalibrated)')
                sh = shells.setdefault(key, dict(shell=key, E_b_eV=round(float(eb[i]), 3), electrons=0.0, source=srci))
                sh['electrons'] += float(orb['occ'][i]) * symbols.count(el)
                if srci.startswith('aligned atomic HF') and eb[i] > m.E_gap_eV + 5.0 and key not in flagged:
                    flagged.append(key)
    shells = list(shells.values())
    ratios = {}
    try:
        from ccdarkphys.elf.entry import compute_dRdE
        halo = spec['ccdarksens']['halo']
        for med in ('heavy', 'light'):
            for M in (10, 100, 1000):
                r = [float(np.trapezoid(a['dRdE_kg_year_eV'], a['E_eV'])) for a in
                     (compute_dRdE(spec['name'], med, M * 1e6, 1.0, halo, elf_h5=os.path.join(ws, f), band_gap_eV=m.E_gap_eV)
                      for f in (f'{name}.mrp.h5', f'{name}_lq.mrp.h5'))]
                ratios[f'{med}|{M}MeV'] = r[1] / r[0] if r[0] > 0 else None
    except Exception as e:                                       # rates are a diagnostic only
        ratios = {'error': repr(e)}
    rep = dict(q_join_invA=float(m.q_invA[np.where(np.abs(m.elf).max(axis=1) > 0)[0][-1]]), q_max_invA=lq['q_max_invA'],
               levels=lq.get('levels'), shells_in_window=shells, uncalibrated_semicore=flagged, rate_ratio_with_over_without=ratios)
    json.dump(rep, open(os.path.join(ws, 'large_q.json'), 'w'), indent=1)
    return {'mrp_lq': f'{name}_lq.mrp.h5', 'report': 'large_q.json', 'uncalibrated_semicore': flagged}


# ------------------------------------------------------------------ ionization yield (optional): P(n_e|E) from the material's DOS
def run_ionization(spec, ws):
    """Impact-ionization cascade MC (dmtargets.ionization) on the DFT DOS of this material (ground state with xc_dos; conduction band
    referenced to the response gap E_gap). r: given, or calibrated to target_eps_eV, or taken from a calibration material (default: Si
    with eps = 3.8 eV, the p100K value; computed once and cached in the workspace). Writes ionization_table.csv (CCDarkSens layout) and
    ionization.json (eps, Fano, r)."""
    sys.path.insert(0, os.path.join(S.REPO, 'src'))
    from gpaw import GPAW, PW, FermiDirac
    from dftkit.gpaw_gap import XC
    from dmtargets.ionization import CascadeMC, CascadeRK, calibrate_r, dos_from_gpaw_ext, extend_dos, write_ccdarksens_table
    io = spec['ionization']
    egap = resolve_gap_target(spec, ws)
    if egap is None:
        egap = float(np.load(os.path.join(ws, 'response.npz'))['egap'])

    def dos_of(atoms, tag):
        """PBE DOS with enough bands to be complete to io['E_dos_eV'] above the CBM, conduction band continued with a free-electron
        sqrt(E) tail above that (dmtargets.ionization.extend_dos); cached as dos_<tag>_x.npz (the older dos_<tag>.npz files stop where
        their 16 empty bands stop: 9-25 eV)."""
        f = os.path.join(ws, f'dos_{tag}_x.npz')
        if not os.path.exists(f):
            atoms.calc = GPAW(mode=PW(io['ecut']), xc=XC.get(io['xc_dos'], io['xc_dos']), kpts={'size': tuple(io['kpts']), 'gamma': True},
                              occupations=FermiDirac(0.01), txt=os.path.join(ws, f'dos_{tag}.txt'))
            atoms.get_potential_energy()
            nv = int(round(atoms.calc.get_number_of_electrons())) // 2
            k = np.sqrt(io['E_dos_eV'] / 3.80998)
            nb = int(nv + 2.0 * atoms.get_volume() * k ** 3 / (6 * np.pi ** 2)) + 8
            calc = atoms.calc.fixed_density(nbands=nb, convergence={'bands': nb - 8}, txt=os.path.join(ws, f'dos_{tag}_bands.txt'))
            d = dos_from_gpaw_ext(calc, width=0.1, emax=max(60.0, io['E_max_eV'] + 10))
            np.savez(f, nbands=nb, volume_A3=atoms.get_volume(), **d)
        d = dict(np.load(f))
        Ec, gc = extend_dos(d['Ec'], d['gc'], float(d['e_complete_c']), emax=max(60.0, io['E_max_eV'] + 10))
        Ev = Ec; gv = np.interp(Ev, d['Ev'], d['gv'], right=0.0)
        return dict(Ev=Ev, gv=gv, Ec=Ec, gc=gc, V=float(d['volume_A3']), e_complete=float(d['e_complete_c']))

    def make(r_or_A, eth, first_pair=None):
        if io.get('model', 'const') == 'elf':                      # first-principles ee rates from this material's loss function
            from dmtargets.ionization import CascadeELF
            from dmtargets.material_response import MaterialResponse
            name = f"{spec['name']}_{spec['run']['tag']}"
            pk = os.path.join(ws, f'{name}_lq.mrp.h5')
            pk = pk if os.path.exists(pk) else os.path.join(ws, f'{name}.mrp.h5')
            rho = json.load(open(os.path.join(ws, 'structure_relaxed.json' if os.path.exists(os.path.join(ws, 'structure_relaxed.json'))
                                              else 'structure.json')))['density_g_cm3']
            fr = io.get('frohlich')                                # optional polar-optical phonons: {eps_inf: x|'auto', eps0, hw_LO_eV}
            if fr:
                fr = dict(fr)
                if fr.get('eps_inf') == 'auto':                       # q -> 0, w = 0 dielectric constant of our RPA response
                    rz = np.load(os.path.join(ws, 'response.npz'))
                    i0 = int(np.argmin(np.linalg.norm(rz['q_c'], axis=1)))
                    fr['eps_inf'] = float(rz[f'eps_lf_{i0}'][0, 0].real)
                if fr.get('eps0') is None or fr['eps0'] <= fr['eps_inf']:
                    fr = None
            return CascadeELF(MaterialResponse.load(pk), d['Ev'], d['gv'], d['Ec'], d['gc'], egap, io['hw_ph_eV'], r_or_A, d['V'], rho,
                              Eth=eth, frohlich=fr, effective_mass=bool(io.get('effective_mass')), ii_factor=iif, first_pair=first_pair)
        if io.get('model', 'const') == 'rk':
            return CascadeRK(d['Ev'], d['gv'], d['Ec'], d['gc'], egap, io['hw_ph_eV'], r_or_A, Eth=eth, volume_A3=d['V'])
        return CascadeMC(d['Ev'], d['gv'], d['Ec'], d['gc'], egap, io['hw_ph_eV'], r_or_A, Eth=eth)

    iif = None                                                  # momentum-conserving impact-ionization threshold (dmtargets.ii_kspace)
    mcv = io.get('momentum_conserving') or {}
    if mcv.get('enabled') and io.get('model', 'const') == 'elf':
        from dmtargets.ii_kspace import full_grid_bands, factors_from_bands, load_factor
        nk = int(mcv.get('nk', 16))
        fj = os.path.join(ws, f'ii_factor_N{nk}.json')
        if not os.path.exists(fj):
            fb = os.path.join(ws, f'ii_bands_N{nk}.npz')
            if not os.path.exists(fb):
                Eb, nv = full_grid_bands(atoms_from_ws(ws), nk, xc=XC.get(io['xc_dos'], io['xc_dos']), ecut=io['ecut'],
                                         n_cond=int(mcv.get('n_cond', 16)), txt=os.path.join(ws, f'ii_bands_N{nk}.txt'))
                np.savez(fb, E=Eb, nval=nv)
            bd = np.load(fb)
            _, summ = factors_from_bands(bd['E'], int(bd['nval']), egap)
            json.dump(summ, open(fj, 'w'), indent=1)
        iif = load_factor(json.load(open(fj)))

    cal = io['calibration']
    ratio = io['Eth_over_Eg'] if io['Eth_over_Eg'] is not None else cal['Eth_over_Eg']
    eth = ratio * egap
    r = io['r'] if io['r'] is not None else cal['r']
    d = dos_of(atoms_from_ws(ws), 'target')
    if io['target_eps_eV']:                                     # measured pair energy for this material: refit r at fixed threshold
        r, _ = calibrate_r(lambda x: make(x, eth), io['target_eps_eV'], lo=0.01 if io.get('model', 'const') == 'const' else 1.0,
                           hi=50.0 if io.get('model', 'const') == 'const' else 1e10)
    mc = make(r, eth)
    E = np.round(np.arange(io['dE_eV'], io['E_max_eV'] + 1e-9, io['dE_eV']), 4)
    P = mc.table(E, nmax=io['nmax'], n_events=io['n_events'])
    write_ccdarksens_table(os.path.join(ws, 'ionization_table.csv'), E, P)
    eps, fano = mc.mean_pair_energy(io['E_max_eV'], 4 * io['n_events'])
    variants = {}
    if io.get('uncertainty_variants') and not io['target_eps_eV'] and io['r'] is None and cal.get('loo'):
        # leave-one-out parameter sets of the calibration: the tables with the smallest and largest pair energy bracket the yield
        trial = []
        for rr, qq in cal['loo']:
            m2 = make(rr, qq * egap)
            trial.append((m2.mean_pair_energy(io['E_max_eV'], 4 * io['n_events'])[0], rr, qq, m2))
        trial.sort(key=lambda t: t[0])
        for tag, (e2, rr, qq, m2) in (('low', trial[0]), ('high', trial[-1])):
            if abs(e2 / eps - 1) < 0.02:
                continue
            f2 = f'ionization_table_{tag}.csv'
            write_ccdarksens_table(os.path.join(ws, f2), E, m2.table(E, nmax=io['nmax'], n_events=io['n_events']))
            variants[tag] = dict(table=f2, r=rr, Eth_over_Eg=qq, eps_eV=float(e2), fano=float(m2.mean_pair_energy(io['E_max_eV'], 4 * io['n_events'])[1]))
    # DM first pair (opt-in, not a default key so finished workspaces keep their hash): ionization.first_pair = {enabled: true, nk: 12,
    # n_cond: 16}. A DM collision transfers momentum q, so the electron and hole of the FIRST pair do not share the excess energy by
    # the joint DOS (any k with any k'), but by the transitions k -> k+q weighted by the mediator: light |F|^2 ~ q^-4 favours small q
    # (nearly vertical), heavy samples q uniformly (dmtargets.first_pair.QSplit, on this material's own bands on the full nk^3 grid).
    # One table per mediator -> variants 'dm_light' / 'dm_heavy' (mediator-tagged); the limits stage uses them for that mediator.
    fpc = io.get('first_pair') or {}
    if fpc.get('enabled') and io.get('model', 'const') == 'elf':
        from dmtargets.ii_kspace import full_grid_bands
        from dmtargets.first_pair import QSplit
        nk = int(fpc.get('nk', 12))
        fb = os.path.join(ws, f'ii_bands_N{nk}.npz')
        if not os.path.exists(fb):
            Eb, nv = full_grid_bands(atoms_from_ws(ws), nk, xc=XC.get(io['xc_dos'], io['xc_dos']), ecut=io['ecut'],
                                     n_cond=int(fpc.get('n_cond', 16)), txt=os.path.join(ws, f'ii_bands_N{nk}.txt'))
            np.savez(fb, E=Eb, nval=nv)
        bd = np.load(fb)
        recip = 2 * np.pi * np.asarray(atoms_from_ws(ws).cell.reciprocal())
        for med in ('light', 'heavy'):
            qs = QSplit(bd['E'], int(bd['nval']), egap, recip=recip, mode=med, seed=12 if med == 'light' else 13)
            m4 = make(r, eth, first_pair=qs)
            f4 = f'ionization_table_dm_{med}.csv'
            write_ccdarksens_table(os.path.join(ws, f4), E, m4.table(E, nmax=io['nmax'], n_events=io['n_events']))
            e4, fa4 = m4.mean_pair_energy(io['E_max_eV'], 4 * io['n_events'])
            variants[f'dm_{med}'] = dict(table=f4, r=r, Eth_over_Eg=ratio, eps_eV=float(e4), fano=float(fa4), mediator=med,
                                         note=f'first pair from {med}-mediator DM transitions on the {nk}^3 grid (QSplit)')
    # alternative cascade models (near-threshold yield is model dependent for narrow gaps: SrCd2Sb2 P(n>=2 | 3 eV) is 1% with 'rk'
    # and 68% with 'const'; both fit the 50 eV pair energies and Si's near-threshold table), written as variants 'alt_<model>'
    ALT = {'rk': (11450.5, 1.4), 'const': (23.575, 1.8)}   # joint fits incl. Si near threshold (yield_fit_v3.json)
    for am in io.get('alt_models') or []:
        if am == io.get('model', 'const') or io['target_eps_eV']:
            continue
        rr, qq = ALT[am]
        m3 = (CascadeRK(d['Ev'], d['gv'], d['Ec'], d['gc'], egap, io['hw_ph_eV'], rr, Eth=qq * egap, volume_A3=d['V']) if am == 'rk'
              else CascadeMC(d['Ev'], d['gv'], d['Ec'], d['gc'], egap, io['hw_ph_eV'], rr, Eth=qq * egap))
        f3 = f'ionization_table_alt_{am}.csv'
        write_ccdarksens_table(os.path.join(ws, f3), E, m3.table(E, nmax=io['nmax'], n_events=io['n_events']))
        e3, fa3 = m3.mean_pair_energy(io['E_max_eV'], 4 * io['n_events'])
        variants[f'alt_{am}'] = dict(table=f3, r=rr, Eth_over_Eg=qq, eps_eV=float(e3), fano=float(fa3))
    json.dump(dict(method=f"cascade MC on DFT DOS (model {io.get('model', 'const')})", r=r, E_th_eV=eth, dos_complete_eV=d['e_complete'], E_gap_eV=egap, hw_ph_eV=io['hw_ph_eV'], eps_eV=eps, fano=fano,
                   xc_dos=io['xc_dos'], calibration=cal.get('source'), variants=variants),
              open(os.path.join(ws, 'ionization.json'), 'w'), indent=1)
    return {'table': 'ionization_table.csv', 'summary': 'ionization.json', 'eps_eV': eps, 'fano': fano, 'r': r,
            'variants': {k: round(v['eps_eV'], 3) for k, v in variants.items()}}


# ------------------------------------------------------------------ ccdarksens inputs
def _axis(spec_axis):
    if isinstance(spec_axis, dict) and 'logspace' in spec_axis:
        a, b, n = spec_axis['logspace']; return list(np.geomspace(a, b, int(n)))
    return [float(v) for v in spec_axis]


def _dos_mass(E, g, V_A3):
    """DOS effective mass (units of m_e) from a per-spin DOS per cell g(E) (states/eV/cell, E measured from the band edge) by a
    parabolic fit g = V/(4 pi^2) (2m/hbar^2)^{3/2} sqrt(E) over 5-100 meV."""
    E, g = np.asarray(E, float), np.asarray(g, float)
    sel = (E > 0.005) & (E < 0.1) & (g > 0)
    if sel.sum() < 3:
        return None
    c = np.sum(g[sel] * np.sqrt(E[sel])) / np.sum(E[sel])            # least squares g = c sqrt(E)
    hb2_2m = 3.80998                                                    # hbar^2 / 2 m_e in eV A^2
    # c = V / (4 pi^2) (1 / (hbar^2/2m))^{3/2}  ->  m/m_e = hb2_2m * (4 pi^2 c / V)^{2/3}
    return float(hb2_2m * (4 * np.pi ** 2 * c / V_A3) ** (2.0 / 3.0))


def run_transport(spec, ws):
    """Transport card of a CCD-like sensor made of this material (dmtargets.transport; CCDarkSens patch 0003). Parameters from the
    spec (numbers typed in) or computed ('calculate': eps_r from the response stage at q -> 0, w = 0; Eg_eV = the response gap; DOS
    masses from the ionization-stage DOS). Writes transport.json (the card, where each value came from, depletion, collection length,
    dark current and the temperature it needs, and the CCDarkSens diffusion block)."""
    sys.path.insert(0, os.path.join(S.REPO, 'src'))
    from dmtargets.transport import TransportCard
    t = dict(spec['transport'])
    src = {}
    keys = ('eps_r', 'Eg_eV', 'T_K', 'N_net_cm3', 'V_bias', 'thickness_um', 'mu_cm2Vs', 'tau_s', 'tau_gen_s', 'm_dos_e', 'm_dos_h',
            'pixel_um')
    for k in keys:
        v = t.get(k)
        if v == 'calculate':
            if k == 'eps_r':
                rz = np.load(os.path.join(ws, 'response.npz'))
                i0 = int(np.argmin(np.linalg.norm(rz['q_c'], axis=1)))
                v = float(rz[f'eps_lf_{i0}'][0, 0].real)
                src[k] = 'calculated: response stage, q->0, w=0 (electronic only: lower bound on the static value)'
            elif k == 'Eg_eV':
                v = resolve_gap_target(spec, ws)
                if v is None:
                    v = float(np.load(os.path.join(ws, 'response.npz'))['egap'])
                src[k] = 'calculated: response gap target'
            elif k in ('m_dos_e', 'm_dos_h'):
                fs = sorted(f for f in os.listdir(ws) if f.startswith('dos_') and f.endswith('_x.npz'))
                if not fs:
                    raise ValueError(f"transport.{k}: 'calculate' needs the ionization stage DOS (dos_*_x.npz); give a number instead")
                d = np.load(os.path.join(ws, fs[0]))
                E, g = (d['Ec'], d['gc']) if k == 'm_dos_e' else (d['Ev'], d['gv'])
                v = _dos_mass(E, g, float(d['volume_A3']))
                if v is None:
                    raise ValueError(f'transport.{k}: DOS too coarse near the band edge for a mass fit; give a number')
                src[k] = f'calculated: parabolic fit to the {fs[0]} DOS within 0.1 eV of the edge'
            else:
                raise ValueError(f"transport.{k} cannot be calculated (a sample property); give a number")
        else:
            src[k] = t.get(f'{k}_source', 'spec (entered by hand)')
        t[k] = float(v)
    card = TransportCard(spec['name'], **{k: t[k] for k in keys})
    rep = card.report(float(t.get('dc_target_per_pix_day', 1e-3)))
    rep['sources'] = src
    rep['ccdarksens_block'] = card.ccdarksens_block() if card.fully_depleted() else None
    if not card.fully_depleted():
        rep['warning'] = (f'not fully depleted: V_fd = {card.V_full_depletion():.3g} V > V_bias = {card.V_bias:g} V (needs N_net <= '
                          f'{card.N_max_cm3():.2g} cm^-3 at this bias and thickness); depleted depth {card.depleted_um():.3g} um')
    json.dump(rep, open(os.path.join(ws, 'transport.json'), 'w'), indent=1, default=float)
    return {'transport': 'transport.json', 'fully_depleted': card.fully_depleted(), 'collection_length_um': card.collection_length_um(),
            'T_for_dc_target_K': rep['T_for_dc_target_K']}


def run_ccdarksens(spec, ws):
    """Rate CSVs (CCDarkSens contract, file names dRdE_{material}_{mediator}_m{mchi:.6f}_s{sigma:.1e}.csv) at sigma_ref for every mass
    and mediator (rates are linear in sigma; CCDarkSens' grid tool or a rescale gives other sigmas), the P(n_e|E) table remapped from
    CCDarkSens' Si p100K table with (E_gap, e_eh) if ccdarksens_dir is set, and a scan-config skeleton."""
    c = spec['ccdarksens']
    sys.path.insert(0, os.path.join(S.REPO, 'integrations', 'ccdarksens', 'python'))
    from ccdarkphys.elf.entry import compute_dRdE, load_mrp
    mrp = os.path.join(ws, f"{spec['name']}_{spec['run']['tag']}.mrp.h5")
    if spec['large_q'].get('enabled') and os.path.exists(mrp.replace('.mrp.h5', '_lq.mrp.h5')):
        mrp = mrp.replace('.mrp.h5', '_lq.mrp.h5')                 # package with the large-q tail (large_q stage; SOC factor if on)
    elif spec['soc'].get('enabled') and os.path.exists(mrp.replace('.mrp.h5', '_soc.mrp.h5')):
        mrp = mrp.replace('.mrp.h5', '_soc.mrp.h5')
    meta = load_mrp(mrp)
    out = os.path.join(ws, 'ccdarksens'); os.makedirs(out, exist_ok=True)
    files = []
    for med in c['mediators']:
        d = os.path.join(out, 'rates', med); os.makedirs(d, exist_ok=True)
        for m in _axis(c['masses_MeV']):
            res = compute_dRdE(spec['name'], med, m * 1e6, c['sigma_ref_cm2'], c['halo'], binsize_eV=c['binsize_eV'], elf_h5=mrp)
            f = os.path.join(d, f"dRdE_{spec['name']}_{med}_m{m:.6f}_s{c['sigma_ref_cm2']:.1e}.csv")
            with open(f, 'w') as fh:
                fh.write(f"# Differential Rates (dmchain -> CCDarkSens ELF backend), material = {spec['name']}, mediator = {med}\n")
                fh.write(f"# table = {os.path.basename(mrp)}, halo = {c['halo']}, mX (eV) = {m * 1e6}, sigma_e (cm^2) = {c['sigma_ref_cm2']}\n")
                fh.write('# Output units: dR/dE in events / kg / year / eV\nE,dRdE\n')
                for e, v in zip(res['E_eV'], res['dRdE_kg_year_eV']):
                    fh.write(f'{e:.8g},{v:.10g}\n')
            files.append(os.path.relpath(f, ws))
    variants = {}                                       # ionization tables available, with the pair energy each one encodes
    import shutil
    if os.path.exists(os.path.join(ws, 'ionization_table.csv')) and spec['ionization'].get('enabled'):
        ion = os.path.join(out, 'ionization_table_cascadeMC.csv'); shutil.copy2(os.path.join(ws, 'ionization_table.csv'), ion)
        ij = json.load(open(os.path.join(ws, 'ionization.json')))
        variants['cascade_mc'] = dict(table_csv=ion, pair_energy_eV=round(ij['eps_eV'], 4), fano=round(ij['fano'], 4),
                                      source=f"cascade MC on the {ij.get('xc_dos', 'DFT')} DOS, r = {ij['r']}, E_th = {ij['E_th_eV']:.3f} eV; {ij.get('calibration')}")
        for tag, v in (ij.get('variants') or {}).items():          # yield uncertainty band (leave-one-out calibrations)
            f = os.path.join(out, f'ionization_table_cascadeMC_{tag}.csv'); shutil.copy2(os.path.join(ws, v['table']), f)
            if v.get('mediator'):
                variants[f'cascade_mc_{tag}'] = dict(table_csv=f, pair_energy_eV=round(v['eps_eV'], 4), fano=round(v['fano'], 4),
                                                     mediator=v['mediator'], source=v.get('note', ''))
                continue
            variants[f'cascade_mc_{tag}'] = dict(table_csv=f, pair_energy_eV=round(v['eps_eV'], 4), fano=round(v['fano'], 4),
                                                 source=(f"cascade MC, alternative model {tag[4:]} (r/A = {v['r']}, E_th/E_g = {v['Eth_over_Eg']})"
                                                         if tag.startswith('alt_') else
                                                         f"cascade MC, leave-one-out calibration r = {v['r']}, E_th/E_g = {v['Eth_over_Eg']}"))
    cd = c.get('ccdarksens_dir') or spec['limits'].get('ccd_dir')
    if cd and os.path.exists(os.path.join(dmt_expand(cd), 'utils', 'build_p100K_scaled.py')):
        cd = dmt_expand(cd)
        ion = os.path.join(out, f"p100K_gap{meta['E_gap_eV']:.3f}_eh{meta['e_eh_eV']:.3f}.csv")
        subprocess.run([sys.executable, os.path.join(cd, 'utils', 'build_p100K_scaled.py'), '--band-gap-eV', f"{meta['E_gap_eV']}",
                        '--eh-pair-eV', f"{meta['e_eh_eV']}", '--out', ion], check=True, cwd=cd)
        variants['klein_scaled_si'] = dict(table_csv=ion, pair_energy_eV=round(meta['e_eh_eV'], 4),
                                           source='CCDarkSens Si p100K table remapped with build_p100K_scaled.py')
    default = 'cascade_mc' if 'cascade_mc' in variants else next(iter(variants), None)
    # material card (integrations/ccdarksens/materials/ schema): the one place the CCDarkSens configs take material numbers from
    card = dict(schema='ccdarksens-material-card', version=1, material=spec['name'], formula=meta.get('formula', spec['name']),
                density_g_cm3=dict(value=round(meta['density_g_cm3'], 4), source='DFT cell of the response package'),
                band_gap_eV=dict(value=meta['E_gap_eV'], source='response package (scissor target)'),
                response=dict(format='dmtargets-material-response', elf_h5=mrp, source=f"dmchain {spec.get('_path', spec['name'])}"),
                ionization=dict(default=default, variants=variants),
                sensor=dict(readout='Si Skipper-CCD', charge_transport='CCDarkSens Si diffusion/pattern model'))
    json.dump(card, open(os.path.join(out, f"{spec['name']}.card.json"), 'w'), indent=1)
    ci = variants.get(default, {})
    skel = dict(model={'type': 'dm_electron', 'rates_dir': os.path.join(out, 'rates', '{mediator}'),
                       'filename_template': 'dRdE_{material}_{mediator}_m{mchi_MeV}_s{sigma_e_cm2}.csv', 'material': spec['name'],
                       'Emin_eV': meta['E_gap_eV'], 'Emax_eV': 50.0},
                detector={'density_g_cm3': meta['density_g_cm3'], 'target_element': spec['name']},
                response={'charge_ionization': {'table_csv': ci.get('table_csv'), 'band_gap_eV': meta['E_gap_eV'],
                                                'eh_pair_eV': ci.get('pair_energy_eV'), 'scenario': default}},
                _note='Merge into a CCDarkSens scan config (configs/examples/*.json), or better use the material card with '
                      'integrations/ccdarksens/resolve_config.py; the Si skipper-CCD charge-transport/pattern response is assumed downstream.')
    json.dump(skel, open(os.path.join(out, 'scan_config_fragment.json'), 'w'), indent=1)
    ion = ci.get('table_csv')
    return {'rates': files[:3] + (['...'] if len(files) > 3 else []), 'n_rate_files': len(files), 'ionization': ion and os.path.relpath(ion, ws),
            'config_fragment': 'ccdarksens/scan_config_fragment.json', 'material_card': f"ccdarksens/{spec['name']}.card.json"}


# ------------------------------------------------------------------ limits (optional, default on): CCDarkSens C++ scans
# analysis name -> CCDarkSens scan template (integrations/ccdarksens/configs; material keys come from the card)
ANALYSES = {'pattern_lowdc': 'scan_SrCd2Sb2_heavy_projection_1kgyear.json',     # 1 kg-yr pattern projection, low dark current
            'ne20_dc1e3': 'scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json'}             # n_e = 1-20, 1e-3 e-/pix/day


def run_limits(spec, ws):
    """90% CL upper limits on sigma_e from the CCDarkSens C++ profile-likelihood scan for each analysis x mediator (x ionization
    variant), from the material card written by the ccdarksens stage. Needs the CCDarkSens build (limits.ccd_dir, with the elf
    backend patch) and the ROOT python (limits.rootpy); without them the stage records why it was skipped. -> limits.json, limits.png"""
    L = spec['limits']
    ccd, rootpy = dmt_expand(L['ccd_dir']), dmt_expand(L['rootpy'])
    if not (os.path.exists(os.path.join(ccd, 'build', 'ccdarksens_scan_generic')) and os.path.exists(rootpy)):
        rep = dict(skipped=f'CCDarkSens build ({ccd}/build/ccdarksens_scan_generic) or ROOT python ({rootpy}) not found')
        json.dump(rep, open(os.path.join(ws, 'limits.json'), 'w'), indent=1)
        return rep
    sys.path.insert(0, os.path.join(S.REPO, 'integrations', 'ccdarksens'))
    from run_cpp_trial import run as cpp_run
    card = os.path.join(ws, 'ccdarksens', f"{spec['name']}.card.json")
    cj = json.load(open(card))
    vs = L.get('variants')
    variants = list(cj['ionization']['variants']) if vs == 'all' else (vs or [cj['ionization']['default']])
    a, b, n = L['sigma_exp']
    m = _axis(L['masses_MeV'])
    grid = {'mchi_MeV': {'values': [round(x, 6) for x in m]},
            'sigma_e_cm2': {'logspace': {'start_exp': a, 'stop_exp': b, 'num': int(n), 'endpoint': True}}, 'format': {'mchi': '.6f', 'sigma': '.1e'}}
    tr = None                                                   # transport card -> charge loss in the drift (patch 0003)
    if (spec.get('transport') or {}).get('enabled') and spec['transport'].get('apply_to_limits'):
        tj = json.load(open(os.path.join(ws, 'transport.json')))
        tr = tj.get('ccdarksens_block') or {'diffusion': {'collection_length_um': 1e-9}}   # not depleted: (almost) no charge collected
    res = {}
    for an in L['analyses']:
        for med in (L.get('mediators') or spec['ccdarksens']['mediators']):
            vmed = [v for v in variants if cj['ionization']['variants'].get(v, {}).get('mediator') in (None, med)]
            own = f'cascade_mc_dm_{med}'
            if own in cj['ionization']['variants'] and vs != 'all':      # first-pair table of this mediator replaces the default
                vmed = [own if v == cj['ionization']['default'] else v for v in vmed]
            for v in vmed:
                label = f"{an}|{med}|{v}"
                w = os.path.join(ws, 'limits', f'{an}_{med}_{v}')
                r = cpp_run(card, f"{spec['name']}_{an}_{med}_{v}", med, ANALYSES[an], workdir=w, out_json=os.path.join(w, 'result.json'),
                            grid=grid, ccd=ccd, rootpy=rootpy, variant=v, transport=tr)
                res[label] = r['result'] and {k: r['result'][k] for k in ('mchi_MeV', 'sigma_UL_cm2', 'exposure_kg_year')}
    rep = dict(card=os.path.relpath(card, ws), variants=variants, analyses={k: ANALYSES[k] for k in L['analyses']}, limits=res)
    json.dump(rep, open(os.path.join(ws, 'limits.json'), 'w'), indent=1)
    try:
        _plot_limits(spec, ws, rep)
    except Exception as e:                                      # the figure is a convenience
        print(f'[dmchain] limits plot failed: {e!r}')
    return {'limits': 'limits.json', 'n_scans': len(res), 'plot': 'limits.png'}


def _plot_limits(spec, ws, rep):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    L = spec['limits']
    keys = sorted({tuple(k.split('|')[:2]) for k in rep['limits']})
    fig, axes = plt.subplots(1, len(keys), figsize=(3.6 * len(keys), 3.4), squeeze=False)
    for ax, (an, med) in zip(axes[0], keys):
        for k, v in rep['limits'].items():
            a, md, var = k.split('|')
            if (a, md) != (an, med) or not v:
                continue
            main = var == rep['variants'][0]
            ax.loglog(v['mchi_MeV'], v['sigma_UL_cm2'], color='#2a78d6', lw=1.8 if main else 0.9, ls='-' if main else '--',
                      label=f"{spec['name']} ({var})")
        ref = L.get('reference')
        tag = {'pattern_lowdc': '_lq', 'ne20_dc1e3': '_lq_ne20'}.get(an)
        f = os.path.join(S.REPO, 'data', 'benchmarks', 'integration', f'cpp_scan_{ref}_{med}{tag}.json') if ref else None
        if f and os.path.exists(f):
            rr = json.load(open(f))['result']
            ax.loglog(rr['mchi_MeV'], rr['sigma_UL_cm2'], color='#6b6b6b', lw=1.2, label=f'{ref} (same response)')
        ax.set_title(f'{an}, {med} mediator', fontsize=8); ax.set_xlabel(r'$m_\chi$ (MeV)')
        ax.legend(fontsize=6, frameon=False)
    axes[0][0].set_ylabel(r'$\bar\sigma_e$ 90% CL (cm$^2$)')
    fig.tight_layout(); fig.savefig(os.path.join(ws, 'limits.png'), dpi=140)


RUN = {'structure': run_structure, 'relax': run_relax, 'validate': run_validate, 'assess': run_assess, 'gw': run_gw, 'response': run_response, 'package': run_package,
       'soc': run_soc, 'large_q': run_large_q, 'ionization': run_ionization, 'transport': run_transport, 'ccdarksens': run_ccdarksens, 'limits': run_limits}
