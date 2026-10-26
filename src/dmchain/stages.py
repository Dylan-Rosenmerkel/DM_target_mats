"""dmchain stages. Each stage: run(spec, ws) -> dict of outputs (paths relative to the workspace). Contracts between stages are files:

structure.json   {symbols, cell, scaled_positions, volume_A3, mass_eV, density_g_cm3, formula, n_atoms, source}
response.npz     elf_repro format: omega, q_c, weights, qG_n, elf_n, elf0_n, eps_lf_n, eps_nolf_n, gap_dft, eshift, egap, eta, K, ecut, nq
*.mrp.h5         dmtargets material response package (src/dmtargets/material_response.py)
ccdarksens/      rate CSVs (CCDarkSens contract), P(n_e|E) table, scan-config skeleton
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import numpy as np

from . import spec as S

STAGES = ['structure', 'relax', 'validate', 'response', 'package', 'ionization', 'ccdarksens']
DEPENDS = {'structure': ('structure',), 'relax': ('structure', 'relax'), 'validate': ('structure', 'relax', 'validate'),
           'response': ('structure', 'relax', 'validate', 'response'),
           'package': ('structure', 'relax', 'validate', 'response', 'package', 'material'),
           'ionization': ('structure', 'relax', 'validate', 'response', 'material', 'ionization'),
           'ccdarksens': ('structure', 'relax', 'validate', 'response', 'package', 'material', 'ionization', 'ccdarksens')}
MPI_STAGES = {'relax', 'validate', 'response'}
OPTIONAL = {'relax', 'validate', 'ionization'}                                   # skipped unless <stage>.enabled is true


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
    return Atoms(d['symbols'], cell=d['cell'], scaled_positions=d['scaled_positions'], pbc=d['pbc'])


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
        setup_paths.insert(0, os.path.expanduser(path))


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
            robust_scf(at, xc, gpw, kpts=tuple(v['kpts']))
            r = soc_gap(gpw, kset, lab)
            res['gaps'][xc] = dict(indirect=r['indirect'], direct=r['direct'], vbm_at=r['vbm_at'], cbm_at=r['cbm_at'], method='points+cubes')
            gridref[xc] = (r['indirect'], gpw)
        elif xc == 'tb09':
            calc = robust_scf(at, 'tb09', os.path.join(ws, 'validate_tb09.gpw'), kpts=tuple(v['kpts']))
            res['gaps'][xc] = dict(indirect=grid_gap(calc), method=f"SCF grid {v['kpts']}")
        elif xc == 'hse06':
            a = at.copy()
            a.calc = GPAW(mode=PW(v['hse_ecut']), xc='HSE06', kpts={'size': tuple(v['hse_kpts']), 'gamma': True},
                          occupations=FermiDirac(0.05), convergence={'density': 1e-6, 'eigenstates': 1e-8},
                          txt=os.path.join(ws, 'validate_hse06.txt'))
            a.get_potential_energy()
            g = grid_gap(a.calc); corr = None
            ref = 'r2scan' if 'r2scan' in gridref else ('pbe' if 'pbe' in gridref else None)
            if ref and gridref[ref][0] > 0:                        # reference must be gapped for the dispersion correction
                b = at.copy()
                b.calc = GPAW(gridref[ref][1], txt=None).fixed_density(kpts={'size': tuple(v['hse_kpts']), 'gamma': True}, symmetry='off')
                corr = gridref[ref][0] - grid_gap(b.calc)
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
            if f.startswith('validate_') and f.endswith('.gpw'):
                os.remove(os.path.join(ws, f))
    return {'validation': 'validation.json'}


def resolve_gap_target(spec, ws):
    """response.gap_target_eV: a number (eV), null (no scissor), or {'from_validation': '<functional>'} (a computed gap from
    validation.json, for materials without a measured gap)."""
    t = spec['response']['gap_target_eV']
    if isinstance(t, dict):
        val = json.load(open(os.path.join(ws, 'validation.json')))
        return float(val['gaps'][t['from_validation']]['indirect'])
    return t


# ------------------------------------------------------------------ response (GPAW RPA; runs under mpiexec ... gpaw python)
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
    calc = ground_state(at, None, xc=r['xc'], kpts=K, ecut=r['ecut'], nbands=r['nbands'],
                        txt=os.path.join(ws, 'gs.txt') if world.rank == 0 else None, communicator=serial_comm)
    nv = int(round(calc.get_number_of_electrons())) // 2
    e = np.array([calc.get_eigenvalues(kpt=i) for i in range(len(calc.get_ibz_k_points()))])
    gap = float(e[:, nv].min() - e[:, nv - 1].max())
    target = resolve_gap_target(spec, ws)
    eshift = (float(target) - gap) if target is not None else None
    qibz = calc.get_ibz_k_points()
    mode = r.get('broadening', 'extrapolate')
    if mode == 'tetrahedron' and eshift is not None:
        raise ValueError('broadening: tetrahedron cannot be combined with a scissor (GPAW asserts); use extrapolate')
    runs = {'lorentzian': [('response.npz', r['eta'], 'point integration')],
            'extrapolate': [('response.npz', r['eta'], 'point integration'), ('response_eta2.npz', 2 * r['eta'], 'point integration')],
            'tetrahedron': [('response.npz', r['eta'], 'tetrahedron integration')]}[mode]
    for fname, eta, imode in runs:
        blocks = elf_at_q(calc, qibz, ecut=r['ecut_resp'], eshift=eshift, eta=eta, nbands=r['nbands'], omegamax=r['omegamax'],
                          txt=os.path.join(ws, fname.replace('.npz', '.txt')), integrationmode=imode)
        if world.rank == 0:
            arrs = dict(gap_dft=gap, eshift=eshift if eshift is not None else 0.0, egap=float(target) if target is not None else gap,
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


# ------------------------------------------------------------------ ionization yield (optional): P(n_e|E) from the material's DOS
def run_ionization(spec, ws):
    """Impact-ionization cascade MC (dmtargets.ionization) on the DFT DOS of this material (ground state with xc_dos; conduction band
    referenced to the response gap E_gap). r: given, or calibrated to target_eps_eV, or taken from a calibration material (default: Si
    with eps = 3.8 eV, the p100K value; computed once and cached in the workspace). Writes ionization_table.csv (CCDarkSens layout) and
    ionization.json (eps, Fano, r)."""
    sys.path.insert(0, os.path.join(S.REPO, 'src'))
    from gpaw import GPAW, PW, FermiDirac
    from dftkit.gpaw_gap import XC
    from dmtargets.ionization import CascadeMC, calibrate_r, dos_from_gpaw, write_ccdarksens_table
    io = spec['ionization']
    egap = resolve_gap_target(spec, ws)
    if egap is None:
        egap = float(np.load(os.path.join(ws, 'response.npz'))['egap'])

    def dos_of(atoms, tag):
        f = os.path.join(ws, f'dos_{tag}.npz')
        if not os.path.exists(f):
            atoms.calc = GPAW(mode=PW(io['ecut']), xc=XC.get(io['xc_dos'], io['xc_dos']), kpts={'size': tuple(io['kpts']), 'gamma': True},
                              occupations=FermiDirac(0.01), txt=os.path.join(ws, f'dos_{tag}.txt'))
            atoms.get_potential_energy()
            nb = int(round(atoms.calc.get_number_of_electrons())) // 2 + 16
            calc = atoms.calc.fixed_density(nbands=nb, convergence={'bands': nb - 4}, txt=os.path.join(ws, f'dos_{tag}_bands.txt'))
            Ev, gv, Ec, gc, g0 = dos_from_gpaw(calc, width=0.1)
            np.savez(f, Ev=Ev, gv=gv, Ec=Ec, gc=gc, Eg_dft=g0)
        return np.load(f)

    cal = io['calibration']
    ratio = io['Eth_over_Eg'] if io['Eth_over_Eg'] is not None else cal['Eth_over_Eg']
    eth = ratio * egap
    r = io['r'] if io['r'] is not None else cal['r']
    if io['target_eps_eV']:                                     # measured pair energy for this material: refit r at fixed threshold
        d = dos_of(atoms_from_ws(ws), 'target')
        r, _ = calibrate_r(lambda x: CascadeMC(d['Ev'], d['gv'], d['Ec'], d['gc'], egap, io['hw_ph_eV'], x, Eth=eth), io['target_eps_eV'])
    d = dos_of(atoms_from_ws(ws), 'target')
    mc = CascadeMC(d['Ev'], d['gv'], d['Ec'], d['gc'], egap, io['hw_ph_eV'], r, Eth=eth)
    E = np.round(np.arange(io['dE_eV'], io['E_max_eV'] + 1e-9, io['dE_eV']), 4)
    P = mc.table(E, nmax=io['nmax'], n_events=io['n_events'])
    write_ccdarksens_table(os.path.join(ws, 'ionization_table.csv'), E, P)
    eps, fano = mc.mean_pair_energy(io['E_max_eV'], 4 * io['n_events'])
    json.dump(dict(method='cascade MC on DFT DOS', r=r, E_th_eV=eth, E_gap_eV=egap, hw_ph_eV=io['hw_ph_eV'], eps_eV=eps, fano=fano, xc_dos=io['xc_dos']),
              open(os.path.join(ws, 'ionization.json'), 'w'), indent=1)
    return {'table': 'ionization_table.csv', 'summary': 'ionization.json', 'eps_eV': eps, 'fano': fano, 'r': r}


# ------------------------------------------------------------------ ccdarksens inputs
def _axis(spec_axis):
    if isinstance(spec_axis, dict) and 'logspace' in spec_axis:
        a, b, n = spec_axis['logspace']; return list(np.geomspace(a, b, int(n)))
    return [float(v) for v in spec_axis]


def run_ccdarksens(spec, ws):
    """Rate CSVs (CCDarkSens contract, file names dRdE_{material}_{mediator}_m{mchi:.6f}_s{sigma:.1e}.csv) at sigma_ref for every mass
    and mediator (rates are linear in sigma; CCDarkSens' grid tool or a rescale gives other sigmas), the P(n_e|E) table remapped from
    CCDarkSens' Si p100K table with (E_gap, e_eh) if ccdarksens_dir is set, and a scan-config skeleton."""
    c = spec['ccdarksens']
    sys.path.insert(0, os.path.join(S.REPO, 'integrations', 'ccdarksens', 'python'))
    from ccdarkphys.elf.entry import compute_dRdE, load_mrp
    mrp = os.path.join(ws, f"{spec['name']}_{spec['run']['tag']}.mrp.h5")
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
    if os.path.exists(os.path.join(ws, 'ionization_table.csv')) and spec['ionization'].get('enabled'):
        import shutil
        ion = os.path.join(out, 'ionization_table_cascadeMC.csv'); shutil.copy2(os.path.join(ws, 'ionization_table.csv'), ion)
        ij = json.load(open(os.path.join(ws, 'ionization.json')))
        variants['cascade_mc'] = dict(table_csv=ion, pair_energy_eV=round(ij['eps_eV'], 4), fano=round(ij['fano'], 4),
                                      source=f"cascade MC on the {ij.get('xc_dos', 'DFT')} DOS, r = {ij['r']}, E_th = {ij['E_th_eV']:.3f} eV")
    if c.get('ccdarksens_dir'):
        cd = os.path.expanduser(c['ccdarksens_dir'])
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


RUN = {'structure': run_structure, 'relax': run_relax, 'validate': run_validate, 'response': run_response, 'package': run_package,
       'ionization': run_ionization, 'ccdarksens': run_ccdarksens}
