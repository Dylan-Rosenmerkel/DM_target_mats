"""Automated, restartable structure relaxation (GPAW plane waves) for the dmchain relax stage.

What it automates, in order (each step writes a JSON record and is skipped when its record exists, so a killed run resumes):
  (R1, optional `mlip`): each relaxation starts from an ML-potential pre-relaxed structure (dftkit.mlip_prerelax).
  0. PAW datasets: missing ones (e.g. Si.PBEsol) are generated with gpaw-setup.
  1. symmetry: space group of the input (spglib); FixSymmetry keeps it during relaxation; checked again at the end.
  2. convergence: plane-wave cutoff and k-point density raised until forces and stress change by less than the tolerances
     (single points at the input structure, PBEsol by default; stress needs a higher cutoff than forces).
  3. relaxation per functional (default PBEsol and r2SCAN): positions first, then cell + positions (FrechetCellFilter), each with a
     BFGS trajectory that a restart continues from; after a cell relaxation the plane-wave basis is rebuilt at the new cell and the
     relaxation repeated until the volume changes by less than vol_tol (removes Pulay stress).
  4. checks: residual forces / stress, space group preserved, optional rattle test (small symmetry-breaking displacement, short free
     relaxation: an energy drop flags a dynamically unstable high-symmetry structure).
  5. report: lattice parameters, volume and internal coordinates per functional, errors against a reference (experimental) lattice
     when given, the spread between functionals as a structural uncertainty, and the chosen structure (rule: `prefer` order).
Modes: 'cell' (full relaxation), 'z' (internal coordinates at the input cell, e.g. a measured lattice), 'both' (z at the input cell is
the chosen structure; the cell relaxation is reported as a lattice check).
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

import numpy as np

DEFAULTS = dict(functionals=['pbesol', 'r2scan'], prefer=['r2scan', 'pbesol', 'pbe'], mode='both',
                ecut_ladder=[500, 600, 700, 800, 900], kspacing_ladder=[0.30, 0.25, 0.20, 0.16],   # k spacing in 1/A (2 pi included)
                conv_xc='pbesol', conv_force_meV_A=5.0, conv_stress_GPa=0.2,
                fmax=0.005, smax_GPa=0.05, vol_tol=0.001, max_cycles=4, max_steps=300, smearing=0.05,
                rattle=dict(enabled=False, amplitude_A=0.03, steps=40, drop_meV_atom=1.0), reference=None, reference_positions=None,
                mlip=None)   # e.g. {model: mace-matpes-r2scan-0}: pre-relax each run with an ML potential (dftkit.mlip_prerelax)
GPA = 160.21766208                                    # eV/A^3 -> GPa


def ensure_setups(symbols, xc):
    """Generate missing PAW datasets (e.g. Si.PBEsol) with gpaw-setup into the first GPAW_SETUP_PATH directory (rank 0)."""
    import subprocess
    from gpaw import setup_paths
    from gpaw.xc import XC as GXC
    from dftkit.gpaw_gap import XC
    xc = xc[:-3] if xc.lower().endswith('-d4') else xc      # dispersion-corrected functionals use the base functional's datasets
    name = GXC(XC.get(xc, xc)).get_setup_name()
    semicore = {'Ga': '[Ar]', 'Ge': '[Ar]', 'Zn': '[Ar]', 'In': '[Kr]', 'Sn': '[Kr]', 'Cd': '[Kr]'}   # d shell in valence, as our PBE sets
    dirs = [dmt_expand(d) for d in os.environ.get('GPAW_SETUP_PATH', '').split(':') if d] + list(setup_paths)
    made = []
    for el in sorted(set(symbols)):
        if any(os.path.exists(os.path.join(d, f'{el}.{name}{ext}')) for d in dirs for ext in ('', '.gz')):
            continue
        if _rank0() and dirs:
            env = {k: v for k, v in os.environ.items() if not k.startswith(('OMPI_', 'PMIX_', 'PMI_', 'OPAL_', 'HYDRA_'))}
            cmd = ['gpaw-setup', el, '-f', name] + ([f'--core={semicore[el]}'] if el in semicore else [])
            r = subprocess.run(cmd, cwd=dirs[0], env=env, capture_output=True, text=True)   # MPI env stripped: no nested MPI_Init
            if r.returncode:
                raise RuntimeError(f'gpaw-setup {el} {name} failed:\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}')
            made.append(f'{el}.{name}')
    from gpaw.mpi import world
    world.barrier()
    return made


def _calc(xc, ecut, kpts, smearing, txt, comm=None, symmetry=None, gentle=False):
    """GPAW plane-wave calculator; '<xc>-d4' (e.g. 'r2scan-d4') adds Grimme's D4 dispersion (dftd4) to energy, forces and stress."""
    if xc.lower().endswith('-d4'):
        from ase.calculators.mixing import SumCalculator
        from dftd4.ase import DFTD4
        base = xc[:-3]
        d4 = {'r2scan': 'r2SCAN', 'pbe': 'PBE', 'pbesol': 'PBEsol', 'scan': 'SCAN', 'tpss': 'TPSS'}.get(base.lower(), base)
        return SumCalculator([_calc(base, ecut, kpts, smearing, txt, comm, symmetry, gentle), DFTD4(method=d4)])
    from gpaw import GPAW, PW, FermiDirac
    from dftkit.gpaw_gap import XC
    kw = dict(communicator=comm) if comm is not None else {}
    if gentle:                                         # retry settings for unstable SCF (meta-GGA + semicore d: GaAs r2SCAN)
        from gpaw.mixer import Mixer
        kw.update(mixer=Mixer(0.05, 5, 50), nbands='130%', maxiter=500)
    return GPAW(mode=PW(ecut), xc=XC.get(xc, xc), kpts={'size': tuple(int(k) for k in kpts), 'gamma': True},
                occupations=FermiDirac(smearing), txt=txt, symmetry=symmetry or {'point_group': True}, **kw)


def kgrid(atoms, spacing):
    """Monkhorst-Pack sizes with reciprocal spacing <= `spacing` (1/A, 2 pi included)."""
    rec = 2 * np.pi * np.linalg.norm(atoms.cell.reciprocal(), axis=1)
    return [max(1, int(np.ceil(r / spacing))) for r in rec]


def spacegroup(atoms, symprec=1e-3):
    import spglib
    cell = (np.asarray(atoms.cell), atoms.get_scaled_positions(), atoms.get_atomic_numbers())
    return spglib.get_spacegroup(cell, symprec=symprec)


def _rank0():
    from gpaw.mpi import world
    return world.rank == 0


def _save(path, obj):
    if _rank0():
        json.dump(obj, open(path, 'w'), indent=1, default=float)


def _atoms_dict(a):
    return dict(symbols=a.get_chemical_symbols(), cell=np.asarray(a.cell).tolist(), scaled_positions=a.get_scaled_positions().tolist(),
                pbc=[bool(v) for v in a.pbc])


def _atoms_from(d):
    from ase import Atoms
    return Atoms(d['symbols'], cell=d['cell'], scaled_positions=d['scaled_positions'], pbc=d.get('pbc', True))


def converge(atoms, wd, c):
    """Step 2: smallest (ecut, k spacing) for which the next ladder step changes forces < conv_force and stress < conv_stress."""
    f = os.path.join(wd, 'convergence.json')
    if os.path.exists(f):
        return json.load(open(f))
    rec = {'ecut': [], 'k': []}

    def point(ecut, ksp):
        a = atoms.copy()
        a.calc = _calc(c['conv_xc'], ecut, kgrid(a, ksp), c['smearing'], os.path.join(wd, f'conv_{ecut}_{ksp}.txt'))
        return a.get_forces(), a.get_stress(voigt=True) * GPA

    k0 = c['kspacing_ladder'][1]
    prev = None; ecut = c['ecut_ladder'][-1]
    for e in c['ecut_ladder']:
        F, S = point(e, k0)
        if prev is not None:
            dF, dS = 1e3 * np.abs(F - prev[1]).max(), np.abs(S - prev[2]).max()
            rec['ecut'].append(dict(ecut=prev[0], next=e, dF_meV_A=float(dF), dS_GPa=float(dS)))
            if dF < c['conv_force_meV_A'] and dS < c['conv_stress_GPa']:
                ecut = prev[0]; break
        prev = (e, F, S)
    prev = None; ksp = c['kspacing_ladder'][-1]
    for s in c['kspacing_ladder']:
        F, S = point(ecut, s)
        if prev is not None:
            dF, dS = 1e3 * np.abs(F - prev[1]).max(), np.abs(S - prev[2]).max()
            rec['k'].append(dict(spacing=prev[0], next=s, kpts=kgrid(atoms, prev[0]), dF_meV_A=float(dF), dS_GPa=float(dS)))
            if dF < c['conv_force_meV_A'] and dS < c['conv_stress_GPa']:
                ksp = prev[0]; break
        prev = (s, F, S)
    out = dict(ecut=int(ecut), kspacing=float(ksp), kpts=kgrid(atoms, ksp), steps=rec)
    _save(f, out)
    return out


def _bfgs(obj, traj, log, fmax, steps, maxstep=0.2):
    """BFGS with a capped step (cell relaxations: 0.05, so one bad Hessian update cannot move the volume by several percent,
    as seen for SrSn2As2/r2SCAN: a 9.312 -> 9.679 A jump from a nearly converged cell)."""
    from ase.io.trajectory import Trajectory
    from ase.optimize import BFGS
    opt = BFGS(obj, logfile=log, maxstep=maxstep, trajectory=Trajectory(traj, 'a', obj.atoms if hasattr(obj, 'atoms') else obj))
    opt.run(fmax=fmax, steps=steps)
    return opt.nsteps


def _resume(atoms, traj):
    """Continue an interrupted run from the lowest-energy frame of its trajectory (not the last one, which may be a bad step)."""
    if os.path.exists(traj) and os.path.getsize(traj) > 0:
        from ase.io import read
        try:
            frames = read(traj, index=':')
            last = min(frames, key=lambda f: f.get_potential_energy())
            atoms.set_cell(last.cell, scale_atoms=False); atoms.set_scaled_positions(last.get_scaled_positions())
        except Exception:
            pass
    return atoms


def mlip_prerelax(atoms, mode, wd, c):
    """R1: relax `atoms` with an ML potential in the 'mlip' micromamba env (rank 0), so the DFT relaxation starts near its minimum.
    Cached in mlip_<mode>.json; returns the pre-relaxed Atoms (unchanged atoms if the ML step fails)."""
    import subprocess
    from gpaw.mpi import world
    f = os.path.join(wd, f'mlip_{mode}.json')
    if not os.path.exists(f) and world.rank == 0:
        src = os.path.join(wd, f'mlip_{mode}_in.json')
        json.dump(_atoms_dict(atoms), open(src, 'w'))
        env = {k: v for k, v in os.environ.items() if not k.startswith(('OMPI_', 'PMIX_', 'PMI_', 'OPAL_', 'HYDRA_'))}
        env['MAMBA_ROOT_PREFIX'] = dmt_expand(c['mlip'].get('mamba_root', '~/opt/mamba/root'))
        cmd = [dmt_expand(c['mlip'].get('micromamba', '~/opt/mamba/micromamba')), 'run', '-n', c['mlip'].get('env', 'mlip'), 'python',
               os.path.join(os.path.dirname(os.path.abspath(__file__)), 'mlip_prerelax.py'), src, f,
               '--model', c['mlip'].get('model', 'mace-matpes-r2scan-0'), '--mode', 'cell' if mode == 'cell' else 'z']
        subprocess.run(cmd, env=env, capture_output=True, text=True)
    world.barrier()
    return _atoms_from(json.load(open(f))) if os.path.exists(f) else atoms


def relax_one(atoms0, xc, mode, conv, wd, c):
    """Step 3 for one functional and mode ('z' or 'cell'); restartable. Returns the record (also written to relax_<xc>_<mode>.json)."""
    from ase.constraints import FixSymmetry
    from ase.filters import FrechetCellFilter
    f = os.path.join(wd, f'relax_{xc}_{mode}.json')
    if os.path.exists(f):
        return json.load(open(f))
    start = mlip_prerelax(atoms0, mode, wd, c) if c.get('mlip') else atoms0
    a = _resume(start.copy(), os.path.join(wd, f'relax_{xc}_{mode}.traj'))
    cycles = []
    for cyc in range(c['max_cycles']):
        v0 = a.get_volume()
        for attempt in (0, 1):                               # attempt 1: gentle mixing, more bands, from the best frame so far
            try:
                a.calc = _calc(xc, conv['ecut'], conv['kpts'], c['smearing'],
                               os.path.join(wd, f'relax_{xc}_{mode}_c{cyc}' + ('_retry' if attempt else '') + '.txt'), gentle=bool(attempt))
                a.set_constraint(FixSymmetry(a))
                n = _bfgs(a, os.path.join(wd, f'relax_{xc}_{mode}.traj'), os.path.join(wd, f'relax_{xc}_{mode}.log'),
                          max(c['fmax'] * 4, 0.02), c['max_steps'])          # positions first (cheap, removes large forces)
                if mode == 'cell':
                    flt = FrechetCellFilter(a, scalar_pressure=0.0)
                    n += _bfgs(flt, os.path.join(wd, f'relax_{xc}_{mode}.traj'), os.path.join(wd, f'relax_{xc}_{mode}.log'),
                               c['fmax'], c['max_steps'], maxstep=0.05)
                else:
                    n += _bfgs(a, os.path.join(wd, f'relax_{xc}_{mode}.traj'), os.path.join(wd, f'relax_{xc}_{mode}.log'),
                               c['fmax'], c['max_steps'])
                break
            except Exception as err:                         # SCF failure (e.g. Fermi-level root finding): one gentle retry
                if attempt:
                    raise
                a.set_constraint()
                a = _resume(a, os.path.join(wd, f'relax_{xc}_{mode}.traj'))
                cycles.append(dict(cycle=cyc, retry=f'{type(err).__name__}: {err}'[:200]))
        dv = abs(a.get_volume() / v0 - 1)
        cycles.append(dict(cycle=cyc, steps=n, dV=float(dv)))
        if mode == 'z' or dv < c['vol_tol']:
            break                                                        # basis rebuilt at the new cell in the next cycle otherwise
    F = a.get_forces(); S = a.get_stress(voigt=True) * GPA; E = a.get_potential_energy()
    a.set_constraint()
    rec = dict(xc=xc, mode=mode, cycles=cycles, energy_eV=float(E), fmax_eV_A=float(np.abs(F).max()), stress_GPa=S.tolist(),
               cellpar=[float(v) for v in a.cell.cellpar()], volume_A3=float(a.get_volume()), spacegroup=spacegroup(a),
               converged=bool(np.abs(F).max() < 2 * c['fmax'] and (mode == 'z' or np.abs(S).max() < max(c['smax_GPa'], 0.1))),
               atoms=_atoms_dict(a))
    _save(f, rec)
    return rec


def rattle_test(atoms, xc, conv, wd, c):
    """Step 4 (optional): displace atoms randomly (no symmetry), relax briefly; report the energy drop per atom."""
    f = os.path.join(wd, f'rattle_{xc}.json')
    if os.path.exists(f):
        return json.load(open(f))
    from ase.optimize import BFGS
    a = atoms.copy()
    a.calc = _calc(xc, conv['ecut'], conv['kpts'], c['smearing'], os.path.join(wd, f'rattle_{xc}.txt'), symmetry='off',
                   gentle=True)                     # no symmetry: the less stable SCF (GaAs r2SCAN failed here without it)
    e0 = a.get_potential_energy()
    a.rattle(stdev=c['rattle']['amplitude_A'], seed=7)
    BFGS(a, logfile=os.path.join(wd, f'rattle_{xc}.log')).run(fmax=0.01, steps=c['rattle']['steps'])
    drop = (e0 - a.get_potential_energy()) / len(a) * 1e3
    rec = dict(xc=xc, energy_drop_meV_atom=float(drop), unstable=bool(drop > c['rattle']['drop_meV_atom']), spacegroup_after=spacegroup(a, 0.05))
    _save(f, rec)
    return rec


def compare(rec, reference):
    """Lattice errors (%) against a reference cell (cellpar list or Atoms dict)."""
    if reference is None:
        return None
    ref = reference.get('cellpar') if isinstance(reference, dict) else reference
    return {k: 100 * (rec['cellpar'][i] / ref[i] - 1) for i, k in enumerate(('a', 'b', 'c')) if ref[i]}


def autorelax(atoms, wd, cfg=None):
    """Run steps 1-5 in `wd`; returns the report dict and writes autorelax.json + structure_<xc>_<mode>.json."""
    c = {**DEFAULTS, **(cfg or {})}
    c['rattle'] = {**DEFAULTS['rattle'], **((cfg or {}).get('rattle') or {})}
    os.makedirs(wd, exist_ok=True)
    made = [m for xc in set(c['functionals'] + [c['conv_xc']]) for m in ensure_setups(atoms.get_chemical_symbols(), xc)]
    sg0 = spacegroup(atoms)
    conv = converge(atoms, wd, c)
    modes = {'cell': ['cell'], 'z': ['z'], 'both': ['z', 'cell']}[c['mode']]
    runs = {}
    for xc in c['functionals']:
        for m in modes:
            r = relax_one(atoms, xc, m, conv, wd, c)
            r['lattice_error_pct'] = compare(r, c['reference'] or (dict(cellpar=list(atoms.cell.cellpar())) if m == 'cell' else None))
            if c['reference_positions'] is not None:            # measured internal coordinates (scaled), compared in the relaxed cell
                d = (np.asarray(r['atoms']['scaled_positions']) - np.asarray(c['reference_positions']) + 0.5) % 1.0 - 0.5
                r['max_position_error_A'] = float(np.linalg.norm(d @ np.asarray(r['atoms']['cell']), axis=1).max())
            runs[f'{xc}_{m}'] = r
    pick_mode = 'z' if c['mode'] in ('z', 'both') else 'cell'
    order = [x for x in c['prefer'] if x in c['functionals']] + [x for x in c['functionals'] if x not in c['prefer']]
    chosen = f'{order[0]}_{pick_mode}'
    cellpars = np.array([r['cellpar'] for k, r in runs.items() if k.endswith('_cell')]) if 'cell' in modes else None
    pos = np.array([r['atoms']['scaled_positions'] for k, r in runs.items() if k.endswith(f'_{pick_mode}')])
    spread = dict(cellpar_range=(np.ptp(cellpars, axis=0).tolist() if cellpars is not None and len(cellpars) > 1 else None),
                  max_internal_shift_A=(float(np.abs(((pos - pos[0] + 0.5) % 1 - 0.5) @ np.asarray(atoms.cell)).max()) if len(pos) > 1 else None))
    rat = rattle_test(_atoms_from(runs[chosen]['atoms']), order[0], conv, wd, c) if c['rattle']['enabled'] else None
    rep = dict(setups_generated=made, spacegroup_in=sg0, convergence=conv, runs={k: {kk: vv for kk, vv in r.items() if kk != 'atoms'} for k, r in runs.items()},
               chosen=chosen, spacegroup_out=runs[chosen]['spacegroup'], symmetry_kept=runs[chosen]['spacegroup'] == sg0,
               spread_between_functionals=spread, rattle=rat, config=c)
    _save(os.path.join(wd, 'autorelax.json'), rep)
    for k, r in runs.items():
        _save(os.path.join(wd, f'structure_{k}.json'), r['atoms'])
    return rep, _atoms_from(runs[chosen]['atoms'])


def load_structure(path):
    """Atoms from an autorelax structure JSON (structure_<xc>_<mode>.json); usable as a dmchain structure builder
    (builder: 'dftkit.autorelax:load_structure', kwargs: {path: ...}, relative to the repository)."""
    root = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
    return _atoms_from(json.load(open(path if os.path.isabs(path) else os.path.join(root, path))))
