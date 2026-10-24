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

STAGES = ['structure', 'response', 'package', 'ccdarksens']
DEPENDS = {'structure': ('structure',), 'response': ('structure', 'response'), 'package': ('structure', 'response', 'package', 'material'),
           'ccdarksens': ('structure', 'response', 'package', 'material', 'ccdarksens')}
MPI_STAGES = {'response'}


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


def atoms_from_ws(ws):
    from ase import Atoms
    d = json.load(open(os.path.join(ws, 'structure.json')))
    return Atoms(d['symbols'], cell=d['cell'], scaled_positions=d['scaled_positions'], pbc=d['pbc'])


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
    at = atoms_from_ws(ws)
    K = tuple(r['kpts'])
    # ground state redundantly on every rank (serial communicator, not written): the response code needs single-process wfs and
    # parallelises itself over the MPI world
    calc = ground_state(at, None, xc=r['xc'], kpts=K, ecut=r['ecut'], nbands=r['nbands'],
                        txt=os.path.join(ws, 'gs.txt') if world.rank == 0 else None, communicator=serial_comm)
    nv = int(round(calc.get_number_of_electrons())) // 2
    e = np.array([calc.get_eigenvalues(kpt=i) for i in range(len(calc.get_ibz_k_points()))])
    gap = float(e[:, nv].min() - e[:, nv - 1].max())
    target = r['gap_target_eV']
    eshift = (float(target) - gap) if target is not None else None
    qibz = calc.get_ibz_k_points()
    blocks = elf_at_q(calc, qibz, ecut=r['ecut_resp'], eshift=eshift, eta=r['eta'], nbands=r['nbands'], omegamax=r['omegamax'],
                      txt=os.path.join(ws, 'response.txt'), integrationmode=r['integrationmode'])
    if world.rank == 0:
        arrs = dict(gap_dft=gap, eshift=eshift if eshift is not None else 0.0, egap=float(target) if target is not None else gap,
                    K=np.array(K), ecut=r['ecut_resp'], eta=r['eta'], omega=blocks[0]['omega'], nq=len(blocks),
                    q_c=np.array([b['q_c'] for b in blocks]), weights=calc.get_k_point_weights(), xc=r['xc'])
        for n, b in enumerate(blocks):
            for key in ('qG', 'elf', 'elf0', 'eps_lf', 'eps_nolf'):
                arrs[f'{key}_{n}'] = b[key]
        np.savez_compressed(os.path.join(ws, 'response.npz'), **arrs)
    return {'response': 'response.npz'}


# ------------------------------------------------------------------ package
def klein_e_eh(gap_eV):
    """Mean e-h pair energy from the band gap with the empirical Klein-type relation used by CCDarkSens (docs, Sec. 4.1):
    eps = 2.67 Eg + 0.87 eV (Klein 1968 originally gives 2.8 Eg + 0.6 eV). Override with material.e_eh_eV when measured."""
    return 2.67 * gap_eV + 0.87


def run_package(spec, ws):
    sys.path.insert(0, os.path.join(S.REPO, 'src')); sys.path.insert(0, os.path.join(S.REPO, 'src', 'analysis'))
    from dmtargets.material_response import from_shell_blocks
    from elf_repro_compare import load_blocks
    st = json.load(open(os.path.join(ws, 'structure.json')))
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
    name = f"{spec['name']}_{spec['run']['tag']}.mrp.h5"
    mrp.save(os.path.join(ws, name))
    return {'mrp': name}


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
    ion = None
    if c.get('ccdarksens_dir'):
        cd = os.path.expanduser(c['ccdarksens_dir'])
        ion = os.path.join(out, f"p100K_gap{meta['E_gap_eV']:.3f}_eh{meta['e_eh_eV']:.3f}.csv")
        subprocess.run([sys.executable, os.path.join(cd, 'utils', 'build_p100K_scaled.py'), '--band-gap-eV', f"{meta['E_gap_eV']}",
                        '--eh-pair-eV', f"{meta['e_eh_eV']}", '--out', ion], check=True, cwd=cd)
    skel = dict(model={'type': 'dm_electron', 'rates_dir': os.path.join(out, 'rates', '{mediator}'),
                       'filename_template': 'dRdE_{material}_{mediator}_m{mchi_MeV}_s{sigma_e_cm2}.csv', 'material': spec['name'],
                       'Emin_eV': 0.0, 'Emax_eV': 50.0},
                detector={'density_g_cm3': meta['density_g_cm3'], 'band_gap_eV': meta['E_gap_eV'], 'eh_pair_eV': meta['e_eh_eV']},
                response={'charge_ionization': {'table_csv': ion}},
                _note='Merge into a CCDarkSens scan config (configs/examples/*.json); the Si skipper-CCD charge-transport/pattern response is '
                      'assumed by the downstream folds.')
    json.dump(skel, open(os.path.join(out, 'scan_config_fragment.json'), 'w'), indent=1)
    return {'rates': files[:3] + (['...'] if len(files) > 3 else []), 'n_rate_files': len(files), 'ionization': ion and os.path.relpath(ion, ws),
            'config_fragment': 'ccdarksens/scan_config_fragment.json'}


RUN = {'structure': run_structure, 'response': run_response, 'package': run_package, 'ccdarksens': run_ccdarksens}
