"""Momentum-conserving impact-ionization factors for any material from its own DFT bands (dmtargets.ii_kspace).
  bands: mpiexec -n 2 gpaw python ii_material.py bands NAME [N]  -> ~/work/ii/{NAME}_bands_N{N}.npz
  phase: python ii_material.py phase NAME [N]                    -> data/benchmarks/ii_{NAME}.json
NAME: a calibration material of the yield fit (Si, Ge, GaAs, C, CdTe; structures and measured gaps from yield_dos_ext / yield_fit_v4),
or ws:<chain workspace> (e.g. ws:~/work/dmchain/SrSn2As2/newmat -> tag SrSn2As2_newmat; relaxed structure, response gap),
or any material via the chain (spec option ionization.momentum_conserving). Default GPAW PBE setups: the band dispersions near the
edges, which is all the factor uses, are insensitive to the semicore choice; the gap is set to the measured value (scissor).
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
W = dmt_expand('~/work/ii'); os.makedirs(W, exist_ok=True)
GAP = {'Si': 1.16, 'Ge': 0.74, 'GaAs': 1.51, 'C': 5.48, 'CdTe': 1.56}        # yield_fit_v4.MATS (low-T gaps)


def _target(name):
    """(atoms, gap): calibration material by name, or a chain workspace 'ws:<path>' (relaxed structure, response gap)."""
    if name.startswith('ws:'):
        ws = dmt_expand(name[3:])
        from dmchain.stages import atoms_from_ws
        rz = os.path.join(ws, 'response.npz')
        gap = float(np.load(rz)['egap']) if os.path.exists(rz) else float(json.load(open(os.path.join(ws, 'ionization.json')))['E_gap_eV'])
        return atoms_from_ws(ws), gap
    from yield_dos_ext import structures
    return structures()[name][0], GAP[name]


def tag_of(name):
    """File tag: the material name, or '<material>_<tag>' for a workspace ws:~/work/dmchain/<material>/<tag>."""
    if not name.startswith('ws:'):
        return name
    return '_'.join(os.path.normpath(dmt_expand(name[3:])).split(os.sep)[-2:])


def main(step, name, N):
    tag = tag_of(name)
    f = os.path.join(W, f'{tag}_bands_N{N}.npz')
    if step == 'bands':
        from dmtargets.ii_kspace import full_grid_bands
        from gpaw.mpi import world
        atoms, _ = _target(name)
        E, nv = full_grid_bands(atoms, N, txt=os.path.join(W, f'{tag}_N{N}.txt'))
        if world.rank == 0:
            np.savez(f, E=E, nval=nv, N=N, recip=2 * np.pi * atoms.cell.reciprocal())
    else:
        from dmtargets.ii_kspace import factors_from_bands
        d = np.load(f)
        _, summ = factors_from_bands(d['E'], int(d['nval']), _target(name)[1])
        summ['material'] = name
        json.dump(summ, open(os.path.join(ROOT, 'data', 'benchmarks', f'ii_{tag}.json'), 'w'), indent=1)
        print(name, 'thresholds e', summ['threshold_e_eV'], 'h', summ['threshold_h_eV'])


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 20)
