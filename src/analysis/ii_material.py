"""Momentum-conserving impact-ionization factors for any material from its own DFT bands (dmtargets.ii_kspace).
  bands: mpiexec -n 2 gpaw python ii_material.py bands NAME [N]  -> ~/work/ii/{NAME}_bands_N{N}.npz
  phase: python ii_material.py phase NAME [N]                    -> data/benchmarks/ii_{NAME}.json
NAME: a calibration material of the yield fit (Si, Ge, GaAs, C, CdTe; structures and measured gaps from yield_dos_ext / yield_fit_v4),
or any material via the chain (spec option ionization.momentum_conserving). Default GPAW PBE setups: the band dispersions near the
edges, which is all the factor uses, are insensitive to the semicore choice; the gap is set to the measured value (scissor).
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
W = os.path.expanduser('~/work/ii'); os.makedirs(W, exist_ok=True)
GAP = {'Si': 1.16, 'Ge': 0.74, 'GaAs': 1.51, 'C': 5.48, 'CdTe': 1.56}        # yield_fit_v4.MATS (low-T gaps)


def main(step, name, N):
    f = os.path.join(W, f'{name}_bands_N{N}.npz')
    if step == 'bands':
        from yield_dos_ext import structures
        from dmtargets.ii_kspace import full_grid_bands
        from gpaw.mpi import world
        atoms = structures()[name][0]
        E, nv = full_grid_bands(atoms, N, txt=os.path.join(W, f'{name}_N{N}.txt'))
        if world.rank == 0:
            np.savez(f, E=E, nval=nv, N=N)
    else:
        from dmtargets.ii_kspace import factors_from_bands
        d = np.load(f)
        _, summ = factors_from_bands(d['E'], int(d['nval']), GAP[name])
        summ['material'] = name
        json.dump(summ, open(os.path.join(ROOT, 'data', 'benchmarks', f'ii_{name}.json'), 'w'), indent=1)
        print(name, 'thresholds e', summ['threshold_e_eV'], 'h', summ['threshold_h_eV'])


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 20)
