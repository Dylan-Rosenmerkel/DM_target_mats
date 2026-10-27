"""Machine-learned-potential pre-relaxation (plan item R1), run in the ML environment (micromamba env 'mlip').

Relaxes a structure (autorelax structure JSON) with an r2SCAN-trained universal potential, keeping its symmetry, so that the DFT
relaxation in dftkit.autorelax starts close to its minimum (fewer expensive DFT force/stress steps and Pulay re-basis cycles).
Usage: python mlip_prerelax.py IN.json OUT.json [--model mace-matpes-r2scan-0] [--mode cell|z] [--fmax 1e-3]
"""
import argparse
import json
import time
import warnings

import numpy as np

warnings.filterwarnings('ignore')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('inp'); ap.add_argument('out')
    ap.add_argument('--model', default='mace-matpes-r2scan-0')
    ap.add_argument('--mode', default='cell', choices=['cell', 'z'])
    ap.add_argument('--fmax', type=float, default=1e-3)
    a = ap.parse_args()
    from ase import Atoms
    from ase.constraints import FixSymmetry
    from ase.filters import FrechetCellFilter
    from ase.optimize import BFGS
    from mace.calculators import mace_mp
    d = json.load(open(a.inp))
    at = Atoms(d['symbols'], cell=d['cell'], scaled_positions=d['scaled_positions'], pbc=d.get('pbc', True))
    cp0 = at.cell.cellpar()
    at.calc = mace_mp(model=a.model, device='cpu', default_dtype='float64')
    at.set_constraint(FixSymmetry(at))
    t = time.time()
    opt = BFGS(FrechetCellFilter(at) if a.mode == 'cell' else at, logfile=None)
    opt.run(fmax=a.fmax, steps=1000)
    at.set_constraint()
    json.dump(dict(symbols=at.get_chemical_symbols(), cell=np.asarray(at.cell).tolist(), scaled_positions=at.get_scaled_positions().tolist(),
                   pbc=[bool(v) for v in at.pbc], mlip=dict(model=a.model, mode=a.mode, steps=opt.nsteps, seconds=time.time() - t,
                                                             cellpar_in=[float(x) for x in cp0], cellpar_out=[float(x) for x in at.cell.cellpar()])),
              open(a.out, 'w'), indent=1)


if __name__ == '__main__':
    main()
