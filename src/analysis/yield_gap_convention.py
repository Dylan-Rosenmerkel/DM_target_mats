"""Charge-yield calibration vs the Si gap convention (open item from the dmchain Si run, 2026-10-25).

The cascade model's threshold is E_th = (E_th/E_g) * E_g. The original fit to CCDarkSens's Si p100K table used E_g = 1.2 eV
(p100K convention) -> E_th = 2.70 eV = 2.25 E_g; the chain scissors Si to 1.11 eV (DarkELF), so the transferred ratio gives 2.50 eV
and eps 3.42 eV. Here: refit (r, E_th) at E_g = 1.11 eV on the chain's own Si DOS, then apply both calibrations to Ge, GaAs and
SrCd2Sb2 (their chain DOS, gaps and phonon energies) and compare with measured pair energies.
Output: data/benchmarks/yield_gap_convention.json
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src'))
from dmtargets.ionization import CascadeMC, fit_r_eth
W = dmt_expand('~/work/dmchain')
ref = np.loadtxt((dmt_expand(os.environ.get('P100K', os.path.join(os.environ.get('CCDARKSENS_ROOT', '~/work/ccd_build/src'), 'data', 'p100K_table.csv')))), delimiter=',')
Es = np.array([3.5, 4.5, 6.0, 8.0, 10.0, 12.0, 16.0, 20.0, 30.0, 50.0])
nref = np.array([(ref[np.argmin(abs(ref[:, 0] - E)), 1:] * np.arange(1, 21)).sum() for E in Es])
si = np.load(f'{W}/Si/darkelf_recipe/dos_target.npz')
out = {'calibrations': {}}
for Eg in (1.2, 1.11):
    mk = lambda r, eth: CascadeMC(si['Ev'], si['gv'], si['Ec'], si['gc'], Eg, 0.063, r, seed=1, Eth=eth)
    r, eth, rms = fit_r_eth(mk, Es, nref, r_grid=np.geomspace(1.0, 12, 14), eth_grid=np.arange(2.3, 3.11, 0.1), n_events=1500)
    eps, fano = mk(r, eth).mean_pair_energy(50.0, 8000)
    out['calibrations'][f'Eg{Eg}'] = dict(E_g=Eg, r=r, E_th=eth, Eth_over_Eg=eth / Eg, rms_n=rms, eps_Si=eps, fano_Si=fano)
    print(Eg, out['calibrations'][f'Eg{Eg}'], flush=True)
mats = {'Ge': ('Ge/darkelf_recipe_k8', 2.96), 'GaAs': ('GaAs/yield_check', 4.2), 'SrCd2Sb2': ('SrCd2Sb2/tb09_k664_r2z', None)}
out['materials'] = {}
for name, (ws, meas) in mats.items():
    d = np.load(f'{W}/{ws}/dos_target.npz'); ij = json.load(open(f'{W}/{ws}/ionization.json'))
    row = dict(E_g=ij['E_gap_eV'], hw_ph=ij['hw_ph_eV'], measured_eps=meas)
    for k, c in out['calibrations'].items():
        mc = CascadeMC(d['Ev'], d['gv'], d['Ec'], d['gc'], ij['E_gap_eV'], ij['hw_ph_eV'], c['r'], seed=1, Eth=c['Eth_over_Eg'] * ij['E_gap_eV'])
        row[k] = dict(zip(('eps', 'fano'), map(float, mc.mean_pair_energy(50.0, 8000))))
    out['materials'][name] = row
    print(name, row, flush=True)
json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'yield_gap_convention.json'), 'w'), indent=1, default=float)
