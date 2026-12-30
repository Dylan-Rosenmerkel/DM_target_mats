"""Device free-carrier tables from the SHARED ab initio doping physics (dmtargets.doping.FreeCarrierTables), so the Lewis device
model (case A) uses the same material physics as the bulk doped cases (B, C): finite-T Lindhard in the ab initio background,
plasmon pole, transfers <= wcap as heat, RPA band-gap narrowing. Replaces the T=0, eps_inf=11.7, m_h=0.55 FreeCarrierLoss
(~/work/device/fcl.pkl; kept for comparison). Usage: DMT_ABINITIO=1 python build_fcl_abinitio.py [dop=p T=163 wcap=1.0]
Output: ~/work/device/fcl_abinitio_{dop}_{T}K_w{wcap}{tag}.pkl (tag='' default)"""
import os, pickle, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

if __name__ == '__main__':
    Dd = dict(dop='p', T=163.0, wcap=1.0, tag='')   # tag: opt-in output suffix (e.g. _bse_qp) so a chain's table never overwrites another's
    for tok in sys.argv[1:]:
        k, v = tok.split('=', 1); Dd[k] = type(Dd[k])(v)
    t0 = time.time()
    import doping_yield as DY
    from dmtargets.doping import FreeCarrierTables
    from si_cascade_setup import Setup
    DY.T = Dd['T']
    I = DY.inputs(); I['Eg'] = __import__('abinitio_switch').eg(Dd['T'])
    mc = Setup(first='optical').build(Dd['T'], variant='all_XW', first='optical', seed=5)
    E = np.linspace(0.1, 10.0, 100)
    mass = {k: np.interp(E, mc._grid, mc.mass[k]) for k in (0, 1)}
    t = FreeCarrierTables(E, mass, Dd['dop'], I, Dd['T'], wcap_eV=Dd['wcap'])
    out = dmt_expand(f"~/work/device/fcl_abinitio_{Dd['dop']}_{int(Dd['T'])}K_w{Dd['wcap']:g}{Dd['tag']}.pkl")
    pickle.dump(t, open(out, 'wb'))
    for m in t.meta:
        print({k: (f'{v:.3g}' if isinstance(v, float) else v) for k, v in m.items()},
              'rate e/h at 3 eV:', [f'{np.interp(3.0, t.E, t.rate[k][t.meta.index(m)]):.2e}' for k in (0, 1)], flush=True)
    print('wrote', out, f'({time.time() - t0:.0f} s)')
