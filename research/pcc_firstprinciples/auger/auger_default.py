"""The default Auger law at 135 K, C(n) in cm^6/s, used by every collection script.

AUGER_LAW (env) selects it:
  'calc_3body' (default since 2026-12-17 pm, user's choice): fully calculated, our C(T, n) map times the full three-body Coulomb
      factor g3 (one hole + two electrons, path-integral Monte Carlo, auger/coulomb_3body.py). C(135 K, 1e19) = 2.8e-31,
      C(300 K, 1e19) = 3.3e-31 (measured 2.8e-31).
  'calc_lind' (default 2026-12-17 am): fully calculated, no measured input. Our direct + phonon-assisted
      C(T, n) map (tscan/ctn_fit.py) times the electron-hole Coulomb enhancement g_eh with Lindhard (q-dependent RPA) screening
      (auger/coulomb_lindhard.py). C(135 K, 1e19) = 2.1e-31.
  'measured300' (default 2026-12-15 .. 12-16): measured 2.8e-31 at 300 K times our calculated 135/300 K ratio.
  any other key of ctn_fit.laws (e.g. 'abs', 'abs_ee', 'anch') with AUGER_SRC = 'lindhard' | 'tf'.
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
T_DEFAULT = 135.0


def measured300():
    sys.path.insert(0, TOP)
    import compare_paula_recomputed as r
    return r.auger_C_measured300()


def law(name=None, T=T_DEFAULT):
    name = name or os.environ.get('AUGER_LAW', 'calc_3body')
    if name == 'measured300':
        return measured300()
    sys.path.insert(0, os.path.join(TOP, 'tscan'))
    import ctn_fit as CF
    if name == 'calc_3body':
        return CF.laws(src='3body')['abs'](T)
    if name == 'calc_lind':
        return CF.laws(src='lindhard')['abs'](T)
    return CF.laws(src=os.environ.get('AUGER_SRC', 'lindhard'))[name](T)
