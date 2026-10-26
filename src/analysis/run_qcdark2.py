"""Run QCDark2's dielectric calculation (python -m qcdark2.dielectric_pyscf INPUT) with one workaround: an effective core potential
given as a single name (e.g. 'def2-svp') is expanded to a per-element dict, because QCDark2 0.x logs cell.ecp[el] and fails on a
string. SCF stabilisation for near-gapless systems (QCDark2 has no smearing; occupations stay integer): level shift, longer DIIS,
more cycles, restart from an existing checkpoint (env QCDARK2_LEVEL_SHIFT [Ha, default 0.25], QCDARK2_MAX_CYCLE [200]).
Usage: python run_qcdark2.py INPUT.in"""
import runpy
import sys

infile = sys.argv[1]
sys.argv = ['qcdark2.dielectric_pyscf', infile]
import qcdark2.dielectric_pyscf.input_parameters as parmt  # noqa: E402  (parses sys.argv[1] at import)

if isinstance(parmt.effective_core_potential, str):
    els = sorted({a[0] for a in parmt.atom})
    parmt.effective_core_potential = {el: parmt.effective_core_potential for el in els}
import os  # noqa: E402
import pyscf.pbc.dft as _pbcdft  # noqa: E402
_KRKS = _pbcdft.KRKS


def _krks(*a, **k):
    mf = _KRKS(*a, **k)
    mf.level_shift = float(os.environ.get('QCDARK2_LEVEL_SHIFT', 0.25))
    mf.max_cycle = int(os.environ.get('QCDARK2_MAX_CYCLE', 200))
    mf.diis_space = 12
    root = os.path.join(parmt.DFT_resources_path, 'DFT_resources')
    old = sorted((os.path.join(dp, 'kmf.chk') for dp, _, fs in os.walk(root) if 'kmf.chk' in fs), key=os.path.getmtime)
    if old:                                           # restart from the newest earlier checkpoint (QCDark2 names a new DFT_n dir)
        kernel = mf.kernel

        def _kernel(dm0=None, **kw):
            if dm0 is None:
                dm0 = mf.from_chk(old[-1])
            return kernel(dm0, **kw)
        mf.kernel = _kernel
    return mf


_pbcdft.KRKS = _krks
runpy.run_module('qcdark2.dielectric_pyscf', run_name='__main__', alter_sys=True)
