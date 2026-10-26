"""Run QCDark2's dielectric calculation (python -m qcdark2.dielectric_pyscf INPUT) with one workaround: an effective core potential
given as a single name (e.g. 'def2-svp') is expanded to a per-element dict, because QCDark2 0.x logs cell.ecp[el] and fails on a
string. Usage: python run_qcdark2.py INPUT.in"""
import runpy
import sys

infile = sys.argv[1]
sys.argv = ['qcdark2.dielectric_pyscf', infile]
import qcdark2.dielectric_pyscf.input_parameters as parmt  # noqa: E402  (parses sys.argv[1] at import)

if isinstance(parmt.effective_core_potential, str):
    els = sorted({a[0] for a in parmt.atom})
    parmt.effective_core_potential = {el: parmt.effective_core_potential for el in els}
runpy.run_module('qcdark2.dielectric_pyscf', run_name='__main__', alter_sys=True)
