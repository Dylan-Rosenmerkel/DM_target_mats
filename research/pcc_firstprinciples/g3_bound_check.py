"""Check (Dec 18): does the choice of pair factor below ~5e18 cm^-3 matter for the collection curve?
Production g3 = g_eh(continuum, FD) x R3(T_eff). Below ~5e18 the weakly screened e-h attraction binds the pair; the path
integral then includes the bound states and its g_eh exceeds the continuum value (coulomb_3body.json). Variant: g3 straight
from the path integral at T_eff. -> results/g3_bound_check.json"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, 'auger')); sys.path.insert(0, os.path.join(HERE, 'tail')); sys.path.insert(0, os.path.join(HERE, 'tscan'))
import sens_budget as sb
import default_profile as dp
import auger_default as ad
import ctn_fit as CF
cm = sb.cm; pc = sb.pc
z = np.linspace(0, 8, 1601); S0 = cm.s_ohmic(135.0); tab0 = dp.default_table(z_grid=z)
sb.PAR.clear(); sb.PAR.update(sb.PAR0); sb.setup(); pc.set_bgn('rpa'); pc.set_transport('fp', 'fossum')
C0 = ad.law(); C1 = CF.laws(src='3body_pimc')['abs'](135.0)
base = sb.run_tab(z, tab0, C0, S0); var = sb.run_tab(z, tab0, C1, S0)
nn = [1e18, 3e18, 1e19, 1e20]
out = dict(doc=__doc__, base=base.tolist(), pimc_g3=var.tolist(), shift=(var - base).tolist(),
           C_base={f'{n:.0e}': float(C0(np.array([n]))[0]) for n in nn}, C_pimc={f'{n:.0e}': float(C1(np.array([n]))[0]) for n in nn})
json.dump(out, open(os.path.join(HERE, 'results', 'g3_bound_check.json'), 'w'), indent=1)
print(json.dumps({k: out[k] for k in ('base', 'pimc_g3', 'shift', 'C_base', 'C_pimc')}, indent=0))
