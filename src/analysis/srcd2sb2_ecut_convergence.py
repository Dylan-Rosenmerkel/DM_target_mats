"""SrCd2Sb2 response-cutoff convergence: DM rates (elf backend, CCDarkSens halo, E > E_gap) from the ecut_resp = 100 eV package over
the 50 eV one (dmchain specs SrCd2Sb2_ecut100.yaml / SrCd2Sb2.yaml). Output: data/benchmarks/srcd2sb2_ecut_convergence.json"""
import json, os, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), os.path.join(ROOT, 'integrations', 'ccdarksens', 'python')]
from ccdarkphys.elf.entry import compute_dRdE
from dmtargets.material_response import MaterialResponse
D = os.path.join(ROOT, 'data', 'dmchain', 'SrCd2Sb2')
p50 = os.path.join(D, 'tb09_k664_r2z', 'SrCd2Sb2_tb09_k664_r2z.mrp.h5')
p100 = os.path.join(D, 'tb09_k664_r2z_ecut100', 'SrCd2Sb2_tb09_k664_r2z_ecut100.mrp.h5')
halo = dict(v0_kms=238.0, vE_kms=253.7, vesc_kms=544.0)
out = dict(q_max_invA={k: float(MaterialResponse.load(p).q_invA[-1]) for k, p in (('ecut50', p50), ('ecut100', p100))}, ratio={})
for med in ('heavy', 'light'):
    for m in (0.5, 1, 3, 10, 30, 100, 1000):
        r = [np.trapezoid(a['dRdE_kg_year_eV'], a['E_eV']) for a in
             (compute_dRdE('SrCd2Sb2', med, m * 1e6, 1.0, halo, elf_h5=p) for p in (p100, p50))]
        out['ratio'][f'{med}|{m:g}'] = float(r[0] / r[1])
json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'srcd2sb2_ecut_convergence.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
