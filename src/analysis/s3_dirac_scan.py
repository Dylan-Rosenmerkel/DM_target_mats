import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); OUT = os.environ.get('DMT_OUT', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'calculations'))
import numpy as np, time, itertools, json
from dmtargets import constants as C, rates as R, dielectric as D
D._xg, D._wg = np.polynomial.legendre.leggauss(64); D._xg=0.5*(D._xg+1); D._wg=0.5*D._wg
rhoT=6.0; g=2; Lam=200.
def reach(vF,kap,gap,m,med):
    elf=lambda Q,W: D.elf(D.dirac_eps(Q,W,vF,gap/2,kap,g,Lam))
    vmax=C.vE+C.vesc; wmax=0.5*m*vmax**2
    if wmax<=gap: return np.inf
    wg=np.geomspace(gap*1.0001,wmax,160); qg=np.geomspace(gap/vmax*0.5,2*m*vmax,220)
    return float(R.reach_sigma(R.scatter_rate_per_sigma(elf,m,rhoT,med,E_th=gap,q_grid=qg,w_grid=wg)))
t=time.time(); print(reach(4e-4,40,0.005,1e5,'light'), time.time()-t)
vFs=np.geomspace(3e-5,1e-2,15); kaps=[3,10,30,100,300]; gaps=[0.005,0.02,0.07,0.2]; ms=[1e4,1e5,1e6]
res={}
for med in ['light','heavy']:
  for gap,m,kap in itertools.product(gaps,ms,kaps):
    res[f'{med}|{gap}|{m}|{kap}']=[reach(v,kap,gap,m,med) for v in vFs]
json.dump({'vF':vFs.tolist(),'res':res},open(OUT + '/dirac_scan.json','w'))
print('done',time.time()-t)
