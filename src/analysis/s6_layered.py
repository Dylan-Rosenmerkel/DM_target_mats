import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); OUT = os.environ.get('DMT_OUT', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'calculations'))
import numpy as np, json, time
from dmtargets import constants as C, rates as R, dielectric as D
A=C.Angstrom
masses=np.array([3e3,1e4,3e4,1e5,3e5,1e6,3e6]); absm=np.geomspace(3e-3,1.0,40)
vmax=C.vE+C.vesc
# name: v_par, 2Delta, kappa3, d, g, Ec, rho
cands={
 'SrSn2As2 HSE06 gap (70 meV), k=25, g=2': (3.1e-4,0.070,[25,25,25],9.0*A,2,0.3,5.8),
 'SrSn2As2 r2SCAN gap (25 meV), k=25, g=2':(3.1e-4,0.025,[25,25,25],9.0*A,2,0.3,5.8),
 'SrSn2As2 25 meV, k=10':                  (3.1e-4,0.025,[10,10,10],9.0*A,2,0.3,5.8),
 'SrSn2As2 25 meV, k=25, g=6 (3 valleys)': (3.1e-4,0.025,[25,25,25],9.0*A,6,0.3,5.8),
 'BaSn2As2 HSE06 (112 meV), k=25':         (3.0e-4,0.112,[25,25,25],9.3*A,2,0.3,6.0),
 'SrSn2P2 HSE06 (198 meV), k=20':          (3.5e-4,0.198,[20,20,20],8.8*A,2,0.4,4.9),
 'bilayer-graphene-like stack (Eg 50meV)': (3.3e-3,0.050,[4,4,4],3.35*A,4,0.3,2.2),
}
out={}
t0=time.time()
for name,(v,gap,k3,d,g,Ec,rho) in cands.items():
    elf=lambda Q,W: D.layered_elf_angle_avg(Q,W,v,gap/2,k3,d,g,Ec,ndir=26)
    rs={}
    for med in ['light','heavy']:
        r=[]
        for m in masses:
            wmax=0.5*m*vmax**2
            if wmax<=gap: r.append(np.inf); continue
            wg=np.geomspace(gap*1.0001,min(wmax,Ec),140); qg=np.geomspace(gap/vmax*0.5,2*m*vmax,160)
            r.append(float(R.reach_sigma(R.scatter_rate_per_sigma(elf,m,rho,med,E_th=gap,q_grid=qg,w_grid=wg))))
        rs[med]=r
    kap=R.reach_kappa(R.absorption_rate_per_kappa2(D.layered_absorption_elf(absm,v,gap/2,k3,d,g,Ec),rho))
    out[name]={'light':rs['light'],'heavy':rs['heavy'],'kappa':[float(x) for x in kap],'gap':gap}
    print(f"{name:42s} light:",' '.join('%.1e'%x for x in rs['light']),'| heavy@1MeV %.1e'%rs['heavy'][5],'| kappa@1.5gap %.1e'%np.interp(1.5*gap,absm,kap),f'({time.time()-t0:.0f}s)',flush=True)
json.dump({'masses':masses.tolist(),'absm':absm.tolist(),'res':out},open(OUT + '/layered.json','w'))
