import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); OUT = os.environ.get('DMT_OUT', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'calculations'))
import numpy as np, json, time
from dmtargets import constants as C, rates as R, dielectric as D
D._xg, D._wg = np.polynomial.legendre.leggauss(64); D._xg=0.5*(D._xg+1); D._wg=0.5*D._wg
A=1973.27  # 1/Angstrom in eV
# name: (vF3 [c], 2Delta [eV], kappa3, g, Lambda [eV], rho [g/cc], note)
cands={
 'ZrTe5 (exp vF, gap)':      ([1.3e-3,6.5e-4,1.6e-3], 0.0235, [187.5,9.8,90.9], 4, 0.14e3, 6.1, 'Hochberg18 Tab I'),
 'ZrTe5 (SCAN, Geilhufe)':   ([1.1e-3,4.5e-4,1.0e-3], 0.0236, [308.4,20.75,126.1], 4, 0.07*A, 6.1, 'Geilhufe20'),
 'Yb3PbO':                   ([8.8e-4,8.8e-4,8.8e-4], 0.0344, [42.8,42.8,42.8], 12, 0.45*A, 10.0, 'Geilhufe20; rho approx'),
 'BNQ-TTF (strained)':       ([2.0e-4,2.0e-4,1.0e-4], 0.010, [18.7,5.6,10.3], 8, 0.1*A, 1.6, 'Geilhufe20; gap assumed'),
 'SrSn2As2 (HSE06, kappa~25)':([3.1e-4,3.1e-4,2.0e-6], 0.070, [25,25,25], 2, 0.1*A, 6.0, 'Inzani21; kappa,Lam,rho guessed'),
 'SrSn2As2 (r2SCAN gap, kappa~25)':([3.1e-4,3.1e-4,2.0e-6], 0.025, [25,25,25], 2, 0.1*A, 6.0, 'gap from JHU r2SCAN'),
 'SrSn2As2-like, vz=1e-4':   ([3.1e-4,3.1e-4,1.0e-4], 0.025, [25,25,25], 2, 0.1*A, 6.0, 'what-if: less flat z'),
 'Na3Bi-like (gapped 20meV)':([1.4e-3,1.4e-3,3.3e-4], 0.020, [15,15,15], 4, 0.1*A, 3.7, 'kappa guessed'),
 'Pb(1-x)Sn(x)Te x~0.3 (Eg 30meV)':([1.5e-3,1.5e-3,1.5e-3], 0.030, [33,33,33], 8, 0.1*A, 8.2, 'eps_inf PbTe; 4 L valleys'),
 'Hg(1-x)Cd(x)Te x~0.2 (Eg 100meV)':([4.0e-3,4.0e-3,4.0e-3], 0.100, [12,12,12], 2, 0.1*A, 7.6, 'Kane P~8 eV A'),
 'InSb (Eg 235meV)':         ([4.8e-3,4.8e-3,4.8e-3], 0.235, [15.7,15.7,15.7], 2, 0.1*A, 5.78, 'Kane'),
 'ideal Dirac (Hochberg)':   ([4e-4,4e-4,4e-4], 0.005, [40,40,40], 2, 200., 3.33, 'benchmark'),
}
masses=np.array([3e3,1e4,3e4,1e5,3e5,1e6,3e6])
absm=np.geomspace(3e-3,1.0,40)
out={}
vmax=C.vE+C.vesc
t0=time.time()
for name,(v3,gap,k3,g,Lam,rho,note) in cands.items():
    elf=lambda Q,W: D.dirac_elf_angle_avg(Q,W,v3,gap/2,k3,g,Lam,ndir=26)
    rs={}
    for med in ['light','heavy']:
        r=[]
        for m in masses:
            wmax=0.5*m*vmax**2
            if wmax<=gap: r.append(np.inf); continue
            wg=np.geomspace(gap*1.0001,min(wmax,2*Lam*min(v3)*1.2),120)
            qg=np.geomspace(gap/vmax*0.5,2*m*vmax,160)
            r.append(float(R.reach_sigma(R.scatter_rate_per_sigma(elf,m,rho,med,E_th=gap,q_grid=qg,w_grid=wg))))
        rs[med]=r
    Wabs=D.dirac_absorption_elf(absm,v3,gap/2,k3,g,Lam)
    kap=R.reach_kappa(R.absorption_rate_per_kappa2(Wabs,rho))
    out[name]={'light':rs['light'],'heavy':rs['heavy'],'kappa':[float(x) for x in kap],'note':note,'gap':gap}
    print(f"{name:34s} light:", ' '.join('%.1e'%x for x in rs['light']), '| kappa@2gap %.1e'%np.interp(2*gap,absm,kap), f'({time.time()-t0:.0f}s)', flush=True)
json.dump({'masses':masses.tolist(),'absm':absm.tolist(),'res':out},open(OUT + '/candidates.json','w'))
