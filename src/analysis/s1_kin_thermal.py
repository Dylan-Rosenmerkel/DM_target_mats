import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); OUT = os.environ.get('DMT_OUT', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'calculations'))
import numpy as np
from dmtargets import constants as C, kinematics as K, thermal as T, hydrogenic as H
print("== S1 kinematics ==")
vmax=C.vE+C.vesc
print("vmax = %.3e c (%.0f km/s)"%(vmax, vmax*C.c_kms))
for Eth in [3.6,1.12,0.67,0.41,0.2,0.1,0.05,0.02,0.01,0.001]:
    m=K.mchi_min_scatter(Eth)
    print(f"E_th={Eth:7.3f} eV  m_min(scatter)={m/1e3:9.2f} keV   absorption m_min={Eth:.3f} eV")
print("typical q for m=1 MeV: m v0 = %.2f keV ; for 10 keV: %.3f keV ; 1/a0 = %.2f keV"%(1e6*C.v0/1e3,1e4*C.v0/1e3,C.q0_ref/1e3))
print("\n== S2 thermal ==")
# calibrate to Si skipper CCD at 130 K: pixel 15x15x670um
Vpix=15e-4*15e-4*670e-4
for tau in [1e-3,1e-2]:
    r=T.srh_dark_rate(1.12,130,Vpix,tau,me_star=1.09,mh_star=1.15)
    print(f"Si 130K tau={tau}s: {r*86400:.2e} e/pix/day (DAMIC-M/SENSEI measure ~1e-4..1e-3)")
# Tmax for 1 kg (rho~6 g/cc) target, < 1 thermal carrier per day and per year
V=1000/6.0
rows=[]
for Eg in [0.005,0.01,0.02,0.05,0.1,0.2,0.4,0.67,1.12]:
    t_day=T.T_max(Eg,1/86400,V,1e-3,me_star=0.05,mh_star=0.05)
    t_yr=T.T_max(Eg,1/3.156e7,V,1e-3,me_star=0.05,mh_star=0.05)
    t_hv=T.T_max(Eg,1/3.156e7,V,1e-3,me_star=0.5,mh_star=0.5)
    rows.append((Eg,t_day,t_yr,t_hv))
    print(f"Eg={Eg*1e3:6.0f} meV  Tmax(<1/day,m*=.05)={t_day:7.3f} K  Tmax(<1/yr)={t_yr:7.3f} K  (m*=0.5: {t_hv:7.3f} K)  Eg/kT={Eg/(C.k_B*t_yr):.0f}")
np.savetxt(OUT + '/thermal_Tmax.csv',np.array(rows),delimiter=',',header='Eg_eV,Tmax_1perday_K,Tmax_1peryr_K,Tmax_1peryr_heavy_K')
print("\n== S5 hydrogenic dopants ==")
hosts={ # m*_e (donor, cond. mass), eps_s, notes
 'Si':(0.26,11.7),'Ge':(0.12,16.0),'GaAs':(0.067,12.9),'InP':(0.08,12.5),'CdTe':(0.09,10.4),
 'ZnSe':(0.16,9.1),'GaN':(0.20,9.5),'ZnO':(0.24,8.5),'4H-SiC':(0.39,9.7),'diamond(B,acc)':(0.74,5.7),
 'InAs':(0.023,15.1),'InSb':(0.014,16.8),'PbTe':(0.08,400.),'HgCdTe(x=.22)':(0.008,17.),'SrTiO3(low T)':(1.0,2e4),'PbS':(0.08,175.),'Bi2Se3':(0.15,113.)}
print(f"{'host':16s} {'E_I [meV]':>10s} {'a* [A]':>9s} {'n_Mott [cm^-3]':>14s}")
for h,(m,e) in hosts.items():
    print(f"{h:16s} {H.ionization_energy(m,e)*1e3:10.2f} {H.bohr_radius_A(m,e):9.1f} {H.mott_density_cm3(m,e):14.2e}")
