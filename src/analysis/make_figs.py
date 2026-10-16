import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); OUT = os.environ.get('DMT_OUT', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'calculations'))
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from dmtargets import constants as C
PAL=['#2a78d6','#eb6834','#1baf7a','#eda100','#e87ba4','#008300','#6250d6','#e34948']
LS=['-','--','-.',':','-','--','-.',':']
plt.rcParams.update({'font.size':10,'axes.edgecolor':'#52514e','axes.labelcolor':'#0b0b0b','xtick.color':'#52514e','ytick.color':'#52514e',
  'axes.grid':True,'grid.color':'#e4e3df','grid.linewidth':0.6,'axes.spines.top':False,'axes.spines.right':False,'lines.linewidth':2,
  'figure.facecolor':'#fcfcfb','axes.facecolor':'#fcfcfb','legend.frameon':False,'savefig.dpi':160})
# F1 thermal
d=np.loadtxt(OUT + '/thermal_Tmax.csv',delimiter=',')
fig,ax=plt.subplots(figsize=(5.6,3.8))
Eg=np.geomspace(0.003,1.2,200); 
from dmtargets import thermal as T
t=[T.T_max(e,1/3.156e7,1000/6.0,1e-3,me_star=0.05,mh_star=0.05) for e in Eg]
ax.loglog(Eg*1e3,t,color=PAL[0],label='< 1 thermal carrier / kg-yr (SRH, τ = 1 ms)')
for name,e in [('Si',1.12),('Ge',0.67),('PbS',0.41),('SrSn$_2$As$_2$ (HSE)',0.07),('ZrTe$_5$',0.0235),('Ge:Sb donor',0.010)]:
    tt=T.T_max(e,1/3.156e7,1000/6.0,1e-3,me_star=0.05,mh_star=0.05); ax.plot(e*1e3,tt,'o',color=PAL[1],ms=6,zorder=3)
    ax.annotate(name,(e*1e3,tt),xytext=(6,-10),textcoords='offset points',fontsize=8,color='#52514e')
ax.set_xlabel('Threshold / gap $E_g$ [meV]'); ax.set_ylabel('Max operating temperature [K]')
ax.set_title('Thermal floor: $E_g/k_BT_{max}\\approx 120$–$135$',fontsize=10,loc='left')
ax.legend(loc='upper left',fontsize=8); fig.tight_layout(); fig.savefig(os.environ.get('DMT_FIGS', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'docs', 'theory', 'figures')) + '/thermal_Tmax.png')
# F2 vF scan
s=json.load(open(OUT + '/dirac_scan.json')); vF=np.array(s['vF'])
fig,axs=plt.subplots(1,2,figsize=(9,3.8),sharey=False)
for ax,m in zip(axs,[1e5,1e6]):
    for i,k in enumerate([3,10,30,100,300]):
        y=np.array(s['res'][f'light|0.02|{m}|{k}']); ax.loglog(vF,np.where(np.isfinite(y),y,np.nan),color=PAL[i],ls=LS[i],label=f'κ = {k}')
    ax.axvline(C.vE+C.vesc,color='#52514e',lw=1,ls=':'); ax.text(C.vE+C.vesc,ax.get_ylim()[1] if False else 1e-37,' $v_{DM}^{max}$',fontsize=8,color='#52514e',va='top')
    ax.set_xlabel('Dirac velocity $v_F$ [c]'); ax.set_title(f'$2\\Delta$ = 20 meV, $m_\\chi$ = {m/1e3:.0f} keV, light mediator',fontsize=9,loc='left')
axs[0].set_ylabel('$\\bar\\sigma_e$ reach [cm$^2$] (1 kg-yr, 3 ev)'); axs[0].legend(fontsize=8,loc='upper left',ncol=2)
fig.tight_layout(); fig.savefig(os.environ.get('DMT_FIGS', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'docs', 'theory', 'figures')) + '/dirac_vF_kappa_scan.png')
# F3 candidates reach
c1=json.load(open(OUT + '/candidates.json')); c2=json.load(open(OUT + '/layered.json'))
m=np.array(c1['masses'])/1e3
sel=[(c1,'ideal Dirac (Hochberg)','ideal Dirac (2Δ=5 meV, v=4e-4, κ=40)'),
     (c1,'BNQ-TTF (strained)','BNQ-TTF (2Δ=10 meV, assumed)'),
     (c2,'SrSn2As2 r2SCAN gap (25 meV), k=25, g=2','SrSn$_2$As$_2$ layered, 25 meV, κ=25*'),
     (c2,'SrSn2As2 HSE06 gap (70 meV), k=25, g=2','SrSn$_2$As$_2$ layered, 70 meV, κ=25*'),
     (c1,'Na3Bi-like (gapped 20meV)','Na$_3$Bi-like, 20 meV gap*'),
     (c1,'ZrTe5 (exp vF, gap)','ZrTe$_5$ (exp. v$_F$, gap)'),
     (c1,'Yb3PbO','Yb$_3$PbO'),
     (c1,'Pb(1-x)Sn(x)Te x~0.3 (Eg 30meV)','Pb$_{1-x}$Sn$_x$Te, 30 meV*')]
for med,fn in [('light','reach_light'),('heavy','reach_heavy')]:
    fig,ax=plt.subplots(figsize=(6.4,4.2))
    for i,(src,key,lab) in enumerate(sel):
        y=np.array(src['res'][key][med],float); y[~np.isfinite(y)]=np.nan
        ax.loglog(m,y,color=PAL[i],ls=LS[i],marker='o',ms=3,label=lab)
    ax.set_xlabel('$m_\\chi$ [keV]'); ax.set_ylabel('$\\bar\\sigma_e$ reach [cm$^2$] (1 kg-yr, 3 events)')
    ax.set_ylim(1e-44 if med=='light' else 1e-38,1e-34 if med=='light' else 1e-28); ax.set_title(f'DM–electron scattering, {med} dark-photon mediator (model ELFs)',fontsize=9,loc='left')
    ax.legend(fontsize=7,loc='upper right' if med=='light' else 'upper right'); fig.text(0.01,0.01,'* κ, Λ or gap assumed — see 03_calculations.md',fontsize=7,color='#52514e')
    fig.tight_layout(); fig.savefig(os.environ.get('DMT_FIGS', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'docs', 'theory', 'figures')) + f'/{fn}.png')
# F4 absorption
fig,ax=plt.subplots(figsize=(8.6,4.0))
for i,(src,key,lab) in enumerate(sel):
    x=np.array(src['absm'])*1e3; y=np.array(src['res'][key]['kappa'],float); y[~np.isfinite(y)]=np.nan
    ax.loglog(x,y,color=PAL[i],ls=LS[i],label=lab)
ax.set_xlabel("$m_{A'}$ [meV]"); ax.set_ylabel('kinetic mixing κ reach (1 kg-yr, 3 events)')
ax.set_title('Dark-photon DM absorption (model ELFs, electronic channel only)',fontsize=9,loc='left'); ax.legend(fontsize=7,loc='center left',bbox_to_anchor=(1.01,0.5))
fig.tight_layout(); fig.savefig(os.environ.get('DMT_FIGS', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'docs', 'theory', 'figures')) + '/reach_absorption.png')
print('ok')
