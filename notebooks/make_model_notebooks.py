"""Generate the model-calculation notebooks (01-05). Run: python notebooks/make_model_notebooks.py"""
import nbformat as nbf, os
HERE = os.path.dirname(os.path.abspath(__file__))
SETUP = """import os, sys, json
import numpy as np, matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.getcwd(), '..')) if os.path.basename(os.getcwd()) == 'notebooks' else os.getcwd()
sys.path.insert(0, os.path.join(ROOT, 'src'))
from dmtargets import constants as C, halo, kinematics as K, dielectric as D, rates as R, thermal as T, hydrogenic as H
from dmtargets.radioactivity import specific_activity
DATA = os.path.join(ROOT, 'data', 'calculations')
plt.rcParams.update({'figure.dpi': 110, 'axes.grid': True, 'grid.color': '#e4e3df'})"""

def nb(cells):
    n = nbf.v4.new_notebook()
    n.cells = [nbf.v4.new_markdown_cell(c[1]) if c[0] == 'md' else nbf.v4.new_code_cell(c[1]) for c in cells]
    n.metadata['kernelspec'] = {'name': 'python3', 'display_name': 'Python 3', 'language': 'python'}
    return n

books = {}
books['01_kinematics_and_thermal_floor'] = [
('md', """# 01 — Kinematics and the thermal floor

**Basic idea.** A dark-matter (DM) particle of mass $m_\\chi$ moving at $v\\sim10^{-3}c$ carries kinetic energy $\\tfrac12 m_\\chi v^2$. To see it, our detector's threshold $E_{\\rm th}$ (for a semiconductor: the band gap) must be below that. But a small gap also lets *heat* create electron–hole pairs. This notebook quantifies both sides:

1. lightest detectable DM mass vs threshold, $m_{\\min}=2E_{\\rm th}/v_{\\max}^2$;
2. the maximum operating temperature for fewer than 1 thermal carrier per kg-year.

**Advanced.** Thermal generation is modelled as Shockley–Read–Hall generation in a depleted volume, $G=n_iV/2\\tau$, with $n_i=\\sqrt{N_cN_v}e^{-E_g/2k_BT}$. We calibrate it against a DAMIC-M Skipper-CCD pixel."""),
('code', SETUP),
('code', """vmax = C.vE + C.vesc
print(f'v_max = {vmax:.3e} c = {vmax*C.c_kms:.0f} km/s')
for Eth in [1.12, 0.41, 0.1, 0.07, 0.025, 0.01]:
    print(f'E_th = {Eth*1e3:7.1f} meV  ->  m_min(scattering) = {K.mchi_min_scatter(Eth)/1e3:8.2f} keV')"""),
('md', """### Calibration: a DAMIC-M pixel (15×15×670 µm³) at 130 K
Measured dark rates are ~$10^{-4}$–$10^{-3}$ e⁻/pix/day. Our simple SRH model should land within about an order of magnitude."""),
('code', """Vpix = 15e-4*15e-4*670e-4
for tau in [1e-3, 1e-2]:
    print(f'tau={tau:g} s: {T.srh_dark_rate(1.12,130,Vpix,tau,me_star=1.09,mh_star=1.15)*86400:.1e} e/pix/day')"""),
('code', """Eg = np.geomspace(3e-3, 1.2, 80)
Tm = np.array([T.T_max(e, 1/3.156e7, 1000/6.0, 1e-3, me_star=0.05, mh_star=0.05) for e in Eg])
plt.loglog(Eg*1e3, Tm); plt.xlabel('$E_g$ [meV]'); plt.ylabel('$T_{max}$ [K]'); plt.title('<1 thermal carrier per kg-yr')
for e in [0.02, 0.07, 0.41, 1.12]:
    t = np.interp(e, Eg, Tm); print(f'E_g={e*1e3:6.0f} meV: T_max={t:6.2f} K, E_g/kT={e/(C.k_B*t):.0f}')"""),
('md', """**Result.** $E_g/k_BT_{\\max}\\approx120$–$135$ over the whole range. A 20 meV material is a sub-2 K detector; the HSE06 gap of SrSn₂As₂ (70 meV) allows about 6 K."""),
]
books['02_dielectric_models_and_validation'] = [
('md', """# 02 — Dielectric models, the loss function, and validation of the rate engine

**Basic idea.** Everything a material contributes to the DM–electron rate is contained in its energy-loss function $\\mathcal W(q,\\omega)=\\mathrm{Im}[-1/\\epsilon(q,\\omega)]$. Here we (i) look at a few model $\\epsilon$'s, and (ii) prove the numerical rate code is right by feeding it free electrons at rest, for which the answer is known analytically ($R=n_\\chi n_e\\bar\\sigma_e\\langle v\\rangle/\\rho_T$).

**Advanced.**
$$R/M_T=\\frac{\\rho_\\chi\\bar\\sigma_e}{8\\pi^2\\alpha m_\\chi\\mu^2\\rho_T}\\int dq\\,q^3|F_{DM}|^2\\int d\\omega\\,\\mathcal W(q,\\omega)\\,\\eta(\\omega/q+q/2m_\\chi).$$
Free electrons at rest: $\\mathcal W=(4\\pi^2\\alpha n/q^2)\\,\\delta(\\omega-q^2/2m_e)$."""),
('code', SETUP),
('code', """n = 1e23/C.cm**3; rhoT = 2.0
def elf_free(Q, W):
    w0 = Q**2/(2*C.m_e); s = 0.02*w0
    return 4*np.pi**2*C.alpha*n/Q**2*np.exp(-(W-w0)**2/(2*s**2))/np.sqrt(2*np.pi)/s
v = np.linspace(0, C.vE+C.vesc, 20000); vavg = np.trapezoid(v**2*(-np.gradient(halo.eta(v), v[1]-v[0])), v)
for m in [1e6, 1e7, 1e8]:
    mu = m*C.m_e/(m+C.m_e); vmax = C.vE+C.vesc
    r = R.scatter_rate_per_sigma(elf_free, m, rhoT, 'heavy', q_grid=np.geomspace(1, 2*mu*vmax*1.05, 3000), w_grid=np.geomspace(1e-4, 2*mu**2*vmax**2/C.m_e*1.05, 6000))
    an = C.rho_chi/m*n*C.cm**2*vavg/(rhoT*C.gram/C.cm**3)*C.kg*C.year
    print(f'm={m:.0e} eV: numeric/analytic = {r/an:.4f}')"""),
('md', """### Three model ELFs at fixed $q$
* Mermin electron gas (a metal): a plasmon peak, tiny response at low $\\omega$ (screening).
* Gapped 3D Dirac: response turns on at $2\\Delta$.
* Layered (2D-sheet) Dirac: the same onset, with the in-plane/out-of-plane anisotropy."""),
('code', """w = np.geomspace(1e-3, 0.5, 400); q = 30.0  # eV
n_al = 1.8e23/C.cm**3
plt.loglog(w, D.elf(D.mermin(q, w, n_al, 0.5)), label='Mermin (Al-like metal)')
plt.loglog(w, D.elf(D.dirac_eps(q, w, 4e-4, 0.01, 25, 2, 400.)), label='3D Dirac, 2Δ=20 meV, κ=25')
qv = np.array([q, 0, 0]); plt.loglog(w, D.elf(D.layered_dirac_eps(qv, w, 3.1e-4, 0.0125, [25,25,25], 9*C.Angstrom, 2, 0.3)), label='layered Dirac, in-plane q')
plt.xlabel('ω [eV]'); plt.ylabel('Im[-1/ε]'); plt.legend(fontsize=8); plt.ylim(1e-8, 1)"""),
('md', """### Layered-Dirac optical sum rule
Each sheet must have conductivity $\\sigma=(g e^2/16)(1+4\\Delta^2/\\omega^2)$ above the gap."""),
('code', """Delta, d, g = 0.01, 9*C.Angstrom, 2; ww = np.array([0.025, 0.05, 0.2])
G = D._layered_G(ww**2, 2*Delta, 0.5); sig = d*ww*(4*np.pi*C.alpha/d*g/(16*np.pi)*G.imag)
print(sig/(g*4*np.pi*C.alpha/16*(1+4*Delta**2/ww**2)))"""),
]
books['03_dirac_parameter_scan'] = [
('md', """# 03 — Which Dirac parameters matter? ($v_F$, κ, gap)

**Basic idea.** Use the 3D gapped-Dirac model to ask: if we could design a material, which $v_F$ and background dielectric constant κ would maximize the sensitivity to light DM?

**Advanced.** One-loop Dirac $\\epsilon(q,\\omega)$ with $g=2$, $\\Lambda=200$ eV, $\\rho_T=6$ g/cc. Light mediator. The 3-event reach for 1 kg-yr. The full scan takes about 2 min on 4 cores. Set `RECOMPUTE=True` to redo it; otherwise we load `data/calculations/dirac_scan.json`."""),
('code', SETUP),
('code', """RECOMPUTE = False
if RECOMPUTE:
    import subprocess; subprocess.run([sys.executable, os.path.join(ROOT, 'src/analysis/s3_dirac_scan.py')], check=True)
s = json.load(open(os.path.join(DATA, 'dirac_scan.json'))); vF = np.array(s['vF'])
fig, axs = plt.subplots(1, 2, figsize=(10, 3.8))
for ax, m in zip(axs, [1e5, 1e6]):
    for k in [3, 10, 30, 100, 300]:
        y = np.array(s['res'][f'light|0.02|{m}|{k}']); ax.loglog(vF, np.where(np.isfinite(y), y, np.nan), label=f'κ={k}')
    ax.axvline(C.vE+C.vesc, ls=':', c='k'); ax.set_xlabel('$v_F$ [c]'); ax.set_title(f'2Δ=20 meV, m={m/1e3:.0f} keV')
axs[0].set_ylabel('σ̄_e reach [cm²]'); axs[0].legend(fontsize=8)"""),
('code', """for k in [3, 10, 30, 100, 300]:
    y = np.array(s['res'][f'light|0.02|100000.0|{k}']); i = np.nanargmin(y)
    print(f'kappa={k:3d}: best vF={vF[i]:.1e} c, reach={y[i]:.2e} cm^2')"""),
('md', """**Result.** There is a broad optimum at $v_F\\approx(1$–$5)\\times10^{-4}c$. Scattering is forbidden for $v_F>v_{\\max}$. The reach scales roughly as κ^1.7. **κ is the parameter most worth computing with DFT.**"""),
]
books['04_candidate_reach'] = [
('md', """# 04 — Reach of candidate materials from model ELFs

**Basic idea.** Plug literature (or assumed) parameters for real materials into the models and compare their DM sensitivity.

**Advanced.** Anisotropic 3D Dirac ELF, direction-averaged over 26 $\\hat q$ points (exact for the time-averaged isotropic halo). Layered model for the Sn pnictides. Starred parameters in the table are assumptions; `09_SrSn2As2_DM_reach_from_DFT` replaces them with DFT values."""),
('code', SETUP),
('code', """c1 = json.load(open(os.path.join(DATA, 'candidates.json'))); c2 = json.load(open(os.path.join(DATA, 'layered.json')))
m = np.array(c1['masses'])/1e3
print('mass grid [keV]:', m)
for src in (c1, c2):
    for name, r in src['res'].items():
        print(f"{name:42s}", ' '.join('%8.1e' % x for x in r['light']))"""),
('code', """plt.figure(figsize=(7, 4.5))
for src in (c1, c2):
    for name, r in src['res'].items():
        y = np.array(r['light'], float); y[~np.isfinite(y)] = np.nan; plt.loglog(m, y, marker='o', ms=3, label=name)
plt.ylim(1e-44, 1e-34); plt.xlabel('$m_\\\\chi$ [keV]'); plt.ylabel('σ̄_e reach (light) [cm²]'); plt.legend(fontsize=6, ncol=2)"""),
('md', """### A quick single-material recomputation (the layered SrSn₂As₂ model, κ=25, 2Δ=25 meV)"""),
('code', """v, gap, k3, d, g, Ec, rho = 3.1e-4, 0.025, [25,25,25], 9.0*C.Angstrom, 2, 0.3, 5.8
elf = lambda Q, W: D.layered_elf_angle_avg(Q, W, v, gap/2, k3, d, g, Ec, ndir=26)
vmax = C.vE + C.vesc
for mm in [3e4, 1e5, 1e6]:
    wg = np.geomspace(gap*1.0001, min(0.5*mm*vmax**2, Ec), 140); qg = np.geomspace(gap/vmax*0.5, 2*mm*vmax, 160)
    print(f'm={mm/1e3:6.0f} keV: reach = {R.reach_sigma(R.scatter_rate_per_sigma(elf, mm, rho, "light", E_th=gap, q_grid=qg, w_grid=wg)):.2e} cm^2')"""),
]
books['05_dopants_and_radioactivity'] = [
('md', """# 05 — Shallow dopants and intrinsic radioactivity

**Basic idea.** Two simple "gates":
(1) hydrogenic donors set the lowest charge threshold in a doped semiconductor, and tell us whether residual carriers freeze out;
(2) some elements are naturally radioactive (¹¹³Cd, ¹¹⁵In, ⁴⁰K, ¹⁴⁷Sm, ...), which can disqualify a target before any band structure is computed.

**Advanced.** $E_I=\\mathrm{Ry}\\,(m^*/m_e)/\\epsilon^2$; Bohr radius $a^*=a_0\\epsilon m_e/m^*$; Mott density $n_c=(0.26/a^*)^3$. Activity per kg $=\\sum (N_A\\,x_i\\,\\theta_i/M)\\ln2/t_{1/2}$."""),
('code', SETUP),
('code', """hosts = {'Si': (0.26, 11.7), 'Ge': (0.12, 16.0), 'GaAs': (0.067, 12.9), 'CdTe': (0.09, 10.4), 'ZnO': (0.24, 8.5), 'InSb': (0.014, 16.8), 'PbTe': (0.08, 400.)}
for h, (mm, e) in hosts.items():
    print(f'{h:6s} E_I={H.ionization_energy(mm,e)*1e3:7.2f} meV  a*={H.bohr_radius_A(mm,e):7.1f} A  n_Mott={H.mott_density_cm3(mm,e):.1e} cm^-3')"""),
('code', """for c in ['Si', 'SrSn2As2', 'SrSn2Sb2', 'SrCd2Sb2', 'Cd3As2', 'InSb', 'Eu5In2Sb6', 'KNa2Bi', 'SmSn2As2', 'ZrTe5', 'Mg3Sb2', 'SrZn2Sb2']:
    A, con = specific_activity(c)
    print(f'{c:10s} {A:10.3g} Bq/kg', max(con, key=lambda x: x[1])[0] if con and A > 1e-4 else '')"""),
]
for name, cells in books.items():
    nbf.write(nb(cells), os.path.join(HERE, name + '.ipynb'))
print('wrote', list(books))
