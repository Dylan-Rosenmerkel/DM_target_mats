"""Write (and optionally execute) the per-model notebooks of the share folder.

    python make_notebooks.py <bundle_dir> [--exec]

Each notebook: motivation -> model and rate (the equations of the report) -> how the code implements them -> the spectrum ->
how the spectrum enters CCDarkSens (stock dm_electron model, rate-file contract) -> the report's limits -> a limit from the published
DAMIC-M 2025 data computed live as a check.
"""
import os
import subprocess
import sys

import nbformat as nbf

SETUP = r'''import os, sys, json, inspect
sys.path.insert(0, os.path.abspath('..'))          # the folder that contains ldm/
import numpy as np
import matplotlib.pyplot as plt
from ldm import core, bridge, recast
plt.rcParams.update({'figure.dpi': 110, 'font.size': 9, 'legend.fontsize': 7})

resp = core.default_response()      # Si loss function Im[-1/eps(q, omega)]: QCDark2, the response CCDarkSens itself uses for Si
PROJ = json.load(open('../results/projections_1kgyr.json'))['models']     # the report's 1 kg-yr projections
DATA = json.load(open('../results/damicm2025_recasts.json'))               # limits from the published DAMIC-M 2025 data
CCDARKSENS_ROOT = os.environ.get('CCDARKSENS_ROOT', '')
RUN_SCAN = False    # set True (with CCDARKSENS_ROOT pointing at your CCDarkSens checkout) to rerun the report's scan for this model


def curve(ax, d, key='UL', x=lambda m: m, y=lambda u: u, **kw):
    """Plot a stored limit, skipping masses without one."""
    m = np.array(d['mchi_MeV'], float)
    u = np.array([np.nan if v is None else v for v in d[key]], float)
    ax.plot(x(m), y(u), **kw)


def existing(path, sx=1.0, sy=1.0, cols=(0, 1)):
    """An existing limit from ../data/existing_limits (units: see the README there), sorted in mass and scaled."""
    rows = []
    for line in open(os.path.join('../data/existing_limits', path)):
        q = line.replace(',', ' ').split()
        try:
            rows.append((float(q[cols[0]]) * sx, float(q[cols[1]]) * sy))
        except (ValueError, IndexError):
            pass
    a = np.array(sorted(rows))
    return a[:, 0], a[:, 1]


SENSEI = json.load(open('../results/sensei2023_recasts.json'))   # same models on the SENSEI at SNOLAB 2023 data (this work)


def nearest(d, m, key='UL'):
    i = int(np.argmin(np.abs(np.log(np.array(d['mchi_MeV'], float) / m))))
    return d['mchi_MeV'][i], d[key][i]
'''


def ccd_cells(key, tag, spec, masses, couplings, coupling, demo_mass, demo_couplings, label_scale=None, note=''):
    """Markdown + code cells: how this model's spectrum becomes a CCDarkSens scan."""
    lab = ''
    if label_scale:
        lab = (f"\n\n**Mass labels.** CCDarkSens writes masses into file names with six decimals in MeV, i.e. 1 eV resolution, too "
               f"coarse for eV-mass bosons. The scan therefore gets *labels* `m_MeV * {label_scale:g}` (the 'MeV' column holds keV); "
               f"the spectrum function converts back. Limits read from the scan are divided by the same factor.")
    md = (f"## Into CCDarkSens\n\nCCDarkSens needs only the deposited-energy spectrum dR/dE (events/kg/yr/eV) on a (mass, coupling) "
          f"grid; ionisation (p100K yield), pattern response, dark current and the profile likelihood are its own. The stock model type "
          f"`dm_electron` reads any such spectrum through `rates_dir` + `filename_template`, so **no CCDarkSens code changes**: "
          f"`bridge.make_scan_config` takes the stock example `configs/examples/dm_electron_heavy_projection_1kgyear.json` and replaces "
          f"its `model` block. The rate is linear in the coupling, so the spectrum is computed once per mass and rescaled.\n\n"
          f"Here the grid axis called `sigma_e_cm2` holds **{coupling}**. Energy step 0.01 eV up to 50 eV (`bridge.DE_EV`): the "
          f"stock 0.09 eV bins would miss narrow lines.{lab}{note}")
    demo = (f"spec = {spec}\n"
            f"MASSES = {masses}\n"
            f"COUPLINGS = {couplings}\n"
            f"# a two-file demo of the contract\n"
            f"demo = '../work/{key}/rates_demo'\n"
            f"bridge.write_rate_grid(spec, '{tag}', [{demo_mass}], {demo_couplings}, demo)\n"
            f"f = sorted(os.listdir(demo))[0]\n"
            f"print(f)\nprint(''.join(open(os.path.join(demo, f)).readlines()[:8]))\n"
            f"blk = bridge.model_block('{tag}', MASSES, COUPLINGS, '../work/{key}/rates')\n"
            f"blk.update(rates_dir=os.path.relpath(blk['rates_dir']), grid=f\"{{len(MASSES)}} masses x {{len(COUPLINGS)}} couplings\")\n"
            f"print('model block of the scan configuration:'); print(json.dumps(blk, indent=1))")
    back = f"/ {label_scale:g}" if label_scale else ''
    run = (f"if RUN_SCAN and CCDARKSENS_ROOT:\n"
           f"    rd, wd = '../work/{key}/rates', '../work/{key}'\n"
           f"    bridge.write_rate_grid(spec, '{tag}', MASSES, COUPLINGS, rd)\n"
           f"    cfg = bridge.make_scan_config(CCDARKSENS_ROOT, '{tag}', MASSES, COUPLINGS, rd, wd + '/out')\n"
           f"    new = bridge.read_limit(bridge.run_scan(cfg, wd + '/scan.json', CCDARKSENS_ROOT))\n"
           f"    for m, u in zip(new['mchi_MeV'], new['UL']):\n"
           f"        m0, u0 = nearest(PROJ['{key}'], m {back})\n"
           f"        print(f'm = {{m0:.4g}} MeV   new {{u:.3e}}   report {{u0 if u0 is None else format(u0, \".3e\")}}')\n"
           f"else:\n"
           f"    print('RUN_SCAN is False: using the stored limits of the report below')")
    return [nbf.v4.new_markdown_cell(md), nbf.v4.new_code_cell(demo), nbf.v4.new_code_cell(run)]


def damicm_md(extra=''):
    return nbf.v4.new_markdown_cell(
        "## Check: a limit from the published DAMIC-M 2025 data\n\n`ldm.recast` turns any spectrum into a 90 % CL limit from the "
        "DAMIC-M 2025 data (set D2, 1.257 kg-day; Table-1 counts and backgrounds for 2-4 e-; pattern efficiencies 38/65/79 %; p100K "
        "yield; DAMIC-M halo v0 = 238, vE = 250.2, vesc = 544 km/s; toy-based combined profile likelihood). The same code reproduces "
        "DAMIC-M's own Migdal and hidden-photon limits to 1.13-1.27 and 0.82-1.33 (report, App. E). One mass is recomputed here and "
        "compared with the stored curve." + extra)


def nb(cells):
    n = nbf.v4.new_notebook()
    n.metadata['kernelspec'] = dict(name='python3', display_name='Python 3', language='python')
    n.cells = cells
    return n


M = nbf.v4.new_markdown_cell
C = nbf.v4.new_code_cell

# ==================================================================================================================== 01 Higgs portal
NB = {}
NB['01_higgs_portal'] = [
    M(r"""# Higgs-portal dark matter in a silicon CCD
*Report: Sec. 3 and App. B (Migdal), App. C.1. Limits are on the spin-independent DM-nucleon cross section $\sigma_n$.*

**Motivation.** The Higgs portal is one of the three renormalisable ways a neutral dark sector can couple to the Standard Model: a
scalar $\phi$ mixes with the Higgs (angle $\theta$) and inherits its couplings, proportional to mass. The thermal model with
$m_\phi > m_\chi$ is excluded; the *secluded* regime $m_\phi < m_\chi$ survives. A direct-detection search tests the scattering coupling
whatever set the relic abundance.

**What this notebook shows.** Why a CCD sees this model through the nucleus (Migdal effect + quenched nuclear recoils) and not the
electron; the two rate formulas and how the code evaluates them; the spectrum handed to CCDarkSens; the limits."""),
    C(SETUP + "\nfrom ldm import higgs_portal as H, migdal_phonon as MP\n"
      "missing = [f for f in ('Si_pDoS.dat', 'Si_Zion.dat') if not os.path.exists(os.path.join('..', 'data', 'ext', f))]\n"
      "assert not missing, f'run  python ../fetch_data.py  once (DarkELF tables {missing})'"),
    M(r"""## Couplings and cross sections
$$\mathcal L\supset-g_\chi\,\phi\,\bar\chi\chi-\sin\theta\,\phi\sum_f\frac{m_f}{v}\bar ff-\sin\theta\,\phi\,\frac{f_Nm_N}{v}\bar NN,\qquad v=246\ \mathrm{GeV},\ f_N\simeq0.30 .$$
$$\bar\sigma_e=\frac{g_\chi^2y_e^2\sin^2\theta\,\mu_{\chi e}^2}{\pi(m_\phi^2+q_0^2)^2},\qquad
\sigma_n=\frac{g_\chi^2g_N^2\sin^2\theta\,\mu_{\chi n}^2}{\pi m_\phi^4},\qquad
\frac{\bar\sigma_e}{\sigma_n}\simeq\Big(\frac{m_e}{f_Nm_N}\Big)^2\Big(\frac{\mu_{\chi e}}{\mu_{\chi n}}\Big)^2 .$$
The electron is suppressed by its tiny Yukawa ($y_e = m_e/v$), the nucleus is enhanced coherently by $A^2 = 784$. Since the scalar
couples to protons and neutrons almost equally, $\sigma_n$ is exactly the quantity of standard SI nuclear-recoil and Migdal searches.
Mediator searches push $m_\phi \gtrsim 10$ MeV. All limits here, and DAMIC-M's Migdal limit, assume a contact interaction. The Migdal
channel ($q\lesssim1$ MeV) is unchanged by a 10 MeV mediator (2 % at 0.4 GeV); nuclear recoils of 1 GeV DM transfer 2-5 MeV and lose
12 % of their rate for $m_\phi=10$ MeV (1 % for 30 MeV). So DAMIC-M's Migdal limit on $\sigma_n$ is a limit on this model."""),
    C("for m in (1e6, 10e6, 100e6, 1e9):\n"
      "    print(f'm_chi = {m/1e6:6g} MeV:  sigma_e/sigma_n = {H.sigma_e_over_sigma_n(m, 1e12):.2e}')\n"
      "print()\nprint(inspect.getsource(H.sigma_n))"),
    M(r"""## Channel 1: the Migdal effect in a crystal
A suddenly kicked nucleus leaves its electrons behind with a small probability. In a crystal the nucleus is a moving charge
$Z_{\rm ion}(k)$ (nuclear charge minus the core electrons that move with it) and the valence electrons answer through the loss function:
$$\frac{dP}{d\omega}=\frac{4\alpha}{\omega^4}\int\frac{d^3k}{(2\pi)^3}\,Z_{\rm ion}^2(k)\,\frac{|\mathbf v_N\cdot\mathbf k|^2}{k^2}\,
\mathrm{Im}\Big[\frac{-1}{\epsilon(k,\omega)}\Big].$$
The free-nucleus (impulse) approximation needs a recoil of a few phonon energies, which ends the reach near 15-20 MeV. Following
Berghaus, Esposito, Essig & Sholapurkar (2210.06490) the nucleus is replaced by the lattice through its dynamic structure factor
$S(q,E)$:
$$\frac{dR}{d\omega}=\frac{\rho_\chi\alpha A^2\sigma_n}{3\pi^2m_N^3m_\chi\mu_{\chi n}^2\omega^4}\int dk\,k^2Z_{\rm ion}^2(k)\,
\mathrm{Im}\Big[\frac{-1}{\epsilon(k,\omega)}\Big]\int dq\,q^3|F|^2\,\frac32\int_{-1}^1dc\,c^2\int dE\,S(|\mathbf q-\mathbf k|,E)\,
\eta\Big(\frac{\omega+E}{q}+\frac{q}{2m_\chi}\Big).$$

**In the code** (`ldm/migdal_phonon.py`):
* `LatticeSF` builds $S(q,E)$ in the incoherent approximation from the Si phonon density of states: Debye-Waller factor, exact
  $n$-phonon recursion up to 10 phonons, Gaussian (impulse) form above. The zero-phonon term is what removes the cut-off.
* `dRdomega` does the $k$, $q$, $c$ and $E$ integrals on fixed grids; $\eta$ is the Standard Halo Model mean inverse speed.
* $Z_{\rm ion}$: Slater-screened core (`higgs_portal.Z_ion`); the loss function is the same QCDark2 table as everywhere else.

The phonon-aware rate equals the free-nucleus rate *without* threshold to 2 %, and reproduces Fig. 3 of 2210.06490 to 0.91-1.16."""),
    C("print(inspect.signature(MP.dRdomega))\n"
      "sf = MP.LatticeSF()                       # T = 0 lattice (130 K changes the rate by < 1 %)\n"
      "fig, ax = plt.subplots(figsize=(4.6, 3.2))\n"
      "for m, c in ((3e6, 'C0'), (30e6, 'C1'), (1e9, 'C2')):\n"
      "    E, R = MP.spectrum(resp, m, 1e-38, sf=sf)\n"
      "    ax.semilogy(E, R, color=c, label=f'Migdal, phonon-aware, {m/1e6:g} MeV')\n"
      "    Ei, Ri = H.migdal_spectrum(resp, m, 1e-38)\n"
      "    if len(Ei):\n"
      "        ax.semilogy(Ei, Ri, color=c, ls=':', lw=1)\n"
      "En, Rn = H.nuclear_ee_spectrum(1e9, 1e-38, quench=lambda e: H.measured_quenching(e, 'impact'))\n"
      "ax.semilogy(En, Rn, color='k', label='nuclear recoils, 1 GeV (IMPACT quenching)')\n"
      "ax.set(xlabel='electron-equivalent energy [eV]', ylabel='dR/dE [events/kg/yr/eV]', xlim=(0, 50), ylim=(1e-4, 1e5),\n"
      "       title=r'$\\sigma_n = 10^{-38}$ cm$^2$ (dotted: impulse approximation)')\n"
      "ax.legend(); plt.show()"),
    M(r"""## Channel 2: nuclear recoils and quenching
Above $\sim0.4$ GeV the recoil itself ionises:
$$\frac{dR}{dE_R}=\frac{\rho_\chi\sigma_nA^2}{2m_\chi\mu_{\chi n}^2}\,\eta(v_{\min}),\qquad v_{\min}=\sqrt{\frac{m_NE_R}{2\mu_{\chi N}^2}},$$
and only the fraction $Y(E_R)$ becomes electron-hole pairs. We use the IMPACT measurement (PRL 131 (2023) 091801), power law
$Y=0.302\,(E_R/10\ \mathrm{keV})^{0.261}$, measured down to 0.1 keV$_{\rm nr}$; Lindhard lies 1.4-1.6 times above the data.
`higgs_portal.nuclear_ee_spectrum` maps $dR/dE_R$ to the electron-equivalent energy $E = Y(E_R)E_R$ with the Jacobian."""),
    C("Er = np.geomspace(20, 5000, 100)\n"
      "fig, ax = plt.subplots(figsize=(4.2, 2.8))\n"
      "ax.semilogx(Er / 1e3, H.measured_quenching(Er, 'impact'), 'k', label='IMPACT power law (used)')\n"
      "ax.semilogx(Er / 1e3, H.lindhard_quenching(Er), 'C0--', label='Lindhard')\n"
      "ax.axvspan(0.02, 0.1, color='0.9', label='not measured')\n"
      "ax.set(xlabel='$E_R$ [keV$_{nr}$]', ylabel='quenching factor Y', xlim=(0.02, 5)); ax.legend(); plt.show()\n"
      "print(inspect.getsource(H.measured_quenching))"),
    M(r"""## The spectrum handed to CCDarkSens
Sum of the phonon-aware Migdal spectrum, the quenched nuclear recoils (IMPACT) and the (negligible) electron channel, at $\sigma_n$ = 1
cm$^2$ on one electron-equivalent grid. This is the report's headline configuration (`hp_heavy_phonon_qmeas`)."""),
    C("def hp_spectrum(m_MeV, dE=0.05):\n"
      "    m = m_MeV * 1e6\n"
      "    E = np.arange(resp['E_gap_eV'], 50.0 + 0.5 * dE, dE)\n"
      "    R = np.zeros_like(E)\n"
      "    Em, Rm = MP.spectrum(resp, m, 1.0, dE=dE, sf=sf)\n"
      "    if len(Em):\n"
      "        R += np.interp(E, Em, Rm, left=0.0, right=0.0)\n"
      "    En, Rn = H.nuclear_ee_spectrum(m, 1.0, dE=dE, quench=lambda e: H.measured_quenching(e, 'impact'))\n"
      "    R += np.interp(E, En, Rn, left=0.0, right=0.0)\n"
      "    Ee, Re = core.spectrum(resp, m, dE=dE, sigma_e_cm2=H.sigma_e_over_sigma_n(m, 1e12))\n"
      "    if len(Ee):\n"
      "        R += np.interp(E, Ee, Re, left=0.0, right=0.0)\n"
      "    if not np.any(R > 0):\n"
      "        return np.array([]), np.array([])\n"
      "    i1 = np.where(R > 0)[0][-1] + 1\n"
      "    return E[:i1], R[:i1]"),
    *ccd_cells('hp', 'HPheavyphQm', 'hp_spectrum', 'list(np.geomspace(0.001, 1000.0, 31))', 'list(np.geomspace(1e-48, 1e-26, 133))',
               'sigma_n [cm^2]', 30.0, '[1e-38, 1e-37]'),
    M(r"""## Limits
Black: 1 kg-yr projection (CCDarkSens pattern analysis). Orange: the same model constrained by the published DAMIC-M 2025 data (this
work: Migdal + nuclear recoils). Grey dashed: DAMIC-M's own Migdal-only limit, a limit on the same $\sigma_n$. Blue: excluded by the
published limits on the same spin-independent $\sigma_n$ (strongest at each mass of the SENSEI, DAMIC-M, XENON1T, DarkSide-50, PandaX-4T
Migdal limits and CRESST-III); purple: DarkSide-50 2025, which assumes quenching fluctuations. Against these, the DAMIC-M data with
nuclear recoils are 5x weaker than DarkSide-50 Migdal at 0.42 GeV, comparable to the best at 0.65 GeV, 21x below CRESST-III at 1 GeV,
and 10-50x above DarkSide-50 with quenching fluctuations: a cross-check with a different target, not the leading limit. Below 0.4 GeV
the Higgs portal is limited by DAMIC-M's own Migdal analysis, and our number is a recast of it. The nuclear-recoil part
below 0.63 GeV rests on the extrapolated yield below 0.1 keV$_{\rm nr}$ (report Sec. 3.5: requiring measured yield weakens the limit
8.0x at 0.4 GeV). Below ~8 MeV a thermal relic is excluded by BBN + Planck (report Sec. 2.4)."""),
    C("fig, ax = plt.subplots(figsize=(5, 3.4))\n"
      "curve(ax, PROJ['hp'], color='k', lw=1.8, label='1 kg-yr projection')\n"
      "curve(ax, DATA['models']['hp'], color='C1', label='DAMIC-M 2025 data, same model (this work)')\n"
      "x, y = recast.load_curve('../data/previous_limits/DAMIC-M_2025_Migdal_heavy.txt')   # mass column in MeV\n"
      "ax.plot(x, y, color='0.45', ls='--', lw=1, label='DAMIC-M 2025 published (Migdal only)')\n"
      "g = np.geomspace(0.3, 1e3, 400); env = np.full_like(g, np.inf)\n"
      "for f, sx, sy in (('SENSEI-Migdal.dat', 1, 1e-35), ('XENON1T-Migdal.dat', 1, 1e-39), ('Darkside-Migdal.dat', 1, 1e-39),\n"
      "                  ('Pandax_Migdal_2023.csv', 1e3, 1), ('CRESST2019-2024.txt', 1e3, 1), ('TESSERACT2025.txt', 1e3, 1)):\n"
      "    xx, yy = existing('ccdarksens/Migdal_heavy/' + f, sx, sy)\n"
      "    env = np.minimum(env, np.exp(np.interp(np.log(g), np.log(xx), np.log(yy), left=np.inf, right=np.inf)))\n"
      "env = np.minimum(env, np.exp(np.interp(np.log(g), np.log(x), np.log(y), left=np.inf, right=np.inf)))   # DAMIC-M Migdal\n"
      "ax.fill_between(g, env, 1e-27, color='#c9daf0', alpha=0.75, lw=0, label='excluded (Migdal: SENSEI, DAMIC-M, XENON1T,\\nDarkSide-50, PandaX-4T; CRESST-III)')\n"
      "xx, yy = existing('ds50_2025_qf_points.csv', 1e3); ax.plot(xx, yy, 'v-', color='C4', ms=3, label='DarkSide-50 2025 (quenching fluct.)')\n"
      "ax.axvspan(0.3, 7.8, color='0.92', zorder=0, label='if a thermal relic: excluded by BBN+Planck')\n"
      "ax.set(xscale='log', yscale='log', xlim=(0.3, 1e3), ylim=(1e-44, 1e-27), xlabel=r'$m_\\chi$ [MeV]',\n"
      "       ylabel=r'$\\sigma_n$ [cm$^2$] (90% CL)', title='Higgs portal, heavy scalar')\n"
      "ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1), fontsize=6); plt.show()\n"
      "for m in (1, 10, 100, 400, 1000):\n"
      "    m0, u = nearest(PROJ['hp'], m)\n"
      "    print(f'm = {m0:7.3g} MeV  sigma_n < {u:.2e} cm^2   g_chi sin(theta) < {H.gchi_sin_from_sigma_n(u, m0*1e6, 10e6):.1e} (m_phi = 10 MeV)')"),
    damicm_md(),
    C("m, u0 = nearest(DATA['models']['hp_mig'], 30.0)      # Migdal only: the channel DAMIC-M analysed\n"
      "Em, Rm = MP.spectrum(resp, m * 1e6, 1.0, dE=0.05, sf=sf, halo=recast.DAMICM_HALO)\n"
      "print(f'{m:.3g} MeV: now {recast.limit_from_spectrum(Em, Rm):.3e}   stored {u0:.3e} cm^2')\n"
      "x, y = recast.load_curve('../data/previous_limits/DAMIC-M_2025_Migdal_heavy.txt')\n"
      "print(f'DAMIC-M published Migdal limit at {m:.3g} MeV: {np.exp(np.interp(np.log(m), np.log(x), np.log(y))):.3e} cm^2')"),
]

# ==================================================================================================================== 02 inelastic
NB['02_inelastic_dm'] = [
    M(r"""# Inelastic (pseudo-Dirac) dark matter with eV splittings
*Report: Sec. 4 and App. C.2. Limits are on $f\bar\sigma_e$ ($f$: fraction of the halo in the incoming state) and, for the thermal
model, on $y=\epsilon^2\alpha_D(m_\chi/m_{A'})^4$.*

**Motivation.** A thermal Dirac fermion annihilating through a dark photon is excluded by the CMB. A small Majorana mass splits it
into $\chi_1,\chi_2$ (splitting $\delta$); the dark photon couples off-diagonally, annihilation needs both states, and once $\chi_2$ is
depleted the CMB bound fades. eV splittings, where de-excitation deposits a few electrons, are reachable only by low-threshold
semiconductors."""),
    C(SETUP + "\nfrom ldm import inelastic as I"),
    M(r"""## Model and rate
$$\mathcal L\supset g_DA'_\mu\bar\chi_2\gamma^\mu\chi_1+\mathrm{h.c.}+\epsilon eA'_\mu J^\mu_{\rm EM},\qquad
\bar\sigma_e=\frac{16\pi\alpha\alpha_D\epsilon^2\mu_{\chi e}^2}{(m_{A'}^2+q_0^2)^2}=\frac{16\pi\alpha\mu_{\chi e}^2\,y}{m_\chi^4}.$$
The rate is the common loss-function formula (report Eq. 1),
$$\frac{dR}{d\omega}=f\,\frac{\rho_\chi}{m_\chi\rho_T}\,\frac{\bar\sigma_e}{8\pi^2\alpha\mu_{\chi e}^2}\int dq\,q^3|F(q)|^2\,
\mathrm{Im}\Big[\frac{-1}{\epsilon(q,\omega)}\Big]\,\eta(v_{\min}),$$
with $F = 1$ (heavy dark photon) and inelastic kinematics: $\omega+\delta=\mathbf q\cdot\mathbf v-q^2/2m_\chi$, so
$$v_{\min}(q,\omega)=\Big|\frac{\omega+\delta}{q}+\frac{q}{2m_\chi}\Big| .$$
$\delta>0$: up-scattering (endothermic); $\delta<0$: down-scattering (exothermic), which needs no kinetic energy.

**In the code** (`ldm/core.py`): `vmin_inel` is the formula above; `q_window` solves $|\ldots|\le v_E+v_{\rm esc}$ for the allowed $q$
range at each $\omega$ (two branches for $\delta<0$); `dRdomega` integrates $q^4\,|F|^2\,W\,\eta$ in $\ln q$; `inelastic.spectrum`
just passes $\delta$ and $f$."""),
    C("print(inspect.getsource(core.vmin_inel)); print(inspect.getsource(core.q_window))"),
    M(r"""## The signal
Down-scattering puts a line near $|\delta|$, broadened by the DM motion and shifted down for light DM, which takes part of $|\delta|$
as its own recoil. Up-scattering needs $\tfrac12 m_\chi v^2 > \delta + E_g$: about 1 MeV of threshold per 3 eV of splitting."""),
    C("fig, axs = plt.subplots(1, 2, figsize=(8, 3))\n"
      "for m in (0.1, 1, 10, 100):\n"
      "    E, R = I.spectrum(resp, m * 1e6, -10.0)\n"
      "    axs[0].plot(E, R / R.max(), label=f'{m:g} MeV')\n"
      "axs[0].set(xlabel='E [eV]', ylabel='dR/dE (peak = 1)', xlim=(0, 15), title=r'exothermic, $\\delta = -10$ eV'); axs[0].legend()\n"
      "for d, lab in ((0.0, 'elastic'), (-10.0, r'$\\delta=-10$ eV'), (-20.0, r'$\\delta=-20$ eV'), (3.0, r'$\\delta=+3$ eV')):\n"
      "    E, R = I.spectrum(resp, 10e6, d)\n"
      "    axs[1].semilogy(E, R, label=lab)\n"
      "axs[1].set(xlabel='E [eV]', ylabel='dR/dE [/kg/yr/eV] per cm$^2$', xlim=(0, 30), title=r'$m_\\chi = 10$ MeV, equal $\\bar\\sigma_e$')\n"
      "axs[0].legend(fontsize=6); axs[1].legend(fontsize=6); plt.tight_layout(); plt.show()\n"
      "for d in (1, 3, 10):\n"
      "    print(f'endothermic delta = {d} eV: lightest DM that can make a pair = {I.endothermic_mass_threshold(d)/1e6:.2f} MeV')"),
    M(r"""**No kinematic mass threshold for down-scattering.** When the DM motion is negligible ($m_\chi\ll|\delta|/2v_{\max}^2$), the rate becomes
$$R\simeq\frac{\rho_\chi\bar\sigma_e(2m_\chi)^{3/2}}{4\pi^2\alpha\rho_T\mu_{\chi e}^2}\int_{E_g}^{|\delta|}d\omega\,(|\delta|-\omega)^{3/2}\,
\mathrm{Im}\Big[\frac{-1}{\epsilon(q\to0,\omega)}\Big]\ \propto\ m_\chi^{-1/2}\quad(m_\chi\ll m_e).$$
The full calculation agrees: $R\sqrt{m_\chi}$ is constant to 8 % between 3 and 30 keV. This is a detector property, not a physics
target: a thermal origin is excluded below ~8 MeV."""),
    C("for m in (3e3, 10e3, 30e3):\n"
      "    E, R = I.spectrum(resp, m, -20.0)\n"
      "    print(f'm = {m/1e3:4g} keV   R*sqrt(m) = {np.trapezoid(R, E) * np.sqrt(m):.3e}')"),
    M(r"""## How many excited states are there?
For eV splittings the excited fraction is set by $\chi_2\chi_2\to\chi_1\chi_1$ long after freeze-out. Baryakhtar et al.
(2006.13918, Eq. 3.5):
$$f_*\sim\mathrm{few}\times10^{-4}\Big(\frac{m_\chi}{100\,\mathrm{MeV}}\Big)^{7/2}\Big(\frac{\alpha_D}{0.5}\Big)^{-2}
\Big(\frac{\delta}{\mathrm{keV}}\Big)^{-1}\Big(\frac{m_{A'}}{3m_\chi}\Big)^4,\quad\text{capped at }1/2 .$$
The relic abundance fixes $y\sim10^{-10}(m_\chi/100\ \mathrm{MeV})^2$. A limit on $f\bar\sigma_e$ becomes a limit on $y$ by dividing
by $f_*\,\bar\sigma_e/y$. "few" is taken between 1 and 5."""),
    C("def f_star(m_eV, delta_eV, pref, alpha_D=0.5, ratio=3.0):\n"
      "    return np.minimum(pref * (m_eV / 1e8) ** 3.5 * (alpha_D / 0.5) ** -2 * (delta_eV / 1e3) ** -1 * (ratio / 3.0) ** 4, 0.5)\n\n"
      "def sigma_per_y(m_eV):        # sigma_e / y = 16 pi alpha mu^2 / m^4  [cm^2]\n"
      "    mu = m_eV * core.ME / (m_eV + core.ME)\n"
      "    return 16 * np.pi * core.ALPHA * mu ** 2 / m_eV ** 4 * core.HBARC_EV_CM ** 2"),
    *ccd_cells('idm_exo10', 'IDMexo10', 'lambda m: I.spectrum(resp, m * 1e6, -10.0)', 'list(np.geomspace(0.001, 1000.0, 31))',
               'list(np.geomspace(1e-48, 1e-26, 133))', 'f * sigma_e [cm^2]', 10.0, '[1e-42, 1e-41]',
               note="\n\nOther splittings: replace -10.0 and the tag; the report has exothermic 2, 5, 10, 20, 50 eV and endothermic 1, 3, 10 eV "
                    "(`PROJ['idm_exo2']`, ..., `PROJ['idm_endo10']`). With the stock example configuration this reproduces the stored "
                    "limits exactly."),
    M(r"""## Limits
Left: projections in $f\bar\sigma_e$ (only this model: an elastic curve would not be a limit on $f\bar\sigma_e$). Right: thermal model
in coupling space, $\delta = -10$ eV: projection and DAMIC-M 2025 data, bands = factor-five uncertainty of $f_*$; green = relic
target. The projection is 0.8-5x above the target at 0.1-0.25 GeV for 5-10 eV splittings: at the edge."""),
    C("fig, axs = plt.subplots(1, 2, figsize=(8.4, 3.3))\n"
      "ax = axs[0]\n"
      "for i, d in enumerate((2, 5, 10, 20, 50)):\n"
      "    curve(ax, PROJ[f'idm_exo{d}'], color=f'C{i}', label=f'exothermic {d} eV')\n"
      "for i, d in enumerate((1, 3, 10)):\n"
      "    curve(ax, PROJ[f'idm_endo{d}'], color=f'C{i}', ls='--', lw=1, label=f'endothermic {d} eV')\n"
      "ax.axvspan(1e-3, 7.8, color='0.93', zorder=0, label='if a thermal relic: excluded by BBN+Planck')\n"
      "ax.set(xscale='log', yscale='log', xlim=(1e-3, 1e3), ylim=(1e-46, 1e-30), xlabel=r'$m_\\chi$ [MeV]', ylabel=r'$f\\bar\\sigma_e$ [cm$^2$]')\n"
      "ax.legend(ncol=2, fontsize=6)\n"
      "ax = axs[1]\n"
      "d = PROJ['idm_exo10']; m = np.array(d['mchi_MeV']) * 1e6; u = np.array([np.nan if v is None else v for v in d['UL']])\n"
      "y_lo = u / (f_star(m, 10.0, 5e-4) * sigma_per_y(m)); y_hi = u / (f_star(m, 10.0, 1e-4) * sigma_per_y(m))\n"
      "ax.fill_between(m / 1e6, y_lo, y_hi, color='k', alpha=0.25, lw=0, label='1 kg-yr projection')\n"
      "dd = DATA['idm']; md = np.array(dd['masses_MeV']) * 1e6; ud = np.array([np.nan if v is None else v for v in dd['limits']['-10']])\n"
      "ax.fill_between(md / 1e6, ud / (f_star(md, 10.0, 5e-4) * sigma_per_y(md)), ud / (f_star(md, 10.0, 1e-4) * sigma_per_y(md)),\n"
      "                color='C1', alpha=0.35, lw=0, label='DAMIC-M 2025 data (this work)')\n"
      "mt = np.geomspace(1e7, 1e9, 50); ax.plot(mt / 1e6, 1e-10 * (mt / 1e8) ** 2, 'g', label='thermal relic target')\n"
      "ax.axvspan(1, 7.8, color='0.93', zorder=0, label='if a thermal relic: excluded by BBN+Planck')\n"
      "ax.set(xscale='log', yscale='log', xlim=(3, 1e3), ylim=(1e-13, 1e-2), xlabel=r'$m_\\chi$ [MeV]',\n"
      "       ylabel=r'$y=\\epsilon^2\\alpha_D(m_\\chi/m_{A^\\prime})^4$', title=r'$\\delta=-10$ eV, $\\alpha_D=0.5$, $m_{A^\\prime}=3m_\\chi$')\n"
      "ax.legend(fontsize=6); plt.tight_layout(); plt.show()"),
    M(r"""## What the published data already say
Gu, Wu & Zhu (arXiv:2203.06664) set the first eV-splitting iDM limits, from SENSEI@MINOS data: $\approx10^{-38}$ cm$^2$ at 10 MeV for
$\delta=-10$ eV (our recast of the same data: $3\times10^{-38}$). The same recast applied to the SENSEI at SNOLAB 2023 data (blue dashed)
and to the DAMIC-M 2025 data (orange; the first iDM limit from DAMIC-M) shows DAMIC-M 25-40x stronger for $|\delta|$ = 5-10 eV and
5-15x for 20 eV."""),
    C("fig, axs = plt.subplots(1, 3, figsize=(9, 2.9), sharey=True)\n"
      "for ax, d in zip(axs, (5, 10, 20)):\n"
      "    curve(ax, PROJ[f'idm_exo{d}'], color='k', lw=1.6, label='1 kg-yr projection')\n"
      "    md = np.array(DATA['idm']['masses_MeV']); ud = np.array([np.nan if v is None else v for v in DATA['idm']['limits'][f'{-float(d):+g}']])\n"
      "    ax.plot(md, ud, color='C1', label='DAMIC-M 2025 data (this work)')\n"
      "    us = np.array([np.nan if v is None else v for v in SENSEI['models'][f'idm_exo{d}']])\n"
      "    ax.plot(SENSEI['masses_MeV'], us, 'C0--', lw=1, label='SENSEI 2023 data (this work)')\n"
      "    ax.axvspan(1e-3, 7.8, color='0.93', zorder=0)\n"
      "    ax.set(xscale='log', yscale='log', xlim=(1e-3, 1e3), ylim=(1e-46, 1e-34), xlabel=r'$m_\\chi$ [MeV]', title=f'$\\delta = -{d}$ eV')\n"
      "axs[0].set_ylabel(r'$f\\bar\\sigma_e$ [cm$^2$] (90% CL)'); axs[2].legend(fontsize=6)\n"
      "plt.tight_layout(); plt.show()\n"
      "print('SENSEI@MINOS check, delta = -10 eV:', SENSEI['minos2020_check'])"),
    damicm_md(),
    C("i = int(np.argmin(np.abs(np.log(np.array(DATA['idm']['masses_MeV']) / 10.0))))\n"
      "m, u0 = DATA['idm']['masses_MeV'][i], DATA['idm']['limits']['-10'][i]\n"
      "E, R = I.spectrum(resp, m * 1e6, -10.0, halo=recast.DAMICM_HALO)\n"
      "print(f'{m:.3g} MeV, delta = -10 eV: now {recast.limit_from_spectrum(E, R):.3e}   stored {u0:.3e} cm^2')"),
]

# ==================================================================================================================== 04 EDM
NB['03_electric_dipole_dm'] = [
    M(r"""# Electric-dipole dark matter
*Report: Sec. 5. Limits are on $\bar\sigma_e$ and on the dipole moment $D$.*

**Motivation.** A neutral Dirac fermion can carry an electric dipole moment, e.g. as a composite of charged constituents or from CP
violation in the dark sector. MeV-GeV DM may carry $D$ up to $\sim3\times10^{-16}\,e$ cm without conflict with astrophysics and
cosmology (Sigurdson et al. 2004). The interaction is photon exchange: no new mediator, and a momentum dependence halfway between
the two DM-electron benchmarks."""),
    C(SETUP),
    M(r"""## Model and rate
$$\mathcal L=-\frac i2D\,\bar\chi\sigma^{\mu\nu}\gamma^5\chi F_{\mu\nu}.$$
Non-relativistically the dipole sees the electron's Coulomb field, $V(\mathbf q)=-ieD(\boldsymbol\sigma_\chi\cdot\mathbf q)/q^2$, with spin
average $|V|^2=e^2D^2/q^2$ (Catena et al. 2105.02233). This is the common loss-function rate with
$$|F(q)|^2=\Big(\frac{q_0}{q}\Big)^2,\qquad \bar\sigma_e=\frac{4\mu_{\chi e}^2D^2}{\alpha m_e^2}
=5.0\times10^{-41}\,\mathrm{cm^2}\Big(\frac{D}{10^{-21}\,e\,\mathrm{cm}}\Big)^2\Big(\frac{\mu_{\chi e}}{m_e}\Big)^2,$$
($D$ including the charge, natural units). **In the code** this is one argument: `core.spectrum(resp, m, extra_q_weight=lambda q: (core.Q0/q)**2)`."""),
    C("def sigma_from_D(D_ecm, m_eV):\n"
      "    \"\"\"sigma_e-bar [cm^2] for a dipole D [e cm]: 4 mu^2 D^2/(alpha m_e^2), D -> e D in natural units.\"\"\"\n"
      "    mu = m_eV * core.ME / (m_eV + core.ME)\n"
      "    D = np.sqrt(4 * np.pi * core.ALPHA) * D_ecm / core.HBARC_EV_CM         # e * (D/cm) in 1/eV\n"
      "    return 4 * mu ** 2 * D ** 2 / (core.ALPHA * core.ME ** 2) * core.HBARC_EV_CM ** 2\n\n"
      "def D_from_sigma(sig, m_eV):\n"
      "    return 1e-21 * np.sqrt(sig / sigma_from_D(1e-21, m_eV))\n\n"
      "print(f'check: D = 1e-21 e cm, m >> m_e: sigma_e = {sigma_from_D(1e-21, 1e12):.2e} cm^2 (report: 5.0e-41)')\n"
      "fig, ax = plt.subplots(figsize=(4.6, 3))\n"
      "for lab, w in (('heavy, F = 1', None), (r'dipole, $|F|^2=(q_0/q)^2$', lambda q: (core.Q0 / q) ** 2),\n"
      "               (r'ultralight, $|F|^2=(q_0/q)^4$', lambda q: (core.Q0 / q) ** 4)):\n"
      "    E, R = core.spectrum(resp, 10e6, **({} if w is None else dict(extra_q_weight=w)))\n"
      "    ax.semilogy(E, R / np.trapezoid(R, E), label=lab)\n"
      "ax.set(xlabel='E [eV]', ylabel='dR/dE (unit area)', xlim=(0, 30), ylim=(1e-4, 1), title='10 MeV'); ax.legend(); plt.show()"),
    *ccd_cells('edm', 'EDM', 'lambda m: core.spectrum(resp, m * 1e6, extra_q_weight=lambda q: (core.Q0 / q) ** 2)',
               'list(np.geomspace(0.001, 1000.0, 31))', 'list(np.geomspace(1e-48, 1e-26, 133))', 'sigma_e [cm^2] (dipole form factor)',
               10.0, '[1e-41, 1e-40]'),
    M(r"""## Limits
The dipole form factor is not new to CCDs: SENSEI (2018) and DAMIC (2019) published $\bar\sigma_e$ limits for $F\propto1/q$ from early
data, and the dipole coupling has been constrained from XENON10/XENON1T (Catena et al. 2019; XENON 2021) and SENSEI@MINOS (Catena et al.
2021). Converted with $D=2g/\Lambda$ (their $\rho_\chi=0.4$ GeV/cm$^3$; read off figures, so not drawn): $D\approx1.6\times10^{-19}\,e$ cm
at 10 MeV (XENON10), $\approx2\times10^{-19}$ at 15-20 MeV (SENSEI@MINOS), $\approx8\times10^{-20}$ at 100-150 MeV (XENON1T). The published
DAMIC-M data give $3\times10^{-20}$ at 8-13 MeV and $6\times10^{-20}$ at 110 MeV (this work): 5-6x stronger below 30 MeV, ~1.3x at
110 MeV. Blue dashed: the same recast on the SENSEI at SNOLAB 2023 data, 6x weaker in $D$. A 1 kg-yr exposure would improve on the
DAMIC-M data by ~60 in $D$."""),
    C("fig, axs = plt.subplots(1, 2, figsize=(8.4, 3.2))\n"
      "for ax, f, yl in ((axs[0], lambda m, u: u, r'$\\bar\\sigma_e$ [cm$^2$]'), (axs[1], lambda m, u: D_from_sigma(u, m * 1e6), r'$D$ [$e$ cm]')):\n"
      "    for d, kw in ((PROJ['edm'], dict(color='k', lw=1.8, label='1 kg-yr projection')),\n"
      "                  (DATA['models']['edm'], dict(color='C1', label='DAMIC-M 2025 data (this work)')),\n"
      "                  (dict(mchi_MeV=SENSEI['masses_MeV'], UL=SENSEI['models']['edm']), dict(color='C0', ls='--', lw=1, label='SENSEI 2023 data (this work)'))):\n"
      "        m = np.array(d['mchi_MeV']); u = np.array([np.nan if v is None else v for v in d['UL']])\n"
      "        ax.loglog(m, f(m, u), **kw)\n"
      "    ax.axvspan(0.3, 7.8, color='0.93', zorder=0, label='if a thermal relic: excluded by BBN+Planck'); ax.set(xlim=(0.3, 1e3), xlabel=r'$m_\\chi$ [MeV]', ylabel=yl + ' (90% CL)')\n"
      "axs[0].legend(fontsize=6); axs[1].legend(fontsize=6); plt.tight_layout(); plt.show()\n"
      "for m in (10, 100, 1000):\n"
      "    m0, u = nearest(PROJ['edm'], m); print(f'{m0:6.3g} MeV: sigma_e < {u:.1e} cm^2, D < {D_from_sigma(u, m0 * 1e6):.1e} e cm')"),
    damicm_md(),
    C("m0, u0 = nearest(DATA['models']['edm'], 13.0)\n"
      "E, R = core.spectrum(resp, m0 * 1e6, halo=recast.DAMICM_HALO, extra_q_weight=lambda q: (core.Q0 / q) ** 2)\n"
      "print(f'{m0:.3g} MeV: now {recast.limit_from_spectrum(E, R):.3e}   stored {u0:.3e} cm^2')"),
]

# ==================================================================================================================== 05 bosonic absorption
NB['04_bosonic_absorption'] = [
    M(r"""# Absorption of bosonic dark matter: vector (dark photon, B-L, L_e) and axion-like particle
*Report: Sec. 6. Limits are on $\kappa = g_e/e$ (vector) and $g_{aee}$ (ALP).*

**Motivation.** Light bosons produced non-thermally (e.g. vacuum misalignment) are cold DM at any mass. Three can be absorbed by
electrons: a kinetically mixed dark photon (DAMIC-M's benchmark), a gauge boson of a $U(1)$ under which electrons are charged
($B-L$, $L_e$), and an ALP coupled to electrons. Absorbed at rest, the boson deposits its mass: an eV boson gives a line of a few
electrons."""),
    C(SETUP + "\nfrom ldm import absorption as AB"),
    M(r"""## Rates
$q = mv \approx 0$, so only the optical response enters (Mitridate et al. 2106.12586, Eqs. 39-40, 46-47):
$$R_V=\Big(\frac{g_e}{e}\Big)^2\frac{\rho_\chi}{\rho_T}\,\mathrm{Im}\Big[\frac{-1}{\epsilon(0,m)}\Big],\qquad
R_{\rm ALP}=\Big(\frac{g_{aee}}{e}\Big)^2\frac{\rho_\chi}{\rho_T}\,\frac{3m^2}{4m_e^2}\,\mathrm{Im}\,\epsilon(0,m).$$
The vector is screened exactly like the dark photon, so $g_e=e\kappa$ and every dark-photon limit is a limit on $g_e$. The ALP couples
to the spin and is not screened. (A scalar coupled to electrons needs a response not contained in $\epsilon$; not treated.)

**Optical constants** (`data/Si_eps_optical_130K_v2.dat`): measured Si at 130 K, Green 2008 + Rajkanan temperature ratio below 3 eV,
Franta et al. 2017 to 40 eV, Mermin fit above (report Sec. 2.2). **In the code**: `AB.rate_vector`, `AB.rate_pseudoscalar` are the two
formulas; the spectrum for CCDarkSens is a narrow triangle of total area $R$ at $E = m$."""),
    C("w, e1, e2 = AB.load_optical()\n"
      "fig, ax = plt.subplots(figsize=(4.6, 3))\n"
      "ax.semilogy(w, e2 / (e1 ** 2 + e2 ** 2), 'k', label=r'Im$[-1/\\epsilon]$ (vector)')\n"
      "ax.semilogy(w, e2, 'C1', label=r'Im $\\epsilon$ (ALP)')\n"
      "ax.set(xlim=(1, 50), ylim=(1e-3, 1e2), xlabel='$\\omega = m$ [eV]'); ax.legend(); plt.show()\n"
      "print(inspect.getsource(AB.rate_vector))\n\n"
      "def line_spectrum(m_eV, rate, half=0.05):\n"
      "    \"\"\"Absorption deposits omega = m: a triangle of total area `rate` (events/kg/yr) and half-width 0.05 eV.\"\"\"\n"
      "    return m_eV + np.array([-half, 0.0, half]), np.array([0.0, rate / half, 0.0])"),
    *ccd_cells('vec_abs', 'VecAbs', 'lambda lab: line_spectrum(lab * 1e3, AB.rate_vector(lab * 1e3, 1.0))',
               'list(np.geomspace(1.5, 48.0, 16) * 1e-3)', 'list(np.geomspace(1e-40, 1e-22, 109))', 'kappa^2 = (g_e/e)^2', 0.0164,
               '[1e-34, 1e-33]', label_scale=1e3,
               note="\n\nThe ALP is the same with `AB.rate_pseudoscalar`, tag `ALPAbs`, couplings $g_{aee}^2$ = `np.geomspace(1e-32, 1e-14, 109)`."),
    M(r"""## Limits
**Vector:** any dark-photon limit is a limit on $g_e=e\kappa$ (the vector couples to the same current), so the published DAMIC-M,
SENSEI, SuperCDMS and XENONnT dark-photon limits apply directly and the DAMIC-M data add nothing new. The projection reaches
$g_e\simeq3\times10^{-18}$ near the 16.4 eV plasmon, 20-120x below the published DAMIC-M limit. Stellar emission limits only the dark
photon. A $B-L$ vector decays to neutrinos, $\Gamma=3g^2m/24\pi$; a lifetime above 150 Gyr needs $g\lesssim5.9\times10^{-17}(m/{\rm eV})^{-1/2}$
(dotted), stronger than every direct-detection limit; the projection goes below it at 6-22 eV. **ALP:** the DAMIC-M data give
$g_{aee}\le7.6\times10^{-12}$ at 10-11 eV (this work): new, and the strongest direct-detection limit at 3-15 eV, 20-30x below SuperCDMS
HVeV Run 4 and 1.5-9x below XENONnT at 12-15 eV. The projection, $(1.9$-$4)\times10^{-13}$ at 6-15 eV, stays 1.2-2.5x above the red-giant
bound $1.6\times10^{-13}$ (95% CL): a laboratory cross-check, not the leading probe."""),
    C("fig, axs = plt.subplots(1, 2, figsize=(8.4, 4.4))\n"
      "ev = lambda m: m * 1e6\n"
      "curve(axs[0], PROJ['vec_abs'], x=ev, y=np.sqrt, color='k', lw=1.8, label='1 kg-yr projection')\n"
      "curve(axs[0], DATA['models']['vec'], x=ev, color='C1', label='DAMIC-M 2025 data (this work)')\n"
      "x, y = recast.load_curve('../data/previous_limits/DAMIC-M_2025_hidden_photon.txt')     # mass column in eV\n"
      "axs[0].plot(x, y, color='0.45', ls='--', lw=1, label='DAMIC-M 2025 published (dark photon)')\n"
      "dp = 'ccdarksens/dark_photon/'\n"
      "for f, sx, sy, cols, lab, kw in (('SENSEI_limit_HP.csv', 1, 1e-15, (0, 1), 'SENSEI 2023', dict(color='C0')),\n"
      "                                 ('SCDMS_HP2024.txt', 1, 1, (0, 1), 'SuperCDMS HVeV', dict(color='C6')),\n"
      "                                 ('dark_photon_xenonnt_hp_bracket.csv', 1e3, 1, (0, 2), 'XENONnT (weaker edge)', dict(color='C4')),\n"
      "                                 ('dark_photon_stellar_limits_combined.csv', 1e3, 1, (1, 2), 'stellar (dark photon only)', dict(color='C2', ls='-.'))):\n"
      "    xx, yy = existing(dp + f, sx, sy, cols); axs[0].plot(xx, yy, lw=1, label=lab, **kw)\n"
      "mm = np.geomspace(1.5, 50, 50)\n"
      "axs[0].plot(mm, np.sqrt(24 * np.pi * 6.582e-16 / (3 * mm * 150e9 * 3.156e7)) / np.sqrt(4 * np.pi * core.ALPHA), 'C8:',\n"
      "            label='B$-$L: lifetime > 150 Gyr')\n"
      "for f, lab, kw in (('hvev_r4_alp.csv', 'SuperCDMS HVeV R4', dict(color='C6')), ('xenonnt2025_alp.csv', 'XENONnT 2025', dict(color='C4')),\n"
      "                   ('axionlimits_AxionElectron/XENON_2024_Combined.txt', 'XENON combined', dict(color='C4', ls='--'))):\n"
      "    xx, yy = existing(f); axs[1].plot(xx, yy, lw=1, label=lab, **kw)\n"
      "axs[0].set(xscale='log', yscale='log', xlim=(1.5, 50), ylim=(1e-18, 1e-10), xlabel='m [eV]', ylabel=r'$\\kappa = g_e/e$ (90% CL)')\n"
      "curve(axs[1], PROJ['alp_abs'], x=ev, y=np.sqrt, color='k', lw=1.8, label='1 kg-yr projection')\n"
      "curve(axs[1], DATA['models']['alp'], x=ev, color='C1', label='DAMIC-M 2025 data (this work)')\n"
      "axs[1].axhline(1.6e-13, color='C2', label='red-giant tip, 95% CL (Capozzi & Raffelt 2020)')\n"
      "axs[1].set(xscale='log', yscale='log', xlim=(1.5, 50), ylim=(5e-14, 1e-9), xlabel='m [eV]', ylabel=r'$g_{aee}$ (90% CL)')\n"
      "from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter\n"
      "for a in axs:\n"
      "    a.xaxis.set_major_locator(FixedLocator([2, 5, 10, 20, 50])); a.xaxis.set_major_formatter(FixedFormatter(['2', '5', '10', '20', '50']))\n"
      "    a.xaxis.set_minor_formatter(NullFormatter())\n"
      "    a.legend(fontsize=6, ncol=2, loc='upper center', bbox_to_anchor=(0.5, -0.2))\n"
      "plt.tight_layout(); plt.show()"),
    damicm_md("\n\nFor a line the charge-bin rates are just $R\\,P(n|E=m)$."),
    C("for name, fn, key in (('vector kappa', AB.rate_vector, 'vec'), ('ALP g_aee', AB.rate_pseudoscalar, 'alp')):\n"
      "    m0, u0 = nearest(DATA['models'][key], 16e-6)\n"
      "    m = m0 * 1e6\n"
      "    ul = recast.damicm_limit(fn(m, 1.0) * recast.rk_probs([m])[0])\n"
      "    print(f'{name} at {m:.3g} eV: now {np.sqrt(ul):.3e}   stored {u0:.3e}')"),
]

# ==================================================================================================================== 06 fermionic absorption
NB['05_fermionic_absorption'] = [
    M(r"""# Fermionic absorption: $\chi\,e\to\nu\,e$
*Report: Sec. 7 and App. C.3. Limits are on $\sigma_e=m_\chi^2/(4\pi\Lambda^4)$ and the operator scale $\Lambda$.*

**Motivation.** DM need only outlive the Universe. A fermion $\chi$ can be absorbed by an electron and turn into a neutrino (Dror, Elor
& McGehee 2019-2021). The neutrino takes almost all of the mass, so even keV DM, far too light to be seen in scattering, deposits
eV-keV energies. At $m_\chi\sim1$ keV the leading constraint is that $\chi$ is not overproduced ($\Lambda$ above the weak scale); the decay
$\chi\to\nu3\gamma$ scales as $m_\chi^{13}$ and is irrelevant."""),
    C(SETUP + "\nfrom ldm import fermionic_absorption as FA"),
    M(r"""## Operator and rate
$$\mathcal O_V=\frac1{\Lambda^2}(\bar\chi\gamma^\mu P_R\nu)(\bar e\gamma_\mu e),\qquad \sigma_e\equiv\frac{m_\chi^2}{4\pi\Lambda^4}.$$
The electron side is again the density; the lepton trace averaged over the DM spin gives $|\mathcal M|^2/(2E_\nu2m_\chi)=1/4$. The neutrino
momentum is fixed by the deposit, $q=m_\chi-\omega$, so the halo velocity drops out:
$$\frac{dR}{d\omega}=\frac{\rho_\chi}{m_\chi\rho_T}\,\frac{\sigma_e\,q^4\,\mathrm{Im}[-1/\epsilon(q,\omega)]}{4\pi^2\alpha m_\chi^2},\qquad q=m_\chi-\omega .$$
For free electrons at rest this reduces to $\Gamma=n_e\sigma_e/(1+q/m_e)$, reproduced to 2 %. **In the code**: `FA.dRdomega` evaluates
the loss function along the line $q=m_\chi-\omega$."""),
    C("print(inspect.getsource(FA.dRdomega))"),
    M(r"""## The signal: the plasmon
For free electrons the deposit would be $\omega\simeq m_\chi^2/2m_e$ (2-24 eV for 1.5-5 keV). In silicon the line $q=m_\chi-\omega$ crosses
the plasmon for $m_\chi\lesssim5$ keV and the deposit is pulled to 17-23 eV, 4-6 electrons, where CCD backgrounds are lowest. Above ~6 keV
much of the spectrum is beyond the 50 eV window (limits there conservative)."""),
    C("fig, ax = plt.subplots(figsize=(4.6, 3))\n"
      "for m in (1.5e3, 2.5e3, 5e3):\n"
      "    E, R = FA.spectrum(resp, m)\n"
      "    ax.plot(E, R / R.max(), label=f'{m/1e3:g} keV (free e-: {m**2 / 2 / core.ME:.1f} eV)')\n"
      "ax.axvspan(15, 19, color='0.9', label='plasmon')\n"
      "ax.set(xlabel='E [eV]', ylabel='dR/dE (peak = 1)', xlim=(0, 50)); ax.legend(); plt.show()"),
    *ccd_cells('fabs', 'FAbs', 'lambda m: FA.spectrum(resp, m * 1e6)', 'list(np.geomspace(1.2e-3, 20e-3, 13))',
               'list(np.geomspace(1e-56, 1e-38, 109))', 'sigma_e = m^2/(4 pi Lambda^4) [cm^2]', 0.0025, '[1e-48, 1e-47]',
               note="\n\nThe keV masses (1.2-20 keV) are still distinct at six decimals in MeV (1 eV), so no label rescaling is needed."),
    M(r"""## Limits
Projection $\sigma_e\le(1.7$-$2.8)\times10^{-48}$ cm$^2$ for 1.2-5 keV, i.e. $\Lambda\gtrsim90$-130 GeV at 2-5 keV. DAMIC-M 2025 data:
$(2.8$-$4.4)\times10^{-45}$ (this work). CDEX-10 (Ge, blue; same $\sigma_e$, 90% CL) covers the whole range: the DAMIC-M data are 2x
stronger at 1.2 keV, equal at 2 keV and 7x weaker at 5 keV, so they add little; the projection lies 240-3000x below CDEX-10. PandaX-4T
covers 10-180 keV. Dotted: above it a UV freeze-in population would overproduce the DM (as drawn by CDEX; model dependent), so a signal
at the projected reach needs another production mechanism."""),
    C("fig, axs = plt.subplots(1, 2, figsize=(8.4, 3.2))\n"
      "kev = lambda m: m * 1e3\n"
      "curve(axs[0], PROJ['fabs'], x=kev, color='k', lw=1.8, label='1 kg-yr projection')\n"
      "curve(axs[0], DATA['models']['fabs'], x=kev, color='C1', label='DAMIC-M 2025 data (this work)')\n"
      "xx, yy = existing('cdex10_fabs_vector.csv'); axs[0].plot(xx, yy, 'C0', lw=1, label='CDEX-10 (Ge), 90% CL, same $\\sigma_e$')\n"
      "xx, yy = existing('fabs_overproduction.csv'); axs[0].plot(xx, yy, 'C8:', label='above: overproduced if UV freeze-in')\n"
      "axs[0].set_xlim(1.1, 21)\n"
      "axs[0].set(xscale='log', yscale='log', xlabel=r'$m_\\chi$ [keV]', ylabel=r'$\\sigma_e$ [cm$^2$] (90% CL)'); axs[0].legend(fontsize=6)\n"
      "d = PROJ['fabs']; m = np.array(d['mchi_MeV']) * 1e6; u = np.array([np.nan if v is None else v for v in d['UL']])\n"
      "axs[1].semilogx(m / 1e3, FA.lambda_from_sigma(u, m) / 1e9, 'k', lw=1.8)\n"
      "axs[1].set(xlabel=r'$m_\\chi$ [keV]', ylabel=r'$\\Lambda$ [GeV] (90% CL lower limit)')\n"
      "plt.tight_layout(); plt.show()"),
    damicm_md("\n\nThe rate does not depend on the halo velocities."),
    C("m0, u0 = nearest(DATA['models']['fabs'], 2.5e-3)\n"
      "E, R = FA.spectrum(resp, m0 * 1e6)\n"
      "print(f'{m0*1e3:.3g} keV: now {recast.limit_from_spectrum(E, R):.3e}   stored {u0:.3e} cm^2')"),
]


def write(out, execute=False):
    d = os.path.join(out, 'notebooks')
    os.makedirs(d, exist_ok=True)
    paths = []
    for name, cells in NB.items():
        p = os.path.join(d, name + '.ipynb')
        nbf.write(nb(cells), p)
        paths.append(p)
    if execute:
        env = {k: v for k, v in os.environ.items() if k not in ('PYTHONPATH', 'CCDARKSENS_ROOT', 'CCD')}
        env['OMP_NUM_THREADS'] = '2'
        for p in paths:
            print('executing', os.path.basename(p), flush=True)
            subprocess.run([sys.executable, '-m', 'jupyter', 'nbconvert', '--to', 'notebook', '--execute', '--inplace',
                            '--ExecutePreprocessor.timeout=3600', p], check=True, env=env, cwd=d)
    return paths


if __name__ == '__main__':
    write(sys.argv[1], '--exec' in sys.argv)
