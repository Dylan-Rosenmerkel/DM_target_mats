# Inelastic dark matter (iDM) with electron recoils: literature notes

Scope: light (sub-GeV) inelastic / pseudo-Dirac DM coupled to a dark photon, and its electron-recoil signals, with an
eye to Si Skipper-CCDs (SENSEI, DAMIC-M, Oscura). Compiled 2026-12-06 from primary sources: arXiv PDFs read with
`pdftotext`, and TeX source for Knapen et al. and DarkELF. Equation numbers refer to the arXiv version that was read
(the version is noted where it matters).

**Legend.** [V] means the equation was copied from the paper text. [V*] means it was copied, but the PDF text
extraction garbled a symbol, so the symbol was restored by consistency with other papers (the note says which).
[D] means derived here and not found in the literature. [U] means unverified.

**Sign convention used in these notes (the papers differ).** Let $\delta \equiv m_{\rm out}-m_{\rm in}$ be the mass of
the outgoing DM state minus the incoming one. Then $\delta>0$ is endothermic (upscatter $\chi_1\to\chi_2$) and
$\delta<0$ is exothermic (downscatter $\chi_2\to\chi_1$). Gu–Wu–Zhu (2203.06664), He et al. and Voronchikhin–Kirpichnikov
use the same convention. Baryakhtar et al. (2006.13918), Harigaya et al. (2006.11938), Bramante–Song (2006.14089) and
Emken et al. (2112.06930) write formulas for downscattering with $\delta>0$ denoting the splitting. In their formulas,
replace $\delta\to-\delta$ to convert to the convention here. $\omega$ (also written $E_e$ or $\Delta E_e$) is the energy
given to the electronic system, $q$ (or $k$) is the momentum transfer, and $m_\chi$ is the DM mass.

---

## 1. Model: pseudo-Dirac fermion (and scalar) iDM with a dark photon

### 1.1 Origins
- **Tucker-Smith & Weiner 2001** (hep-ph/0101138, PRD 64, 043502) introduced iDM. Two states $\chi_\mp$ are split by
  $\delta$ and $\chi_-$ can only scatter by transitioning to $\chi_+$. For a target of mass $m_N$ the kinematic condition is
  $\delta<\beta^2 m_\chi m_N/[2(m_\chi+m_N)]$ (their Eq. 1) [V]. The minimum speed is
  $x_{\min}=v_{\min}/v_0=\frac{1}{v_0}\sqrt{\frac{1}{2m_N E_R}}\left(\frac{m_N E_R}{\mu}+\delta\right)$ (their Eq. 7) [V].
  Their Sec. 4 notes that iDM can come from a complex scalar split into two nearly degenerate real scalars, or from a
  Dirac fermion split into two Majorana fermions. They give a sneutrino example, so scalar iDM is part of the original
  proposal.
- **Graham, Harnik, Rajendran, Saraswat 2010, "Exothermic Dark Matter"** (1004.0937, PRD 82, 063512) was the first
  dedicated treatment of downscattering, for nuclear recoils. Its operators (Eq. 1) are
  $\bar\chi_1\chi_2\bar q q/\Lambda^2$ for fermions and $(\phi_1\partial_\mu\phi_2-\phi_2\partial_\mu\phi_1)\bar q\gamma^\mu q/\Lambda^2$
  for scalars. The downscatter cross section is
  $\sigma_n=\frac{C\mu_n^2}{16\pi\Lambda^4}\sqrt{1+\frac{2\delta}{\mu_n v^2}}$ (Eq. 2, here $\delta>0$ is the released
  energy), with $C=4$ for fermions and $C=8$ for scalars [V]. Two statements from Sec. II are worth keeping. First,
  "exothermic low-energy scattering rates are independent of velocity for kinetic energies less than the mass
  splitting", because $\sigma\propto 1/v$. Second, the spectrum peaks at $E_R=\delta\, m_\chi/m_N$, the zero-velocity
  point, and its width scales with the DM kinetic energy. So the modulation is about 1% of the rate, and it changes
  sign across the peak.
- **Feldstein, Graham, Rajendran 2010, "Luminous Dark Matter"** (1008.1988, PRD 82, 075019). The two states are
  connected by a magnetic dipole, $\mathcal L_M=\frac{i}{4\Lambda}\bar\chi_g\sigma^{\mu\nu}\chi_e F_{\mu\nu}+{\rm h.c.}$
  (Eq. 1) [V]. GeV DM upscatters in the Earth (by about 3.3 keV for DAMA) and decays inside the detector via
  $\chi_e\to\chi_g\gamma$. The rate is $\Gamma=\delta^3/(\pi\Lambda^2)$ (Eq. 7) [V]. The signal is a monoenergetic line
  at $\omega=\delta$. It depends only on detector volume, not on detector composition. This is the "photon-line"
  limit of iDM: the deposited energy is fixed at $\delta$ whatever the target.

### 1.2 Light (sub-GeV) pseudo-Dirac iDM: Lagrangian and spectrum
- **Izaguirre, Krnjaic, Schuster, Toro 2014** (1403.6826, PRD 90, 014052) and **2015** (1505.00011, PRL 115, 251301)
  introduced light pseudo-Dirac iDM as an accelerator benchmark. They also introduced the variable
  $y=\epsilon^2\alpha_D(m_\chi/m_{A'})^4$ that defines the thermal target.
- **Izaguirre, Kahn, Krnjaic, Moschella 2017** (1703.06881, PRD 96, 055007) is the canonical model statement [V]:
  - UV Lagrangian (Eq. 3): $\mathcal L=i\bar\psi\slashed D\psi+M\bar\psi\psi+\lambda\phi\,\overline{\psi^c}\psi+{\rm h.c.}$.
    Here the vev of the dark Higgs $\phi$, $v_D$, gives $m_{A'}\sim g_Dv_D$ and a Majorana mass $\sim\lambda v_D$.
  - Mass-basis coupling (Eq. 4): $\mathcal L\supset g_D A'_\mu\,\bar\chi_2\gamma^\mu\chi_1+{\rm h.c.}$, purely off-diagonal,
    with $\Delta\equiv m_2-m_1$. A diagonal coupling of size $(\delta_M/M_D)\,\chi_i\slashed A'\chi_i$ appears if the two
    Majorana masses differ (footnote 5). This "parity-violating" piece is neglected in their analysis.
  - Kinetic mixing (Eq. 5): $\frac{\epsilon}{2\cos\theta_W}F'_{\mu\nu}B^{\mu\nu}$, which gives
    $eA_\mu J^\mu_{\rm EM}\to e(A_\mu+\epsilon A'_\mu)J^\mu_{\rm EM}$ (Eq. 6).
  - Thermal-target variable (Eqs. 7–8): in the nonrelativistic limit,
    $\sigma v\propto\epsilon^2\alpha_D m_1^2/m_{A'}^4=y/m_1^2$ with $y\equiv\epsilon^2\alpha_D(m_1/m_{A'})^4$. The relic
    curve $y(m_1)$ is independent of how $y$ splits into couplings and mass ratios, as long as $m_{A'}>m_1+m_2$ and
    away from the resonance. The benchmarks are $\alpha_D=0.1$ and $m_1/m_{A'}=1/3$ (some papers use $\alpha_D=0.5$).
  - Relic regime. The direct-coannihilation regime is $m_{A'}>m_{1,2}$, with $\chi_1\chi_2\to A'^*\to f\bar f$. In it,
    $\langle\sigma v\rangle\gg3\times10^{-26}\,{\rm cm^3/s}$ is needed, because $\chi_2$ is Boltzmann suppressed at
    freeze-out. The required rate grows sharply with $\Delta$. The CMB bound is evaded because $\chi_2$ is gone by
    recombination. The secluded regime ($m_\chi>m_{A'}$) is s-wave and CMB-excluded below about 10 GeV.
  - $\chi_2$ decay width, Eq. (20) [V*] (the $\epsilon^2$ was restored from Berlin–Kling Eq. 13 and the niDM Eq. 3.3):
    $\Gamma_{\chi_2}\simeq\frac{4\epsilon^2\alpha\alpha_D\Delta^5}{15\pi m_{A'}^4}$, valid for
    $m_{A'}\gg m_1\gg m_e$ and $\Delta>2m_e$.
- **Berlin & Kling 2018** (1810.01879, PRD 99, 015021) [V]:
  - Eq. 4: $-\mathcal L\supset m_D\eta\xi+\frac12(\delta_\eta\eta^2+\delta_\xi\xi^2)+{\rm h.c.}$, with $\delta_{\eta,\xi}\ll m_D$
    being technically natural. Their mass splitting is fractional, $\Delta=(m_2-m_1)/m_1$.
  - Eq. 10: $\langle\sigma v\rangle\sim\mathcal O(10^2)\,\frac{\alpha_D\alpha_{em}\epsilon^2m_1^2}{m_{A'}^4}\,e^{-\Delta x}$
    with $x=m_1/T$. The exponential is the $\chi_2$ Boltzmann factor in coannihilation.
  - Eq. 12: $\Gamma(A'\to\chi_1\chi_2)\simeq\alpha_Dm_{A'}/3$.
  - Eq. 13: $\Gamma(\chi_2\to\chi_1\ell^+\ell^-)\simeq\frac{4\epsilon^2\alpha_{em}\alpha_D\Delta^5m_1^5}{15\pi m_{A'}^4}$. This
    is the same as Eq. (20) of 1703.06881 with $\Delta m_1=\delta$.
- **Izaguirre, Krnjaic, Shuve 2016** (1508.03050, PRD 93, 063523): searches at the LHC, BaBar and Belle II for iDM with
  dark-photon or magnetic-dipole couplings, at fractional splittings $\gtrsim$ 1%. Their App. A notes
  $\Gamma_{\rm DM^*}\sim\Delta^5/m_{A'}^4$ for the vector case and $\Gamma\sim\mu_\gamma^2\Delta^3$ for the dipole case
  (dimension 5).
- **Duerr, Ferber, Hearty, Kahlhoefer, Schmidt-Hoberg, Tunney 2020** (1911.03176, JHEP 02 (2020) 039): Belle II
  displaced-vertex plus single-photon signature, recasts of BaBar and Belle II monophoton searches, and a detailed relic
  target for iDM.
- **Duerr et al. 2021** (2012.08595) [U journal]: the dark Higgs $h'$ that generates the splitting gives extra
  displaced $h'$ signatures at Belle II.
- **Baryakhtar, Berlin, Liu, Weiner 2020** (2006.13918; v2 read; journal reference not on arXiv [U]), Eq. (2.1):
  $\mathcal L\supset\frac{\epsilon}{2}F_{\mu\nu}F'^{\mu\nu}+ie_DA'_\mu\bar\chi^*\gamma^\mu\chi+\frac{1}{\Lambda_d}\bar\chi^*\sigma^{\mu\nu}\chi F_{\mu\nu}$
  [V*] (the $\epsilon$ was lost in extraction; the text says "kinetically mixed"). The vector and dipole couplings are
  both off-diagonal. The dipole decay rate is
  $\tau^{-1}\sim\pi\delta^3/\Lambda_d^2\sim{\rm sec}^{-1}\times(\delta/{\rm keV})^3({\rm TeV}/\Lambda_d)^2$ (Eq. 2.2) [V].
  They argue that $\delta\sim(\alpha/4\pi)\times\mathcal O({\rm MeV})\sim$ keV is a natural size, because the
  splitting breaks a symmetry.
- **Variants.**
  - **Inelastic Dirac DM (i2DM)**, Filimonova, Junius, Lopez Honorez, Westhoff (2201.08409, JHEP 06 (2022) 048): two
    Dirac fermions; freeze-out by coscattering or conversion.
  - **Not-so-inelastic DM**, Garcia, Kahlhoefer, Ovchynnikov, Schwetz (2405.08081, v2 Feb 2025) [U journal]: drops the
    left–right symmetry, so diagonal Majorana couplings appear. Eqs. 3.2–3.3 [V]:
    $\Gamma(\chi^*\to\chi f\bar f)\approx N_cQ_f^2\frac{\alpha_{\rm dec}}{240\pi^3}\Delta_m^5m_\chi$ with
    $\alpha_{\rm dec}=64\pi^2\epsilon^2\alpha\alpha'_{\rm inel}m_\chi^4/m_{A'}^4$. Substituting gives exactly
    $\frac{4}{15\pi}\epsilon^2\alpha\alpha_D\delta^5/m_{A'}^4$ per unit-charge lepton, so it agrees with Berlin–Kling.
  - **Parity-violating iDM**, Garcia, Herrero-García, Jones-Pérez, Silva-Malpartida (2512.14828): see Sec. 1.4.
  - **Resonant pseudo-Dirac**, Brahma, Heeba, Schutz (2308.01960) [U journal]: see Sec. 1.4.

### 1.3 Scalar iDM
- **Harigaya, Nakai, Suzuki 2020** (2006.11938, v3) [U journal; PLB 809 (2020) 135729 from memory]. They use a
  complex scalar $\phi$ with a $\phi\to-\phi$ symmetry and potential
  $V(\phi)=m^2|\phi|^2+\Delta^2(\phi^2+\phi^{*2})$ (Eq. 1). This gives $m_{1,2}\simeq m\mp\Delta^2/m$ and
  $\delta\simeq2\Delta^2/m$ (Eq. 2). The interaction (Eq. 3) is
  $\mathcal L=g_DA'_\mu(\chi_1\partial^\mu\chi_2-\chi_2\partial^\mu\chi_1)+\epsilon eA'_\mu J^\mu_{\rm EM}$ [V]. The relic
  abundance comes from **p-wave** annihilation $\phi\phi^*\to A'^*\to f\bar f$, which avoids the CMB bound (Eq. 12):
  $\sigma v\simeq\frac{\epsilon^2q_f^2e^2g_D^2}{6\pi}\frac{m^2}{m_{A'}^4}v^2\frac{1}{(1-4m^2/m_{A'}^2)^2}$ [V].
  Their downscattering rate for $\chi_1\chi_1\leftrightarrow\chi_2\chi_2$ is
  $\sigma v=\frac{g_D^4m}{\pi m_{A'}^4}\sqrt{2m\delta}$ (Eq. 14) [V].
- **He, Wang, Zheng**: 2007.04963 (EFT approach, JCAP 01 (2021) 042); 2012.05891 (anomaly-free $U(1)_X$ with scalar
  or fermion iDM, PRD 104, 115033); 2403.03128 (Phys. Dark Univ. 46 (2024) 101670; scalar or pseudo-Dirac, seesaw
  splitting). In the minimal model of 2403.03128, the $X'\to X\nu\bar\nu$ width (Eq. 5.10) is
  $\Gamma=\frac{g_X^2\epsilon^2e^2\Delta m^9}{1260\pi^3M_Z^4\cos^4\theta_Wm_{A'}^4}\approx(4\times10^{34}\,{\rm yr})^{-1}(\Lambda/100\,{\rm GeV})^{-4}(\Delta m/10\,{\rm keV})^9$
  [V]. It is suppressed by $\Delta m^4/M_Z^4$, so $X'$ is cosmologically stable and $\rho_X=\rho_{X'}=\rho_{\rm DM}/2$.
- Izaguirre et al. 2017, footnote 6: a scalar annihilating through an s-channel vector is p-wave, so the CMB bound can
  be evaded.
- **Voronchikhin & Kirpichnikov 2026** (2604.06929, v3): inelastic Dirac DM with a leptophilic **scalar** mediator
  (p-wave annihilation). Endothermic and exothermic electron-scattering limits from XENON1T, PandaX-4T and LZ, for
  sub-MeV splittings.

### 1.4 Cosmological excited-state fraction $f_2$ (written $f_*$ or $f$)
Definitions: $f_*\equiv n_{\chi^*}/(n_\chi+n_{\chi^*})$. Baryakhtar et al. Eq. 3.4 and 2512.14828 Eq. 3.1 use this, with
$0\le f\le1/2$.

Sequence of events (Baryakhtar et al., Sec. 3.1):
1. **Chemical decoupling from the SM.** $\chi\chi^*\to A'^*\to f\bar f$ freezes out and fixes $n_\chi+n_{\chi^*}$. The
   thermal target is $y\sim10^{-10}(m_\chi/100\,{\rm MeV})^2$ (Eq. 3.1) [V].
2. **Interconversion.** $\chi^*e\leftrightarrow\chi e$ (which also enforces kinetic equilibrium) and
   $\chi^*\chi^*\leftrightarrow\chi\chi$ (independent of $\epsilon$) keep $n_{\chi^*}/n_\chi\sim e^{-\delta/T_\chi}$.
   - Eq. 3.2: $\Gamma_{\chi e}\simeq\frac{360\zeta(5)}{\pi}\frac{\epsilon^2\alpha\alpha_D}{m_{A'}^4}T^5$, for
     $m_e\ll T\ll m_{A'}$.
   - Below kinetic decoupling (typically $T_{\rm kin}\sim m_e$), the DM cools as $T_\chi\sim T^2/T_{\rm kin}$.
   - Eq. 3.3: $\Gamma_{\chi^*\chi}\simeq e^{-\delta/T_\chi}n_\chi\frac{2^{5/2}\pi\alpha_D^2m_\chi^{3/2}}{m_{A'}^4}\max(T_\chi,\frac{2}{\pi}\delta)^{1/2}$ [V].
3. **Freeze-out of the ratio.** Eq. 3.4: $f_*\simeq e^{-\delta/T_{\chi,\rm chem}}$, with
   $T_{\chi,\rm chem}\sim\min(T_{\rm kin},T_{\chi\chi^*})$ [V]. Eq. 3.5, for $m_\chi\sim$ MeV:
   $f_*\sim{\rm few}\times10^{-4}\left(\frac{m_\chi}{100\,\rm MeV}\right)^{7/2}\left(\frac{\alpha_D}{0.5}\right)^{-2}\left(\frac{\delta}{\rm keV}\right)^{-1}\left(\frac{T_{\chi,\rm chem}}{\delta}\right)^{-1/2}\left(\frac{m_{A'}/m_\chi}{3}\right)^4$
   [V*] (the exponents were read off the layout text). Consequences:
   - $f_*\ll1$ for sub-GeV masses. $f_*\to\mathcal O(1)$ for $m_\chi\gtrsim$ few GeV.
   - Larger $\alpha_D$ means smaller $f_*$.
   - If $\chi$ is a subcomponent, the signal grows, since $f_*f_\chi\alpha_D^2\propto1/(\alpha_D^2f_\chi)$ (end of
     Sec. 3.3).
   - Their Fig. 1 maps $f_*$ for $\delta=3$ and 100 keV with $m_{A'}=3m_\chi$; values range from $10^{-9}$ to $10^{-1}$.
4. **Bramante & Song 2020** (2006.14089, PRL 125, 161805) reach the opposite conclusion in the **secluded** regime
   ($M_V<M_\chi$, $\alpha_D\sim4\times10^{-5}$, Eq. 5). There, interconversion stops at $T_{\rm co}\gg\delta$, with
   $T_{\rm co}\sim\frac{M_V^4}{\alpha_D^2M_\chi^{1/2}T_{\rm de}^{1/2}\,{\rm eV}\,M_{\rm Pl}}$ (Eq. 7) [V], so
   $n_2\simeq n_1$ ($f_*\simeq1/2$). The secluded regime needs $V$ to decay mostly invisibly to avoid the CMB bound.
5. **Thermal-equilibrium form of $f$** (2512.14828, App. B, Eq. B.18): $f=\xi/(1+\xi)$ with
   $\xi=(1+\delta/m_\chi)^{3/2}e^{-\delta/T}$ [V].
6. **Full Boltzmann treatment.** 2512.14828 Eqs. 3.9–3.10 [V]:
   $\dot f=-\Gamma_{\chi^*e^\pm\to\chi e^\pm}f+\Gamma_{\chi e^\pm\to\chi^*e^\pm}(1-f)-\Gamma_{\chi^*\chi^*\to\chi\chi}f^2+\Gamma_{\chi\chi\to\chi^*\chi^*}(1-f)^2+\dots$
   The terms in $\dot f$ that are written out are the electron/positron up- and downscatters and the
   $\chi^*\chi^*\leftrightarrow\chi\chi$ conversions. The further terms $\chi^*\chi\leftrightarrow\chi\chi$ and
   $\chi^*\chi^*\leftrightarrow\chi^*\chi$ appear only when parity is violated (a diagonal coupling). Rates are
   $\Gamma_{ie\to ke}=\langle\sigma v\rangle n_e$ with $n_e=g_e\frac{m_e^2T}{2\pi^2}K_2(m_e/T)$ and $g_e=4$ (Eqs. 3.11–3.12).
   This Boltzmann treatment matters because $f_0$ (the present-day value) can be as small as about $10^{-11}$. Parity
   violation further depletes $f$, which reopens parameter space (Fig. 5).
7. **Resonant regime** (Brahma, Heeba, Schutz, 2308.01960, abstract) [V]. For $m_{A'}\simeq2m_\chi$ (within about
   10%), the required couplings are small. DM kinetically decouples before freeze-out, so the excited state is
   **not** thermally depopulated, yet the CMB bound is still satisfied for any splitting. In this regime an
   $\mathcal O(1)$ value of $f_2$ is possible for sub-GeV thermal iDM, which is the case most favourable to exothermic
   electron-recoil searches.

### 1.5 $\chi_2$ lifetime versus $\delta$ (vector portal, no dipole)
| regime | dominant channel | width | source |
|---|---|---|---|
| $\delta>2m_e$ | $\chi_2\to\chi_1e^+e^-$ | $\frac{4\epsilon^2\alpha\alpha_D\delta^5}{15\pi m_{A'}^4}$ | 1703.06881 Eq. 20; 1810.01879 Eq. 13; 2405.08081 Eq. 3.3 [V] |
| $\delta<2m_e$ | $\chi_2\to\chi_1\nu\bar\nu$ (via $A'$–$Z$ mixing) | $\frac{4\epsilon^2\sin^2\theta_W G_F^2\delta^9\alpha_D}{315\pi^3\alpha}\cdot\frac{(\ldots)}{M_V^4}$ | Bramante–Song Eq. 8, quoting Batell–Pospelov–Ritz [V*]: the prefactor was partly garbled; the scaling $\propto\epsilon^2\alpha_DG_F^2\delta^9$ is reliable |
| $\delta<2m_e$, minimal $U(1)_X$ | $X'\to X\nu\bar\nu$ | $\propto g_X^2\epsilon^2e^2\Delta m^9/(M_Z^4m_{A'}^4)$ | He–Wang–Zheng 2403.03128 Eq. 5.10 [V] |
| $\delta<2m_e$ | $\chi_2\to\chi_1+3\gamma$ | $\Gamma\propto(\delta/{\rm MeV})^{13}$, loop (Euler–Heisenberg) | Bramante–Song text, citing Batell et al. [U coefficient] |
| dipole present | $\chi_2\to\chi_1\gamma$ | $\delta^3/(\pi\Lambda^2)$ ($\mu=1/\Lambda$ normalization) | Feldstein et al. Eq. 7; Baryakhtar et al. Eq. 2.2 [V] |

Practical summary. For $\delta\lesssim$ keV–MeV with no dipole, $\chi_2$ outlives the Universe: Baryakhtar et al. say
the $3\gamma$ and $2\nu$ lifetimes are "cosmologically stable", and Bramante–Song say the decay is suppressed by
$10^{23}$ at $\delta\sim3$ keV. A primordial $f_2$ therefore survives to today unless a dipole or another decay mode
exists. If one does, local sources take over: solar upscattering (requires $\tau\gtrsim{\rm AU}/v\sim10^5$ s) or
Earth upscattering ($\tau\gtrsim r_\oplus/v\sim100$ s), per Baryakhtar et al. Sec. 2. For eV-scale $\delta$ (the CCD
case), all decay widths are negligible ($\delta^5$, $\delta^9$ and $\delta^{13}$ suppression), but a primordial $f_2$
at small $\delta$ is also hard to deplete. With $\delta\ll T_{\chi,\rm chem}$, Eq. 3.4 gives $f_*\to1/2$ [D]
(inference from Eq. 3.4).

Related: **Krnjaic, McKeen, Mizuta, Mohlabeng, Morrissey et al. 2025** (2509.19428): freeze-in iDM with
$\delta<2m_e$; the decays $\chi_2\to\chi_1+$photons give galactic-centre X-ray limits.
**Mohlabeng 2019** (1902.05075, PRD 99, 115001): iDM with a semi-visible dark photon in the context of muon $g-2$.
**Mongillo et al. 2023** (2302.05414): iDM and i2DM at NA64. These are the Mohlabeng-related iDM papers found; no
dedicated Mohlabeng iDM electron-recoil paper was found [U].

---

## 2. Electron-recoil kinematics and rate formulas for inelastic scattering

### 2.1 Energy conservation and $v_{\min}$
- **Gu, Wu, Zhu 2022** (2203.06664, PRD 106, 075004), in the convention here [V]:
  - Eq. 7: $\frac12m_\chi v^2=\frac{|m_\chi\vec v-\vec q|^2}{2m_\chi}+\delta+\Delta E_e$, which reduces to
    $\frac{q^2}{2m_\chi}-\vec q\cdot\vec v+\delta+\Delta E_e=0$ (Eq. 8).
  - Eq. 11: $v_{\min}=\frac{\Delta E_e+\delta}{q}+\frac{q}{2m_\chi}$.
  - Eqs. 9–10: the $q$ range at fixed $v$ is $q_{\max}=m_\chi v\big(1+\sqrt{1-2(\delta+\Delta E_e)/(m_\chi v^2)}\big)$.
    For $\delta+\Delta E_e>0$, $q_{\min}=m_\chi v\big(1-\sqrt{\cdots}\big)$. For $\delta+\Delta E_e<0$,
    $q_{\min}=m_\chi v\big(-1+\sqrt{\cdots}\big)$.
- **Voronchikhin & Kirpichnikov** (2604.06929), Eqs. 7, 8, 10 [V]:
  - $q_\pm(v)=\big|m_\chi v_\chi\pm\sqrt{m_\chi^2v_\chi^2-2m_\chi(E_d+\delta)}\big|$.
  - $v_{\min}(q)\simeq\big|\frac{E_d+\delta}{q}+\frac{q}{2m_\chi}\big|$, using the **absolute value**, which is needed
    when $E_d+\delta<0$.
  - "The lower limit of the dark-matter velocity reaches zero only in the exothermic case with $|\delta|>E_d$."
  - $v_\chi^{\max}=v_{\rm esc}+v_E\simeq2.58\times10^{-3}$, so upscattering needs $\Delta=\delta/m_\chi\lesssim10^{-6}$.
- **He, Wang, Zheng** (2403.03128, Sec. 3): $v_{\min}=|q^2+2m_X(E_R-\Delta m)|/(2q\,m_X)$ [V]. This is the same formula
  with $\delta=-\Delta m$.
- **Emken, Frerick, Heeba, Kahlhoefer 2022** (2112.06930) [U journal]:
  - Eq. 3 (nuclear recoils): $v_{\min}=\frac{1}{\sqrt{2E_{nr}m_N}}\left(\frac{m_NE_{nr}}{\mu_N}\pm\delta\right)$, with $+$ for up
    and $-$ for down.
  - Eq. 5 (electrons): $\frac12m_\chi v^2-E_b=\frac12m_\chi v'^2+E_{er}\pm\delta$.
  - Eq. 6: $v_{\min}=\frac{\Delta E_e-\delta}{q}+\frac{q}{2m_\chi}$ (downscatter, $\delta>0$), with
    $\Delta E_e=E_b+E_{er}$.
  - Eqs. 7–8: $q_{\min}={\rm sign}(\Delta E_e-\delta)\,m_\chi v_{\max}\big(1-\sqrt{1-2(\Delta E_e-\delta)/(m_\chi v_{\max}^2)}\big)$
    and $q_{\max}=m_\chi v_{\max}\big(1+\sqrt{\cdots}\big)$ [V].
- **Baryakhtar et al.** (2006.13918) [V]:
  - Eq. 2.6 (downscatter, $\delta>0$): $E_R=\vec q\cdot\vec v_\chi-\frac{q^2}{2m_\chi}+\delta$.
  - Eq. 2.7: $v_{\min}=\frac{E_R-\delta}{q}+\frac{q}{2m_\chi}$.
  - For free electrons at rest ($q=\sqrt{2m_eE_R}$), the peak is at $v_{\min}=0$: $E_R^{\rm peak}\approx\mu\delta/m_e$
    (Eq. 2.8).
  - The fractional width is $\Delta E_R/E_R\sim v_0\sqrt{m_e/\delta}\sim3\%\,({\rm keV}/E_R)^{1/2}$ (Eq. 2.9).
  - Binding energy is handled by $\delta\to\delta-E_b$.
  - Cross section, Eqs. 2.3 and 2.5: $\sigma_{el}=\frac{16\pi\alpha\epsilon^2\alpha_D\mu^2}{m_{A'}^4}=\frac{16\pi\alpha\mu^2y}{m_\chi^4}$
    and $\sigma_{inel}=\sigma_{el}\sqrt{1\pm2\delta/(\mu v^2)}$, with $+$ for exothermic [V*] (the $\epsilon^2$ was lost
    in extraction; the second equality fixes it).
- **Harigaya et al.** (2006.11938) [V]:
  - Eq. 6: $\frac{q^2}{2m_2}-vq\cos\theta=\delta-E_R$, where $\delta>0$ is the released energy.
  - Eq. 7, for $E_R\ge\delta$: $q_\pm=m_2v\pm\sqrt{m_2^2v^2-2m_2(E_R-\delta)}$.
  - Eq. 8, for $E_R\le\delta$: $q_\pm=\pm m_2v+\sqrt{m_2^2v^2-2m_2(E_R-\delta)}$. This branch "is possible only for
    inelastic down-scattering", and $q_-\to0$ as $E_R\to\delta$.
- **Bramante & Song** (2006.14089) [V]:
  - Eq. 11: $q_{\min,\max}=|k\mp\sqrt{k^2+2M_\chi(\delta-E_R)}|$, with $k=M_\chi v$.
  - Eq. 12: $v_{\min}^2=\max\left[\frac{2}{M_\chi}(E_R-\delta),0\right]$.

**General results** [D] (they follow from the formulas above):
- Minimizing $v_{\min}$ over $q$ (for $\omega+\delta>0$) gives $v_{\min}^{\rm abs}=\sqrt{2(\omega+\delta)/m_\chi}$ at
  $q_*=\sqrt{2m_\chi(\omega+\delta)}$.
- **Endothermic.** A signal at $\omega\ge E_{\rm gap}$ requires $m_\chi\ge2(\omega+\delta)/v_{\max}^2$. With
  $v_{\max}\approx2.6\times10^{-3}$, this is $m_\chi\gtrsim3\times10^5(\omega+\delta)$; for example $m_\chi\gtrsim0.36$
  MeV at $\omega=1.2$ eV and $\delta=0$, rising by 0.3 MeV per eV of $\delta$.
- **Exothermic.** For $|\delta|\ge\omega$, $v_{\min}=0$ at $q=\sqrt{2m_\chi(|\delta|-\omega)}$, so there is **no
  minimum DM mass**. This is the same statement Gu et al. make: a downscatter with $\delta\sim-5$ eV excludes masses
  down to 0.1 MeV.

### 2.2 Rate formulas
- **Semiconductors, QEdark form.** Essig, Fernandez-Serra, Mardon, Soto, Volansky, Yu 2016 (1509.01598;
  JHEP 05 (2016) 046 [U journal]), Eq. 3.13 [V]:
  $\frac{dR_{\rm crystal}}{d\ln E_e}=\frac{\rho_\chi}{m_\chi}N_{\rm cell}\bar\sigma_e\alpha\frac{m_e^2}{\mu_{\chi e}^2}\int d\ln q\,\frac{E_e}{q}\,\eta\big(v_{\min}(q,E_e)\big)F_{DM}(q)^2|f_{\rm crystal}(q,E_e)|^2$,
  with $v_{\min}=E_e/q+q/(2m_\chi)$ (Eq. 3.12).
  **Inelastic version** (Gu et al. Eqs. 15–16): the same expression, with $v_{\min}\to(\Delta E_e+\delta)/q+q/(2m_\chi)$
  inside $\eta(q,\Delta E_e)=\int d^3v\,\frac{B(\vec v)}{v}\Theta(v-v_{\min})$. They implemented this by changing the
  kinematics in QEdark. Their Eq. 16 is written as
  $\frac{dR_c}{dE_e}=\frac{\rho_\chi}{m_\chi}\frac{1}{m_T}\bar\sigma_e\alpha\frac{m_e^2}{\mu^2}\int dq\,F_{DM}^2|f_c|^2\eta$
  [V*]: a $q$-power was lost in extraction, and by consistency with 1509.01598 the integrand should be
  $dq/q^2$ [U]. $\bar\sigma_e$ is given in Eq. 5 as $\bar\sigma_e=\frac{16\pi\mu^2\alpha\epsilon^2\alpha_D}{(m_{A'}^2+\alpha^2m_e^2)^2}$,
  and $F_{DM}=\frac{m_{A'}^2+\alpha^2m_e^2}{m_{A'}^2+q^2}$ (Eq. 6) [V*] ($\epsilon^2$ and $\mu^2$ were restored).
  Ionization model (Eq. 21): $N_e=1+\lfloor(\Delta E_e-E_{\rm gap})/\varepsilon\rfloor$ with $E_{\rm gap}=1.2$ eV and
  $\varepsilon=3.8$ eV.
- **Atoms (Xe), ionization form factor.** Emken et al. Eq. 9 [V]:
  $\frac{dR_{\rm ion}}{dE_{er}}=\frac{\rho}{m_\chi}\frac{\sigma_e}{8E_{er}\mu_e^2}\sum_{nl}\int_{q_{\min}}^{q_{\max}}q\,dq\,|f_{nl\to E_{er}}(q)|^2\int_{v>v_{\min}}d^3v\frac{f^*(v)}{v}$,
  where $f^*$ is the velocity distribution of the excited states, normalized to $\rho^*$.
  PandaX-4T analysis (Wang, Yun, He, Meng 2025, 2508.13062), Eq. 1b [V]:
  $\frac{dR_{\rm DM-e}}{dE_{ER}}\simeq\frac{\rho_{\rm DM}f_{X'}\sigma_e}{m_X8m_e^2}\int d^3v\frac{f(\vec v+\vec v_e)}{v}\sum_{n\ell}\int dq\,q|f_{n\ell}(E_{ER},q)|^2$,
  with $\sigma_{Xe}=\frac{4\alpha g_X^2\epsilon^2m_e^2}{(m_{A'}^2+q^2)^2}$ (Eq. 2b).
- **Harigaya et al.** (Eqs. 4–5, 9–10) [V]:
  $\frac{d\sigma v}{dE_R}=\frac{\sigma_e}{2m_e v}\int_{q_-}^{q_+}a_0^2q\,dq\,K(E_R,q)$ and
  $\sigma_e=\frac{16\pi\epsilon^2\alpha\alpha_Dm_e^2}{m_{A'}^4}$. The key point is that $K_{\rm int}(E_R)$ peaks at
  $E_R\simeq\delta$, because $q_-\to0$ there and the atomic form factor, which peaks at $q\sim1/r_{\rm orbital}$
  (about keV), is fully accessible. The rate is about $10^6$ times the elastic rate per keV bin (their text after
  Eq. 11).
- **Bramante & Song** Eq. 13 [V]: $\frac{d\langle\sigma v\rangle}{dE_R}=\frac{\sigma_e}{2m_e}\int_{v_{\min}}^{v_{\max}}\frac{dv}{v}f(v)\int_{q_{\min}}^{q_{\max}}a_0^2q\,dq\,K(E_R,q)$.
- **Free-electron approximation** (Baryakhtar et al., $\delta\ll m_\chi\ll m_{A'}$) [V]:
  - Eq. 3.8: $\frac{d\sigma}{dE_R}\simeq\frac{8\pi\alpha\epsilon^2\alpha_Dm_e}{m_{A'}^4v^2}$.
  - Eq. 3.9: $R=\frac{N_AZ_{\rm free}f_*\rho_\chi}{A\,g\,m_\chi}\frac{8\pi\alpha\epsilon^2\alpha_Dm_e}{m_{A'}^4}\int\eta(E_R)dE_R\int_{v_{\min}}\frac{f(v)}{v}dv$,
    with $v_{\min}\simeq|m_eE_R-\mu\delta|/(\mu\sqrt{2m_eE_R})$.
  - Eq. 3.10: $\int dE_R\int\frac{f}{v}dv\simeq(2\mu)^{3/2}\delta^{1/2}/m_e$.
  - Eq. 3.11: $R\sim10^6\,({\rm t\,yr})^{-1}f_*(\delta/{\rm keV})^{1/2}(y/10^{-10})(m_\chi/100\,{\rm MeV})^{-5}$.
  - 2512.14828 Eq. 4.8 [V] restates this as
    $R_{\rm exo}\approx8\times10^5\,({\rm t\,y})^{-1}f\,\alpha'_{\rm inel}(\delta/{\rm keV})^{1/2}(\epsilon/10^{-5})^2(m_\chi/m_{A'})^4(100\,{\rm MeV}/m_\chi)^5$.
- **Lee, Lisanti, Mishra-Sharma, Safdi 2015** (1508.07361, PRD 92, 083517) has **no** mass-splitting section. Its
  "inelastic" refers to the electron excitation only (checked by text search). It is still the reference for
  modulation in electron scattering.

---

## 3. The exothermic signal in a semiconductor: line-like deposits, $\delta$ window, $f_2$, presentation

**Line position and width.** In the convention here, with $\delta<0$, energy conservation is
$\omega=|\delta|+\vec q\cdot\vec v-q^2/(2m_\chi)$ (Gu Eq. 8 rearranged) [D]. In a crystal the electron is bound, so
any $q$ allowed by the form factor can be absorbed. $|f_c(q,\omega)|^2$ is concentrated at $q\sim$ few $\alpha m_e$
($\alpha m_e\approx3.7$ keV).
- $q^2/(2m_\chi)$ at $q=\alpha m_e$ is 6.8 eV for $m_\chi=1$ MeV, 0.68 eV for 10 MeV, and 0.07 eV for 100 MeV [D].
- $q\cdot v$ broadening at $q\sim$ few keV and $v\sim10^{-3}$ is about 1 to a few eV [D].
- Hence for $m_\chi\gtrsim10$ MeV the deposit is a **line at $\omega\simeq|\delta|$, broadened by $q\cdot v$ of order
  eV** and shaped by $|f_c(q,\omega)|^2$. For MeV-scale masses the line is pulled down and spread below $|\delta|$ by
  the DM recoil $q^2/(2m_\chi)$. In the free-electron, xenon-like limit, the same physics gives
  $E_R^{\rm peak}\approx\mu_{\chi e}|\delta|/m_e$ (Baryakhtar Eq. 2.8; also 2512.14828 Eq. 4.7,
  $\bar E_{R,i}=\mu_i\delta/m_i$). For $m_\chi\ll m_e$ most of $|\delta|$ goes into DM kinetic energy, not into the
  electron.
- Harigaya et al. and Emken et al. (Fig. 2 caption) stress the enhancement. For exothermic kinematics the whole $q$
  range, including the peak of the atomic or crystal form factor, is accessible, whereas elastic scattering needs
  $q>q_{\min}\sim\omega/v$. This removes the usual penalty from the high-$q$ tail.
- He–Wang–Zheng and the PandaX-4T analysis (2508.13062, text after Eq. 1) describe it as "a peak-like ER spectrum at
  the mass-splitting, i.e. $E_{ER}\approx\Delta m$".
- The rate is essentially independent of velocity when $|\delta|\gg\mu v^2$ (Graham et al. Sec. II;
  $\sigma\propto\sqrt{2|\delta|/\mu v^2}\propto1/v$). The modulation shows up in the shape around the line, not in the
  total rate.

**Which $\delta$ lands in the Si CCD window (about 1.2–50 eV, i.e. 1–10 $e^-$)** [D, consistent with Gu et al.]:
- **Exothermic, $|\delta|\approx1$–50 eV.** The line falls directly in the 1–13 $e^-$ bins. Gu et al. find the
  strongest SENSEI limit near $\delta\sim\mathcal O(-10)$ eV (Sec. III, discussion of Fig. 3). For $|\delta|$ much
  larger than the window, a deposit inside the window needs $q\simeq\sqrt{2m_\chi(|\delta|-\omega)}$. That $q$ exceeds
  the reach of $|f_c|^2$ unless $m_\chi$ is small. Example: $|\delta|=1$ keV and $m_\chi=100$ MeV give $q\approx14$
  MeV. So keV-scale splittings show up as a line at $\omega\approx|\delta|$, i.e. hundreds of $e^-$. That is the
  XENON1T/PandaX regime, and in CCDs it is the domain of keV-range Compton/ER spectra, not the few-$e^-$ DM bins.
  Gu et al. also note suppression at large $|\delta|$ in their QEdark setup. They attribute it to
  $v_{\min}>v_{\rm esc}+v_E$; in my reading the suppression of $f_c$ at large $q$ is the cleaner explanation [D].
- **Endothermic, $\delta>0$.** Kinematically $\delta\lesssim\frac12m_\chi v_{\max}^2-E_{\rm gap}$: about 3 eV per MeV of
  $m_\chi$ [D]. Gu et al. quote $\delta_{\max}\sim100$ eV (their Eq. 12, using $q_{\max}=18\alpha m_e$). Limits weaken
  monotonically with $\delta$.

**Required excited fraction.** The signal is linear in $f_2\rho_\chi\bar\sigma_e$, so for a given $\bar\sigma_e$
the event count scales directly with $f_2$ [D]. Two scales from the literature:
- Baryakhtar et al. Eq. 3.11 gives about $10^6$ events per t·yr $\times f_*$ at the thermal target with
  $m_\chi=100$ MeV and $\delta=1$ keV. A tonne-year xenon search with about 1–100 events per t·yr is therefore
  sensitive to $f_*\sim10^{-6}$–$10^{-4}$.
- A Si CCD has kg·yr exposure, about $10^{-3}$ of that, so it needs roughly $10^3\times$ larger $f_2\bar\sigma_e$ per
  event. The CCD advantage is at eV-scale $|\delta|$, which xenon cannot see.
- Whether eV-scale $|\delta|$ with sizeable $f_2$ is cosmologically natural depends on the regime. Sec. 1.4 gives
  $f_*\simeq e^{-\delta/T_{\chi,\rm chem}}\to\mathcal O(1)$ when $\delta\ll T_{\chi,\rm chem}$ [D]. Bramante–Song (secluded)
  and Brahma–Heeba–Schutz (resonant) give $f_2\sim1/2$.

**How limits are quoted.**
- Gu et al. 2022: $\bar\sigma_e$ versus $m_\chi$ at fixed $\delta\in\{0,\pm\text{few eV},\ldots\}$, plus $\bar\sigma_e$
  versus $\delta$ at fixed $m_\chi$, for $F_{DM}=1$ and $(\alpha m_e/q)^2$. They implicitly use the full halo for the
  relevant state: $f_2=1$ for downscatter, and $\chi_1$ only for upscatter, explicitly neglecting the terrestrial
  upscatter fraction of about $10^{-4}$ (Sec. II, end).
- PandaX-4T analysis (2508.13062): $f_{X'}=1$; limits on the kinetic mixing $\epsilon$, or on $\Lambda$, versus
  $(m_X,\Delta m)$.
- He–Wang–Zheng: limits on $\Lambda=m_{A'}/\sqrt{g_X\epsilon}$, rescaled by $2^{-1/4}$ for $\rho_{X'}=\rho_{\rm DM}/2$.
- Baryakhtar et al. and 2512.14828: event-rate contours or exclusions in $(\epsilon,m_\chi)$ or $(\alpha_D,m_\chi)$ with
  $f_*$ computed self-consistently. 2512.14828 recasts XENON1T/nT dark-photon absorption line limits,
  $r_{A'}\simeq\frac{\rho_{\rm DM}}{m_{A'}}\epsilon^2\sigma_\gamma(\omega=m_{A'})$ (Eq. 4.9), treating the exothermic line
  as equivalent to an absorption line at $\omega=\bar E_R$ (Eq. 4.10).
- Recommended for a CCD analysis [D]: quote $f_2\bar\sigma_e$ versus $m_\chi$ at fixed $\delta$, since the rate is
  exactly linear in $f_2$. Separately map $f_2(m_\chi,\delta,\alpha_D,m_{A'}/m_\chi)$ from the Boltzmann treatment
  (2512.14828) to compare with the thermal target.

---

## 4. Existing limits

### 4.1 Direct detection, inelastic or exothermic DM–electron scattering
| experiment / data | analysis | what is constrained | ref |
|---|---|---|---|
| SENSEI@MINOS (2020 data, 1–4 $e^-$) | Gu, Wu, Zhu (pheno recast, QEdark with modified kinematics) | $\bar\sigma_e$ vs $m_\chi$ for $\delta=\pm$few eV, $F_{DM}=1$ and $(\alpha m_e/q)^2$. Downscatter excludes down to $m_\chi\approx0.1$ MeV for $\delta\approx-5$ eV. Strongest near $\delta\sim-10$ eV. | 2203.06664; data from 2004.11378 |
| XENON1T S2/ER (2020 excess) | Harigaya et al.; Bramante–Song; Baryakhtar et al.; He–Wang–Zheng (2007.04963, 2012.05891); Emken et al. (terrestrial upscatter) | Fits to the 2–3 keV excess. For example $M_\chi=1$ GeV, $\delta=2.8$ keV, $\sigma_e=4.5\times10^{-44}$ cm², $\rho_{\chi_2}=\rho_{\rm DM}/2$ (Bramante–Song Fig. 1). He et al. EFT: $2.1<\Delta m<3.3$ keV (95% CL). | 2006.09721 (data) |
| XENONnT SR0 ER | excess gone; recasts in He–Wang–Zheng 2024 and 2512.14828 | XENONnT ER data, 1.16 t·yr; Migdal dominates for larger $m_X$ and $\Delta m$, direct DM–e scattering for smaller | 2207.11330; 2403.03128 |
| PandaX-4T US2 (Run0+1, 4–8 $e^-$, 0.04 keV threshold) | Wang, Yun, He, Meng 2025 (includes a PandaX member; not a collaboration paper) | $\epsilon$ for dark-photon ineDM; $\Delta m$ down to 0.05 keV, sub-GeV $m_X$ | 2508.13062 [U journal; possibly PRD DOI 10.1103/jy18-2dm6] |
| XENON1T, PandaX-4T, LZ (public S2) | Voronchikhin–Kirpichnikov | scalar-mediator iDM, endothermic and exothermic, sub-MeV $\delta$ | 2604.06929 |
| DAMIC-M, SENSEI@SNOLAB, EDELWEISS, SuperCDMS | **none found**: these collaborations publish elastic $\bar\sigma_e$ limits only (DAMIC-M 2503.14617, PRL 135, 071002; SENSEI 2312.13342) | an inelastic/exothermic recast of SENSEI@SNOLAB or DAMIC-M 2025 data is an open gap | [U]: absence based on searches only |

Other direct-detection iDM work, mostly nuclear-recoil or boosted:
- Bell et al. 2021, Migdal effect for low-mass iDM (2103.05890, PRD 104, 076013).
- Feng et al. 2021, cosmic-ray-accelerated iDM (2110.08863).
- Herrera, Ibarra, Shirai 2023, non-galactic diffuse component (2301.00870, JCAP 04 (2023) 026).
- Gelmini, Georgescu, Huh 2014, "Ge-phobic" exothermic DM (1404.7484).

### 4.2 Accelerator and beam dumps (light pseudo-Dirac iDM, thermal target in $y$ vs $m_1$)
- **BaBar monophoton** (1702.03327, PRL 119, 131804): applies to iDM when $\chi_2$ escapes or decays outside the
  detector. Recast for iDM by Izaguirre et al. 2017 and Duerr et al. 2020.
- **NA64** (Mongillo et al. 2023, 2302.05414): missing energy with a more inclusive signal definition (semi-visible
  $A'$). iDM and i2DM limits plus projections. EPJC 83 (2023) 391 per the PMC listing [U].
- **LSND, E137, MiniBooNE, BDX, LDMX projections** (Izaguirre et al. 2017): $\chi_2\to\chi_1e^+e^-$ decay in the
  detector dominates the sensitivity for beam energies below 10 GeV. $\Gamma\propto\Delta^5$ makes decay searches weak
  for small $\Delta$.
- **LDMX**: Åkesson et al. 1808.05219; Berlin, Blinov, Krnjaic, Schuster, Toro 1807.01730 (PRD 99, 075001).
- **CHARM and NuCal** (Tsai, deNiverville, Liu 2021, 1908.07525, PRL 126, 181801): "come close to excluding iDM as
  full-abundance thermal DM candidates in the MeV to GeV mass range" for the small splittings they consider
  (abstract) [V]. Projections for NA62, SeaQuest/DarkQuest and LongQuest.
- **Belle II**: displaced vertex plus monophoton (Duerr et al. 1911.03176); dark Higgs plus iDM (2012.08595; Kang, Ko,
  Lu 2101.02503; Ko et al. 2504.19067). The first Belle II search for $h'$ produced with iDM is 2505.09705 (PRL 135,
  131801), limiting $\epsilon\sim10^{-3}$ and the dark Higgs mixing at $10^{-5}$.
- **LHC lifetime frontier** (Berlin–Kling 1810.01879): ATLAS, CMS, LHCb, CODEX-b, FASER, MATHUSLA, for
  $m_1\gtrsim$ few GeV. LEP electroweak precision constraints.
- **Not-so-inelastic DM** (2405.08081): viable windows at a few hundred MeV (to be fully tested by NA64 and Belle II)
  and a few GeV (hard to reach).
- **Thermal-target line.** $y\equiv\epsilon^2\alpha_D(m_1/m_{A'})^4$ versus $m_1$ (Izaguirre et al. Eq. 8). Baryakhtar
  et al. Eq. 3.1 gives $y\sim10^{-10}(m_\chi/100\,{\rm MeV})^2$. It lies above the elastic (Dirac) target, because of
  the coannihilation Boltzmann penalty, and rises with $\Delta$ (Izaguirre et al. Sec. II C, Fig. 6). Experiments
  sensitive only to $\epsilon$ are mapped conservatively with the largest perturbative $\alpha_D$ and $m_1/m_{A'}$
  (Eq. 9).
- **Cosmology.** Planck bound on late coannihilation $f_*\langle\sigma v\rangle\lesssim{\rm pb}\times(m_\chi/60\,{\rm GeV})$
  with $\sigma v(\chi\chi^*\to\ell\ell)\simeq\frac{16\pi\alpha\epsilon^2\alpha_D^2m_\chi^2}{(4m_\chi^2-m_{A'}^2)^2}$
  (Baryakhtar Eq. 3.7) [V*]: the power of $\alpha_D$ was garbled; dimensional analysis requires
  $\epsilon^2\alpha\alpha_D$, so read it as $16\pi\alpha\epsilon^2\alpha_Dm_\chi^2/(4m_\chi^2-m_{A'}^2)^2$ [U]. SIDM bounds
  restrict large $\alpha_D$ for $m_\chi\lesssim10$ MeV.

---

## 5. Dielectric (energy-loss-function) formalism with inelastic kinematics

**Elastic master formula.** Knapen, Kozaczuk, Lin 2021 (2101.08275, PRD 104, 015031), Eq. 13 [V, from TeX source]:
$$R=\frac{1}{\rho_T}\frac{\rho_\chi}{m_\chi}\frac{\bar\sigma_e}{\mu_{\chi e}^2}\frac{\pi}{\alpha_{em}}\int d^3v\,f_\chi(v)\int\frac{d^3k}{(2\pi)^3}k^2|F_{DM}(k)|^2\int\frac{d\omega}{2\pi}\frac{1}{1-e^{-\beta\omega}}{\rm Im}\left[\frac{-1}{\epsilon_L(\omega,\vec k)}\right]\delta\!\left(\omega+\frac{k^2}{2m_\chi}-\vec k\cdot\vec v\right).$$
Supporting relations:
- $S(\omega,\vec k)=\frac{k^2}{2\pi\alpha}\frac{1}{1-e^{-\beta\omega}}{\rm Im}[-1/\epsilon(\omega,\vec k)]$ (DarkELF
  2104.12786, Eq. "ELF_structurefactor") [V].
- $F_{DM}(k)=\frac{\alpha^2m_e^2+m_\phi^2}{k^2+m_\phi^2}$ and
  $\bar\sigma_e=\frac{\mu_{\chi e}^2g_e^2g_\chi^2}{\pi(\alpha^2m_e^2+m_\phi^2)^2}$ (DarkELF) [V].
- Link to QEdark: $|f_{\rm crystal}(k,\omega)|^2=\frac{k^5V_{\rm cell}}{8\pi^2\alpha_{em}^2m_e^2}{\rm Im}\,\epsilon^{\rm RPA}(\omega,\vec k)$
  (Knapen et al. Eq. 16) [V]. Screening enters as ${\rm Im}\,\epsilon\to{\rm Im}\,\epsilon/|\epsilon|^2$.

**Inelastic generalization** [D]: not found in any paper. Searches for the ELF together with
"inelastic/exothermic/mass splitting" returned nothing through Dec 2026, and Gu et al., He et al. and
Voronchikhin–Kirpichnikov use unscreened atomic or crystal form factors.

The DM energy loss becomes $\Delta E_\chi=\omega+\delta$. The Golden-rule matrix element is unchanged, because the
off-diagonal vertex $\bar\chi_2\gamma^\mu\chi_1$ has the same nonrelativistic limit $\propto\delta_{s s'}$, and the
mediator and $\bar\sigma_e$ are as for elastic scattering to $\mathcal O(\delta/m_\chi)$ (Gu et al. Sec. II: "the
IDM-electron scattering cross section is approximately equal to that of elastic scattering since $\delta\ll m_\chi$").
The only change is the energy delta function:
$$\delta\!\left(\omega+\frac{k^2}{2m_\chi}-\vec k\cdot\vec v\right)\;\to\;\delta\!\left(\omega+\delta+\frac{k^2}{2m_\chi}-\vec k\cdot\vec v\right).$$
For an isotropic ELF and $T\to0$, integrating over the angle between $\vec k$ and $\vec v$ gives
$\int d^3v\,f\,\delta(\cdots)\to\frac{1}{k}\eta(v_{\min})$ for each $k$, so
$$\frac{dR}{d\omega}=\frac{1}{\rho_T}\frac{\rho_\chi f_{\rm in}}{m_\chi}\frac{\bar\sigma_e}{\mu_{\chi e}^2}\frac{1}{8\pi^2\alpha}\int_0^\infty dk\,k^3|F_{DM}(k)|^2\,{\rm Im}\!\left[\frac{-1}{\epsilon(\omega,k)}\right]\eta\big(v_{\min}(k,\omega+\delta)\big),$$
with $v_{\min}(k,\omega+\delta)=\left|\frac{\omega+\delta}{k}+\frac{k}{2m_\chi}\right|$ and
$\eta(v_{\min})=\int d^3v\frac{f_\chi(\vec v)}{v}\Theta(v-v_{\min})$. Here $f_{\rm in}$ is the halo fraction of the
incoming state: $f_2$ for downscatter, $1-f_2$ for upscatter.

Checks on this result:
1. **Agrees with QEdark.** Substituting $|f_{\rm crystal}|^2$ (Knapen Eq. 16) into Essig et al. Eq. 3.13 gives the same
   prefactor: $N_{\rm cell}V_{\rm cell}=1/\rho_T$ and $\alpha\cdot\frac{1}{8\pi^2\alpha^2}=\frac{1}{8\pi^2\alpha}$, with
   ${\rm Im}\,\epsilon$ in place of the ELF. So the $1/(8\pi^2\alpha)$ normalization is right.
2. **Same pattern as the published inelastic formulas.** It matches the Gu et al. QEdark modification (replace
   $v_{\min}$) and the absolute-value $v_{\min}$ of Voronchikhin–Kirpichnikov Eq. 10 and He et al.
3. **Exothermic phase space.** For $\delta<0$ and $\omega<|\delta|$, $v_{\min}$ vanishes at
   $k=\sqrt{2m_\chi(|\delta|-\omega)}$. So $\eta\to\eta(0)=\langle1/v\rangle$ over a band of $k$, and the ELF at that
   $k$ controls the line strength.

Caveats on the inelastic generalization:
- **Low $k$.** In the elastic case the ELF is only needed at $k\gtrsim\omega/v\sim$ keV. In the exothermic case
  $k\to\sqrt{2m_\chi(|\delta|-\omega)}$ can be small (below 1 keV), down toward the optical regime. There the ELF is
  well known from optical data, and screening ($|\epsilon|^2$ of order 10 for Si at eV energies) **matters more** than
  in elastic scattering. Knapen et al. found an $\mathcal O(1)$ reduction from screening already in the elastic case,
  and Griffin et al. (2105.05253) note that screening weakens at large $k$ and $\omega$ [V, from search summaries].
- **Plasmon.** The window $|\delta|\approx\omega_p\approx16.7$ eV in Si [U; standard value] could hit the plasmon
  peak at small $k$, giving a resonant enhancement of the line that is absent in elastic scattering [D, speculative].
  The ELF line strength there is set by data, not by DFT.
- **Thermal factor.** The factor $1/(1-e^{-\beta\omega})$ is irrelevant for $\omega\gg T$, the CCD case.
- **Anisotropy.** For anisotropic targets, keep the full $d^3k$ form with $\epsilon_L(\omega,\vec k)$; see 2607.06005
  on anisotropic scattering in semiconductors [U, abstract not read].

---

## Not verified / open items
- Journal references not listed on arXiv: Baryakhtar et al. 2006.13918, Harigaya et al. 2006.11938 (PLB 809 (2020)
  135729 from memory), Emken et al. 2112.06930, Essig et al. 1509.01598 (JHEP 05 (2016) 046 from memory), Duerr et al.
  2012.08595, 2405.08081, 2308.01960, 2512.14828, 2508.13062, Mongillo et al. 2302.05414 (EPJC 83 (2023) 391 per the PMC
  search hit). INSPIRE was unreachable from this sandbox.
- No dedicated Mohlabeng et al. iDM electron-recoil paper was found. A Duerr et al. "light iDM" paper was found only as
  the Belle II works above.
- No "dark matter downscattering in CCDs" or "exothermic DM in semiconductors" paper was found beyond Gu–Wu–Zhu 2022.
  No collaboration (SENSEI, DAMIC-M, EDELWEISS, SuperCDMS, XENON, PandaX) has published an official iDM electron
  limit; the PandaX-4T analysis has one PandaX co-author. This absence is based on searches only.
- Exact coefficients for $\Gamma(\chi_2\to\chi_1 3\gamma)$ and for the Batell–Pospelov–Ritz $\nu\bar\nu$ width were not
  re-derived from the original reference (Batell, Pospelov, Ritz, PRD 79, 115019 (2009), arXiv:0903.3396 [U ID]).
- Several prefactors marked [V*] above were affected by PDF text extraction. Check them against the PDFs before
  using them in code.

---

## References
1. D. Tucker-Smith, N. Weiner, "Inelastic dark matter", PRD 64, 043502 (2001), hep-ph/0101138.
2. P. W. Graham, R. Harnik, S. Rajendran, P. Saraswat, "Exothermic Dark Matter", PRD 82, 063512 (2010), arXiv:1004.0937.
3. B. Feldstein, P. W. Graham, S. Rajendran, "Luminous Dark Matter", PRD 82, 075019 (2010), arXiv:1008.1988.
4. E. Izaguirre, G. Krnjaic, P. Schuster, N. Toro, "Physics Motivation for a Pilot Dark Matter Search at Jefferson Laboratory", PRD 90, 014052 (2014), arXiv:1403.6826.
5. E. Izaguirre, G. Krnjaic, P. Schuster, N. Toro, "Accelerating the Discovery of Light Dark Matter", PRL 115, 251301 (2015), arXiv:1505.00011.
6. E. Izaguirre, G. Krnjaic, B. Shuve, "Discovering Inelastic Thermal-Relic Dark Matter at Colliders", PRD 93, 063523 (2016), arXiv:1508.03050.
7. E. Izaguirre, Y. Kahn, G. Krnjaic, M. Moschella, "Testing Light Dark Matter Coannihilation With Fixed-Target Experiments", PRD 96, 055007 (2017), arXiv:1703.06881.
8. A. Berlin, F. Kling, "Inelastic Dark Matter at the LHC Lifetime Frontier: ATLAS, CMS, LHCb, CODEX-b, FASER, and MATHUSLA", PRD 99, 015021 (2019), arXiv:1810.01879.
9. M. Duerr, T. Ferber, C. Hearty, F. Kahlhoefer, K. Schmidt-Hoberg, P. Tunney, "Invisible and displaced dark matter signatures at Belle II", JHEP 02 (2020) 039, arXiv:1911.03176.
10. M. Duerr, T. Ferber, C. Garcia-Cely, C. Hearty, K. Schmidt-Hoberg, "Long-lived Dark Higgs and Inelastic Dark Matter at Belle II", arXiv:2012.08595 (journal [U]).
11. M. Baryakhtar, A. Berlin, H. Liu, N. Weiner, "Electromagnetic Signals of Inelastic Dark Matter Scattering", arXiv:2006.13918 (JHEP, [U]).
12. K. Harigaya, Y. Nakai, M. Suzuki, "Inelastic Dark Matter Electron Scattering and the XENON1T Excess", arXiv:2006.11938 (PLB 809 (2020) 135729 [U]).
13. J. Bramante, N. Song, "Electric But Not Eclectic: Thermal Relic Dark Matter for the XENON1T Excess", PRL 125, 161805 (2020), arXiv:2006.14089.
14. H.-J. He, Y.-C. Wang, J. Zheng, "EFT Approach of Inelastic Dark Matter for Xenon Electron Recoil Detection", JCAP 01 (2021) 042, arXiv:2007.04963.
15. H.-J. He, Y.-C. Wang, J. Zheng, "GeV Scale Inelastic Dark Matter with Dark Photon Mediator via Direct Detection and Cosmological/Laboratory Constraints", PRD 104, 115033 (2021), arXiv:2012.05891.
16. H.-J. He, Y.-C. Wang, J. Zheng, "Probing Light Inelastic Dark Matter from Direct Detection", Phys. Dark Univ. 46, 101670 (2024), arXiv:2403.03128.
17. T. Emken, J. Frerick, S. Heeba, F. Kahlhoefer, "The ups and downs of inelastic dark matter: Electron recoils from terrestrial upscattering", arXiv:2112.06930 (PRD 105, 055023 (2022) [U]).
18. Y. Gu, L. Wu, B. Zhu, "Detection of Inelastic Dark Matter via Electron Recoils in SENSEI", PRD 106, 075004 (2022), arXiv:2203.06664.
19. Y.-C. Wang, Y. Yun, H.-J. He, Y. Meng, "Search for Light Inelastic Dark Matter with Low-Energy Ionization Signatures in PandaX-4T", arXiv:2508.13062 (2025; journal [U]).
20. I. V. Voronchikhin, D. V. Kirpichnikov, "Direct-detection constraints on inelastic dark matter with a scalar mediator", arXiv:2604.06929 (2026).
21. G. Dalla Valle Garcia, F. Kahlhoefer, M. Ovchynnikov, T. Schwetz, "Not-so-inelastic Dark Matter", arXiv:2405.08081 (journal [U]).
22. G. Dalla Valle Garcia, J. Herrero-García, J. Jones-Pérez, J. Silva-Malpartida, "Opening the Parameter Space of sub-GeV Inelastic Dark Matter through Parity Violation", arXiv:2512.14828 (2025).
23. N. Brahma, S. Heeba, K. Schutz, "Resonant Pseudo-Dirac Dark Matter as a Sub-GeV Thermal Target", arXiv:2308.01960 (journal [U]).
24. A. Filimonova, S. Junius, L. Lopez Honorez, S. Westhoff, "Inelastic Dirac Dark Matter", JHEP 06 (2022) 048, arXiv:2201.08409.
25. G. Mohlabeng, "Revisiting the Dark Photon Explanation of the Muon Anomalous Magnetic Moment", PRD 99, 115001 (2019), arXiv:1902.05075.
26. G. Krnjaic, D. McKeen, R. Mizuta, G. Mohlabeng, D. E. Morrissey et al., "X-rays from Inelastic Dark Matter Freeze-in", arXiv:2509.19428 (2025).
27. M. Mongillo et al., "Constraining Light Thermal Inelastic Dark Matter with NA64", arXiv:2302.05414 (EPJC 83 (2023) 391 [U]).
28. Y.-D. Tsai, P. deNiverville, M. X. Liu, "The High-Energy Frontier of the Intensity Frontier: Closing the Dark Photon, Inelastic Dark Matter, and Muon g-2 Windows", PRL 126, 181801 (2021), arXiv:1908.07525.
29. BaBar Collaboration (J. P. Lees et al.), "Search for Invisible Decays of a Dark Photon Produced in e+e- Collisions at BaBar", PRL 119, 131804 (2017), arXiv:1702.03327.
30. A. Berlin, N. Blinov, G. Krnjaic, P. Schuster, N. Toro, "Dark Matter, Millicharges, Axion and Scalar Particles, Gauge Bosons, and Other New Physics with LDMX", PRD 99, 075001 (2019), arXiv:1807.01730.
31. T. Åkesson et al. (LDMX), "Light Dark Matter eXperiment (LDMX)", arXiv:1808.05219 (2018).
32. D. W. Kang, P. Ko, C.-T. Lu, "Exploring properties of long-lived particles in inelastic dark matter models at Belle II", arXiv:2101.02503.
33. Belle II Collaboration (I. Adachi et al.), "Search for a Dark Higgs Boson Produced in Association with Inelastic Dark Matter at the Belle II Experiment", PRL 135, 131801 (2025), arXiv:2505.09705.
34. P. Ko, Y. Kwon, C.-T. Lu, X. Wei, "Searching for elusive dark Higgs boson in spin-1/2 inelastic dark matter models at Belle II", arXiv:2504.19067.
35. XENON Collaboration (E. Aprile et al.), "Excess Electronic Recoil Events in XENON1T", PRD 102, 072004 (2020), arXiv:2006.09721.
36. XENON Collaboration (E. Aprile et al.), "Search for New Physics in Electronic Recoil Data from XENONnT", PRL 129, 161805 (2022), arXiv:2207.11330.
37. SENSEI Collaboration (L. Barak et al.), "SENSEI: Direct-Detection Results on sub-GeV Dark Matter from a New Skipper-CCD", PRL 125, 171802 (2020), arXiv:2004.11378.
38. SENSEI Collaboration (P. Adari et al.), "SENSEI: First Direct-Detection Results on sub-GeV Dark Matter from SENSEI at SNOLAB", arXiv:2312.13342.
39. DAMIC-M Collaboration (K. Aggarwal et al.), "Probing Benchmark Models of Hidden-Sector Dark Matter with DAMIC-M", PRL 135, 071002 (2025), arXiv:2503.14617.
40. R. Essig, M. Fernandez-Serra, J. Mardon, A. Soto, T. Volansky, T.-T. Yu, "Direct Detection of sub-GeV Dark Matter with Semiconductor Targets", arXiv:1509.01598 (JHEP 05 (2016) 046 [U]).
41. S. Knapen, J. Kozaczuk, T. Lin, "Dark matter-electron scattering in dielectrics", PRD 104, 015031 (2021), arXiv:2101.08275.
42. S. Knapen, J. Kozaczuk, T. Lin, "DarkELF: A python package for dark matter scattering in dielectric targets", arXiv:2104.12786.
43. S. M. Griffin, K. Inzani, T. Trickle, Z. Zhang, K. M. Zurek, "Extended Calculation of Dark Matter-Electron Scattering in Crystal Targets", arXiv:2105.05253.
44. S. K. Lee, M. Lisanti, S. Mishra-Sharma, B. R. Safdi, "Modulation Effects in Dark Matter-Electron Scattering Experiments", PRD 92, 083517 (2015), arXiv:1508.07361.
45. N. F. Bell, J. B. Dent, B. Dutta, S. Ghosh, J. Kumar, J. L. Newstead, "Low-mass inelastic dark matter direct detection via the Migdal effect", PRD 104, 076013 (2021), arXiv:2103.05890.
46. J.-C. Feng, X.-W. Kang, C.-T. Lu, Y.-L. S. Tsai et al., "Revising inelastic dark matter direct detection by including the cosmic ray acceleration", arXiv:2110.08863.
47. G. Herrera, A. Ibarra, S. Shirai, "Enhanced prospects for direct detection of inelastic dark matter from a non-galactic diffuse component", JCAP 04 (2023) 026, arXiv:2301.00870.
48. G. B. Gelmini, A. Georgescu, J.-H. Huh, "Direct Detection of Light 'Ge-phobic' Exothermic Dark Matter", arXiv:1404.7484.
