# SIMP, ELDER and strongly interacting sub-GeV DM: literature notes for Skipper-CCD electron recoils

Compiled 2026-12-06 for the JHU Skipper-CCD program (DAMIC-M, SENSEI, Oscura).
Method: equations were copied from the arXiv PDFs (pdftotext, checked against rendered pages where the
text extraction was garbled). Equation numbers refer to the **arXiv version** cited. Journal references come from
the arXiv API `journal_ref`/DOI fields (INSPIRE was not reachable from this sandbox).
Numbers read off figures are marked **[fig-read]**. Numbers I computed are marked **[my eval]**.
Anything I could not check is marked **[UNVERIFIED]**.

Notation used throughout: $\epsilon$ (or $\epsilon_\gamma$) is the kinetic mixing, $\alpha_D=g_D^2/4\pi$, $m_{A'}$ (or $m_V$) the dark-photon mass,
$\bar\sigma_e$ the reference DM–electron cross section at $q_{\rm ref}=\alpha m_e$ (Essig, Mardon, Volansky 1108.5383),
$F_{\rm DM}=1$ for a heavy mediator.
The heavy-mediator dark-photon cross section used in all SENSEI/DAMIC-M plots is
$\bar\sigma_e = 16\pi\alpha\,\alpha_D\,\epsilon^2\mu_{\chi e}^2/(m_{A'}^2+\alpha^2m_e^2)^2$ (Emken et al. 1905.06348 Eq. 2.6).
In the $m_{A'}\gg\alpha m_e$ limit this equals $\bar\sigma_e=16\pi\alpha\,\mu_{\chi e}^2\,y/m_\chi^4$ with $y\equiv\epsilon^2\alpha_D(m_\chi/m_{A'})^4$.

---

## 1. The SIMP mechanism (3→2 freeze-out)

### 1.1 Hochberg, Kuflik, Volansky, Wacker, "The SIMP Miracle", arXiv:1402.5143, PRL 113, 171301 (2014)

Idea: a nearly secluded dark sector with strong number-changing $3\to2$ self-annihilation sets the relic abundance.
The dark sector must stay in **kinetic** equilibrium with the SM bath (to dump the heat that $3\to2$ releases), while
$2\to2$ annihilation into the SM must stay negligible.

Key equations (arXiv v2 numbering):

- WIMP scaling for comparison, Eq. (1): $m_{\rm DM}\sim\alpha_{\rm ann}(T_{\rm eq}M_{\rm Pl})^{1/2}\sim$ TeV.
- SIMP scaling, Eq. (2): $m_{\rm DM}\sim\alpha_{\rm eff}\,(T_{\rm eq}^2 M_{\rm Pl})^{1/3}\sim 100$ MeV, with $\alpha_{\rm eff}\simeq1$. $M_{\rm Pl}$ is the reduced Planck mass and $T_{\rm eq}\simeq0.8$ eV.
- Number density, Eqs. (3)–(4): $n_{\rm DM}=\xi m_p\eta s/m_{\rm DM}=c\,T_{\rm eq}s/m_{\rm DM}$, with $T_{\rm eq}=\xi m_p\eta/c$, $c\equiv\frac{\xi}{1+\xi}\frac{3g_{*,\rm eq}}{4g_{*s,\rm eq}}\simeq0.54$, $\xi=\rho_{\rm DM}/\rho_b\simeq5.4$.
- Freeze-out condition, Eq. (5): $n_{\rm DM}^2\langle\sigma_{3\to2}v^2\rangle|_{T_F}=0.33\sqrt{g_{*,F}}\,T_F^2/M_{\rm Pl}$.
- Parametrization, Eq. (6): $\langle\sigma v^2\rangle_{3\to2}\equiv\alpha_{\rm eff}^3/m_{\rm DM}^5$.
- Eq. (7): $s=\frac{\kappa}{c}T^3$, $\kappa=\frac{2\pi^2 c\,g_{*s}(T)}{45}$; Eq. (8): $T_F=m_{\rm DM}/x_F$.
- **Mass–coupling relation, Eq. (9):**
  $m_{\rm DM}\simeq1.4\,\alpha_{\rm eff}\,x_F^{-1}\left(g_{*,F}^{-1/2}x_F^{-1}(\kappa T_{\rm eq})^2M_{\rm Pl}\right)^{1/3}$.
  (The exponents were rendered garbled by pdftotext. I rebuilt them from Eqs. (5)–(8), and they agree with the printed prefactor and with Eq. (10).)
  With $x_F=20$ and $\alpha_{\rm eff}=1$, Eq. (10) gives $m_{\rm DM}\simeq40$ MeV. The full Boltzmann solution gives $x_F\sim14$–24 and a nearly linear $\alpha_{\rm eff}(m_{\rm DM})$ (Fig. 2).
- For a $Z_2$ dark sector (or fermion DM), $4\to2$: Eq. (11) $\langle\sigma v^3\rangle_{4\to2}\equiv\alpha_{\rm eff}^4/m^8$; Eq. (12) $m_{\rm DM}\simeq1.3\,\alpha_{\rm eff}x_F^{-2}(g_{*,F}^{-1/2}x_F(\kappa T_{\rm eq})^3M_{\rm Pl})^{1/4}$; Eq. (13) $m\simeq100$ keV (cosmologically disfavoured).
- Kinetic versus annihilation rates, Eq. (14): $\Gamma_{\rm kin}/\Gamma_{\rm ann}=n_{\rm SM}\langle\sigma v\rangle_{\rm kin}/(n_{\rm DM}\langle\sigma v\rangle_{\rm ann})\simeq g_{\rm SM,F}m_{\rm DM}/(\pi^2\kappa T_{\rm eq})\simeq5\times10^6$ (for 40 MeV).
- **"SIMP conditions"**, Eqs. (15)–(16): $\Gamma_{\rm kin}/\Gamma_{3\to2}|_{T_F}\gtrsim1$ (kinetic equilibrium) and $\Gamma_{\rm ann}/\Gamma_{3\to2}|_{T_F}\lesssim1$ (no WIMP-like freeze-out).
- Coupling parametrization, Eq. (17): $\langle\sigma v\rangle_{\rm kin}\sim\langle\sigma v\rangle_{\rm ann}\equiv\epsilon^2/m_{\rm DM}^2$.
- **Allowed window**, Eq. (18): $\epsilon\gtrsim\epsilon_{\min}\equiv2\,\alpha_{\rm eff}^{1/2}(T_{\rm eq}/M_{\rm Pl})^{1/3}\simeq1\times10^{-9}$; Eq. (19): $\epsilon\lesssim\epsilon_{\max}\equiv0.1\,\alpha_{\rm eff}(T_{\rm eq}/M_{\rm Pl})^{1/6}\simeq3\times10^{-6}$ (for $\alpha_{\rm eff}=1$, $x_F\simeq20$). I checked the exponents on the rendered page.
- Boltzmann equation, Eq. (21): $\dot n+3Hn=-(n^3-n^2n_{\rm eq})\langle\sigma v^2\rangle_{3\to2}-(n^2-n_{\rm eq}^2)\langle\sigma v\rangle_{\rm ann}$.
- Toy model, Eq. (22): $Z_3$ complex scalar, $\mathcal L=|\partial\chi|^2-m^2|\chi|^2-\frac{\kappa}{6}\chi^3-\frac{\kappa^*}{6}\chi^{*3}-\frac\lambda4|\chi|^4$.
  Portals: Eq. (23) $\frac{m_f}{\Lambda^2}\chi^\dagger\chi\bar ff$ gives $\epsilon\simeq\mathcal O(m_fm_{\rm DM}/\Lambda^2)$; Eq. (24) $\frac{\alpha_{\rm EM}}{4\pi\Lambda^2}\chi^\dagger\chi F^2$ gives $\epsilon\simeq\mathcal O(\alpha m_{\rm DM}^2/4\pi\Lambda^2)$. Hence $\Lambda\sim$ GeV to tens of TeV.
- Self-interactions: Eq. (25) small-scale "preferred" $\sigma/m=0.1$–10 cm²/g; Eq. (26) bound $\sigma/m\lesssim1$ cm²/g (Bullet Cluster plus halo shapes, at $v\gtrsim300$ km/s); Eq. (27) $\sigma_{\rm scatter}/m=a^2\alpha_{\rm eff}^2/m^3$ with $a\equiv\alpha_{2\to2}/\alpha_{\rm eff}$.
  Eq. (28): $0.3(a/0.2)^2\lesssim\alpha_{\rm eff}\lesssim8(a/0.2)^2$, which gives $8(a/0.2)^2\,{\rm MeV}\lesssim m_{\rm DM}\lesssim200(a/0.2)^2$ MeV.
- Direct detection (Fig. 3 left, electron coupling): XENON10 electron-ionization limits and a projected Ge electron-recoil experiment cut into the $\epsilon$–$m$ plane. No $\bar\sigma_e$ band is given explicitly.

### 1.2 Hochberg, Kuflik, Murayama, Volansky, Wacker, "The SIMPlest Miracle", arXiv:1411.3727, PRL 115, 021301 (2015)

The SIMP is realized as the pions of a QCD-like hidden sector. The $3\to2$ process comes from the 5-point Wess–Zumino–Witten (WZW) term.
- UV theory, Eq. (1): $Sp(N_c)$ with $2N_f$ Weyl fermions. Condensate, Eq. (2): $\langle q_iq_j\rangle=\mu^3J_{ij}$. Coset $SU(2N_f)/Sp(2N_f)$ with $N_\pi=2N_f^2-N_f-1$ pions; $\pi_5=\mathbb Z$ for $N_f\ge2$ (Eq. 3). Minimal case: $Sp(2)\simeq SU(2)$ with $N_f=2$, giving 5 pions.
  Also $SU(N_c)$ [$SU(N_f)\times SU(N_f)/SU(N_f)$] and $O(N_c)$ [$SU(N_f)/SO(N_f)$], both with $N_f\ge3$ (Eq. 13).
- WZW action, Eq. (7): $S_{\rm WZW}=\frac{-iN_c}{240\pi^2}\int{\rm Tr}(\Sigma^\dagger d\Sigma)^5$.
  Eq. (8): $\mathcal L_{\rm WZW}=\frac{2N_c}{15\pi^2f_\pi^5}\epsilon^{\mu\nu\rho\sigma}{\rm Tr}[\pi\partial_\mu\pi\partial_\nu\pi\partial_\rho\pi\partial_\sigma\pi]$.
- Pion mass, Eq. (11): $m_\pi^2=8m_Q\mu^3/f_\pi^2$. Full chiral Lagrangian, Eq. (12).
- **Thermally averaged 3→2 rate, Eq. (15):** $\langle\sigma v^2\rangle_{3\to2}=\frac{5\sqrt5\,N_c^2\,m_\pi^5}{2\pi^5x_f^2f_\pi^{10}}\frac{t^2}{N_\pi^3}$, with $x_f\simeq20$.
- **Self-scattering, Eq. (17):** $\sigma_{\rm scatter}=\frac{m_\pi^2}{32\pi f_\pi^4}\frac{a^2}{N_\pi^2}$. Constraint, Eq. (16): $\sigma/m\lesssim1$ cm²/g.
- Results:
  - Perturbativity, $m_\pi/f_\pi\lesssim2\pi$, sets an upper mass bound; self-scattering sets a lower one.
  - $Sp(2)$, $N_f=2$: $m_\pi\sim300$ MeV. $N_c=8$, $N_f=2$: about 150–800 MeV.
  - With flavour breaking, $Sp(2)$ allows about 70–300 MeV and $SU(3)$ with $N_f=3$ allows about 150–350 MeV.
  - Summary in SIMP Spectroscopy Eq. (2.10): $m_\pi\sim300$ MeV, $f_\pi\sim$ few $\times\,m_\pi$.
- The paper makes no direct-detection prediction because the mediator is left unspecified.

### 1.3 Other model-building (pointers)
- Choi & Lee, "SIMP DM with gauged $Z_3$ symmetry", arXiv:1505.00960, JHEP 09 (2015) 063. A $Z'$ provides kinetic equilibrium.
- Choi, Lee & Seo, "Cosmic abundances of SIMP DM", arXiv:1702.07860, JHEP 04 (2017) 154 (journal ref as cited in 1706.05381).
- Hochberg, Kuflik, McGehee, Murayama, Schutz, "SIMPs through the axion portal", arXiv:1806.10139, PRD 98, 115031 (2018).
- Hochberg, Kuflik, Murayama, "Twin SIMPs", arXiv:1805.09345, PRD 99, 015005 (2019).
- Frumkin, Kuflik, Lavie, Silverwater, "Roadmap to thermal DM beyond the WIMP unitarity bound", arXiv:2207.01635, PRL 130, 171001 (2023). Gives general freeze-out estimates that include SIMPs.

---

## 2. SIMPs coupled to the SM through a dark photon

### 2.1 Lee & Seo, "Communication with SIMP dark mesons via Z′-portal", arXiv:1504.00745, PLB 748 (2015) 316
This paper gauges a dark $U(1)_D$ inside the unbroken flavour group of $SU(N_c)$ with $N_f=3$, and kinetic mixing with hypercharge keeps the dark mesons in kinetic equilibrium.
The abstract notes that SIMP constraints on dark-photon parameters complement direct searches.
(Only the abstract was read; Hochberg et al. 1512.07917 disagree with Lee & Seo's Eq. (18), which adds the photon- and $Z$-mixing contributions incoherently.)

### 2.2 Hochberg, Kuflik, Murayama, "SIMP Spectroscopy", arXiv:1512.07917, JHEP 05 (2016) 090 (DOI 10.1007/JHEP05(2016)090)

Setup: SIMP pions plus a $U(1)_D$ dark photon $V$ that mixes kinetically with hypercharge.
- Eq. (3.1): $\mathcal L_A=-\frac14A_{\mu\nu}A^{\mu\nu}-\frac{\sin\chi}{2}B_{\mu\nu}A^{\mu\nu}+\frac12m_V^2A_\mu A^\mu$.
- Eq. (3.6): coupling to the EM current $\epsilon_\gamma\equiv-c_Wc_\zeta t_\chi$; to the $Z$ current $\epsilon_Z\equiv s_\zeta+s_Wt_\chi c_\zeta$.
- They require $m_V\gtrsim2m_\pi$. Otherwise $\pi\pi\to\pi V$ semi-annihilation beats $3\to2$ (Sec. 3.2, 4.3).
- **Thermalization (kinetic-equilibrium) condition.**
  - Eq. (4.9) gives $\sigma_{\rm scatt}v_{\rm rel}$ for $\pi\ell\to\pi\ell$ through $\gamma$/$Z$-mixed $V$ exchange, $\propto8\pi\alpha_D\alpha\,(\dots)^2E_\ell^2$, summed over $e_{L,R}^\pm$, $\nu$ and $\bar\nu$.
  - Naive version, Eq. (4.10): $\Gamma_{\rm scatt}=\sum_f\frac{\sigma^f_{\rm scatt}v_{\rm rel}}{E_f^2}\frac{12\zeta(5)}{\pi^2}\frac{15}{16}T_f^5\gtrsim H(T_f)$.
  - Energy-transfer version, Eqs. (4.11)–(4.13): $\frac{5\zeta(5)}{4}m_\pi\Gamma_{\rm scatt}\gtrsim H(T_f)m_\pi^2/T_f$. This is about 3 times stronger than the naive estimate.
- **No-2→2-annihilation condition**: Eq. (4.14) gives $\sigma_{\rm ann}$ for $\pi\pi\to V^*\to\ell^+\ell^-$ (p-wave, $\propto\beta$). Eq. (4.15): $\Gamma_{\rm ann}=\sum_f\frac{\sigma^\ell_{\rm ann}}{\beta}3x_f^{-1}Y_\pi s_f\lesssim H(T_f)$.
  Eq. (4.16): $s_f=\frac{2\pi^2}{45}g_{*s}T_f^3$, $Y_\pi=4.39\times10^{-10}\,{\rm GeV}/m_\pi$.
- CMB and indirect detection are irrelevant here because $\pi^+\pi^-\to V^*\to e^+e^-$ is p-wave.
- **Allowed $\epsilon_\gamma$ band** (Fig. 2; $SU(2)$, $N_f=2$, $\alpha_D=1/4\pi$, $m_\pi=300$ MeV) **[fig-read]**:
  - Lower edge (thermalization): $\epsilon_\gamma\approx1.2\times10^{-6}$ at $m_V=0.6$ GeV, scaling about as $m_V^2$. That is $\epsilon_{\gamma,\min}\approx3\times10^{-6}(m_V/{\rm GeV})^2$.
  - Upper edge ($\pi\pi\to$ SM): $\epsilon_\gamma\approx3\times10^{-3}$ near $m_V\simeq0.6$–1 GeV, rising to about 1 at $m_V\approx10$ GeV.
  - About 2–3 decades in $\epsilon_\gamma$ are viable at fixed $m_V$. Fig. 4 adds the dark-photon search limits.
- **DM–electron cross section, Eq. (7.1):**
  $\sigma=\frac{1}{8\pi}\left(\frac{2\epsilon_\gamma e\,e_D}{m_V^2}\right)^2s\,\bar\beta^2$, with $\bar\beta=1-m_\pi^2/s$ and $s=(m_e+m_\pi)^2+m_em_\pi v_\pi^2$.
  - In the NR limit $s\bar\beta^2\to4m_e^2$, so $\sigma\to32\pi\alpha\alpha_D\epsilon_\gamma^2m_e^2/m_V^4$ **[my eval]**. This is twice the standard $\bar\sigma_e$; the difference reflects the pion charge normalization.
  - The paper quotes the XENON10 limit $\sigma_{DD}\lesssim10^{-35}$ cm² at a few hundred MeV and a projected reach of $\mathcal O(10^{-41})$ cm² for Si/Ge with 1 kg·yr.
  - Fig. 7 overlays contours at $10^{-40}$, $10^{-41}$ and $10^{-42}$ cm². These sit in the upper-left (small $m_V$, large $\epsilon$) corner of the viable region.
- **Resulting $\bar\sigma_e$ band at $m_\pi=300$ MeV, $\alpha_D=1/4\pi$** **[my eval from fig-read]**:
  - Upper edge ($\epsilon\approx4\times10^{-3}$, $m_V=1$ GeV): $\bar\sigma_e\approx5\times10^{-41}$ cm².
  - Lower edge (thermalization): $\bar\sigma_e\approx3\times10^{-47}$ cm². Because $\epsilon_{\min}\propto m_V^2$, this value is independent of $m_V$.
  - Silicon Skipper-CCDs can only reach the top of this band.
  - **Tension, unresolved:** this lower edge is about 10² below the ELDER line at the same mass (§3.2, $\approx10^{-44}$ cm² at 300 MeV). A likely cause is that SIMP Spectroscopy sums scattering on $e$, $\nu$ and $\bar\nu$ through $Z$ mixing at $T\sim15$ MeV, while ELDER uses electrons only. **[UNVERIFIED explanation]**

### 2.3 Berlin, Blinov, Gori, Schuster, Toro, "Cosmology and Accelerator Tests of Strongly Interacting Dark Matter", arXiv:1801.05805, PRD 97, 055033 (2018)
The main point is that dark **vector mesons** $V$ (dark $\rho$/$\phi$) control the cosmology of SIMP pions.
- Eq. (12): $\Gamma_{3\to2}=(n_\pi^{\rm eq})^2\langle\sigma v^2\rangle\propto\frac{e^{-2x}}{x^5}(m_\pi/f_\pi)^{10}m_\pi$. Pure $3\to2$ therefore needs $m_\pi/f_\pi\sim4\pi$, which is close to perturbativity.
- Eq. (13): $m_V\sim4\pi f_\pi/\sqrt{N_c}$, so $m_V\sim m_\pi$–$2m_\pi$ and the vector mesons matter.
- Regimes (Fig. 4; $m_\pi/f_\pi=3$, $\alpha_D=10^{-2}$, $m_{A'}/m_\pi=3$):
  - $\epsilon\gtrsim10^{-3}$: WIMP-like $\pi\pi\to$ SM.
  - $10^{-4}\lesssim\epsilon\lesssim10^{-3}$: semi-annihilation $\pi\pi\to\pi V$ with $V\to$ SM dominates. Freeze-out follows Eq. (14) $n_V^{\rm eq}\langle\sigma v(\pi V\to\pi\pi)\rangle\sim H$, or Eq. (15) $(n_V^{\rm eq}/n_\pi^{\rm eq})\langle\Gamma(V\to{\rm SM})\rangle\sim H$ when decay-limited.
  - $\epsilon\lesssim10^{-6}$: SIMP-like $3\to2$. Below about $10^{-6}$ kinetic decoupling happens before freeze-out, giving ELDER-like cosmology.
- Eq. (16): $m_\pi/f_\pi\sim3(1+0.1\log(m_\pi/10\,{\rm MeV}))$ in the semi-annihilation regime. This **widens the viable mass range up to GeV** and eases the perturbativity and self-interaction bounds.
- Kinetic equilibrium can also come from $V\leftrightarrow$ SM decays and inverse decays, which allows much smaller $\epsilon$.
- **Direct detection (Sec. IV F):** $A'$ exchange gives elastic electron scattering only if $[Q,M_q]=0$. SENSEI (optimistic thresholds) probes only the upper-left of their Fig. 5. Signals vanish if the $A'$ couples off-diagonally to states split by more than $m_\pi v^2\sim0.05$ keV $(m_\pi/50\,{\rm MeV})$. No explicit $\bar\sigma_e$ formula is given.
- Self-interactions: $\sigma/m\lesssim$ few cm²/g; contours at 1 and 5 cm²/g.
- Accelerator signals: displaced $V\to\ell\ell$ at HPS, SeaQuest and LDMX.

### 2.4 Later dark-photon SIMP papers
- Kamada, Yamada, Yanagida, arXiv:2004.13966, PRD 102, 075001 (2020). Semi-annihilation through kinetic mixing in a monopole-condensation SIMP model; LDMX-style missing-momentum reach.
- Braat & Postma, "SIMPly add a dark photon", arXiv:2301.04513, JHEP 03 (2023) 216.
  - Minimal $N_f=3$ with a dark photon (resonant $3\to2$) is *marginally excluded* because the required kinetic mixing is too small to thermalize.
  - Adding a dark quark opens $m_\pi\sim250$–600 MeV (with SIDM) or $m_\pi\ge30$ MeV with $\alpha_d=0.01$–1 (without the SIDM requirement).
  - "Late time annihilations are non-negligible."

---

## 3. ELDER (elastically decoupling relic)

### 3.1 Kuflik, Perelstein, Rey-Le Lorier, Tsai, "Elastically Decoupling Dark Matter", arXiv:1512.04545, PRL 116, 221302 (2016)
Sequence of events: elastic scattering with the SM decouples **first**. The dark sector then "cannibalizes" ($3\to2$ heats it). The relic abundance is set almost entirely by the **elastic** cross section.
- Eq. (2): $T'\approx T_d/(1+3x_d^{-1}\log(T_d/T))$ during cannibalization.
- Eq. (5): $\Omega_\chi=\frac{m_\chi s_0}{\rho_c}\frac{45}{2\pi^{5/2}}\frac{g_\chi}{g_{*d}}\frac{x_d^{5/2}e^{-x_d}}{x_f'^{3/2}}$ (pdftotext order; prefactor grouping **[UNVERIFIED]**).
- Eq. (6): $\lim_{T\to0}\langle\sigma_{\rm el}v\rangle\equiv\epsilon^2/m_\chi^2$ and $\lim\langle\sigma_{3\to2}v^2\rangle\equiv\alpha^3/m_\chi^5$.
- Eq. (9): $x_d\sim\epsilon^{1/2}m_\chi^{-1/4}M_{\rm Pl}^{1/4}$.
- Eq. (10): $x_f'\sim\frac34\log(M_{\rm Pl}/m_\chi)-\frac{x_d}{2}-\frac94+\frac34\log\alpha$.
- **Eq. (11):** $\Omega_\chi\sim\frac{10^6\,m_{\rm MeV}\exp(-10\,\epsilon_{-9}^{1/2}m_{\rm MeV}^{-1/4})}{1+0.07\log\alpha}$, with $\epsilon_{-9}=\epsilon/10^{-9}$.
  - pdftotext dropped the $\epsilon$ glyph. The factor 10 in the exponent is my reading, and it reproduces $\Omega\sim1$ for the Fig. 1 benchmark ($m_\chi=10$ MeV, $\epsilon=8.5\times10^{-9}$).
- Eq. (12): $\alpha\gtrsim\alpha_{\min}\simeq10^{-5}x_d^{7/3}m_{\rm MeV}/\Omega_\chi^{2/3}\approx0.015\,m_{\rm MeV}(1+0.16\log m_{\rm MeV})$ (exponent placement reconstructed).
- Eq. (13): $\partial\log\Omega/\partial\log\epsilon\approx7+\frac12\log m_{\rm MeV}$. A 20–30% change in $\epsilon$ changes $\Omega$ by an order of magnitude.
- Ranges and cross sections:
  - Mass from a few MeV to about 100 MeV (pure ELDER, with $\alpha\lesssim4\pi$).
  - $\epsilon\in[10^{-9},10^{-7}]$ and $\alpha\sim10^{-2}$–10.
  - Abstract: elastic cross section on $e$, $\gamma$ or $\nu$ of $10^{-3}$–1 fb (that is $10^{-42}$–$10^{-39}$ cm²) in the NR limit.
  - Example portals: a TeV $Z'$ with O(1) couplings, or a dark photon of 0.01–1 GeV with $\epsilon\sim10^{-8}$.
- Fig. 2: the ELDER, SIMP and WIMP regimes connect smoothly in the ($\epsilon$, $\alpha$) plane. Fig. 3 shows SN1987A, CMB and $N_{\rm eff}$ bounds for photon coupling.

### 3.2 Kuflik, Perelstein, Rey-Le Lorier, Tsai, "Phenomenology of ELDER Dark Matter", arXiv:1706.05381, JHEP 08 (2017) 078
This is the main source for the **ELDER direct-detection target**.
- Eq. (2.6): $T_d=m_\chi\left[\frac{a}{\Gamma(\frac{n+3}{n+4})}\right]^{1/(n+4)}$. Eq. (2.7): $T'\simeq T_d/(1+3\frac{T_d}{m_\chi}\log\frac{T_d}{T})$.
- Eq. (2.9): $\Omega_\chi h^2\simeq4\times10^5\frac{m_\chi}{10\,{\rm MeV}}\frac{g_\chi}{g_{*s,f}}\frac{x_d^{3/2}e^{-x_d}}{(1+\frac3{x_d}\log\frac{x_f}{x_d})^{3/2}}$.
- Eq. (2.10): $\sigma_{3\to2}v^2\equiv\alpha^3/m_\chi^5$. Eq. (2.12) fixes $x_d$, giving $x_d\simeq17$ and $x_f'\simeq25$ typically.
- Eq. (2.13): $\bar c_n\simeq(1.4\times10^{-18})\left(\frac{g_{*,d}\,\xi_n}{g_\chi g_\psi^2}\right)^{1/2}\frac{m_\chi}{10\,{\rm MeV}}x_d^{n+4}$, with $\xi_0\simeq0.08$ and $\xi_2\simeq0.004$.
- Consistency, Eq. (2.14): $\alpha\gtrsim0.5\,m_\chi/10$ MeV. Unitarity, Eq. (2.18): $\alpha\lesssim73$, which gives **$m_\chi\lesssim1$ GeV** (Eq. 2.19). Perturbative scalar models give about 200 MeV.
- Lower bound from BBN/$N_{\rm eff}$, Eq. (2.20): **$m_\chi\gtrsim5$ MeV**.
- SIMP regime: Eq. (2.21) $\Omega h^2\simeq0.02\left(\frac{m_\chi}{10{\rm MeV}}\right)^{3/2}\alpha^{-3/2}\left(\frac{x_f}{20}\right)^2$; Eq. (2.23) $\alpha_{\rm SIMP}\simeq0.34\frac{m_\chi}{10{\rm MeV}}\left(\frac{\Omega h^2}{0.1}\right)$.
- **Dark-photon portal** ($\chi$ a complex scalar, $m_V>2m_\chi$):
  - Eq. (3.3): $c_2=2e^2\epsilon_\gamma^2g_D^2m_\chi^4/m_V^4\simeq2.3\,y$. Eq. (3.4): $y=\epsilon_\gamma^2\alpha_D(m_\chi/m_V)^4$.
  - **Eq. (3.5):** $y_{\rm ELDER}\simeq5.8\times10^{-15}\left(\frac{g_{*,d}}{10}\right)^{1/2}\frac{m_\chi}{10\,{\rm MeV}}\left(\frac{x_d}{17}\right)^6$.
  - **Eq. (3.6):** $y_{\rm WIMP}\simeq1.4\times10^{-11}\,\xi^{-2}\left(\frac{\Omega_\chi h^2}{0.1}\right)^{-1}\left(\frac{m_\chi}{10\,{\rm MeV}}\right)^2\left(\frac{x_{f,a}}{20}\right)^2$, with $\xi=1-4m_\chi^2/m_V^2$. This is the complex-scalar thermal target.
  - **SIMP band** $\equiv y_{\rm ELDER}<y<y_{\rm WIMP}$.
- **Eq. (3.7):** $\sigma_e^{DD}=\frac{16\pi\alpha\,m_e^2}{m_\chi^4}\,y$.
- **ELDER target, as plotted in Fig. 3** **[fig-read]** ($\sigma_e^{DD}$ in cm²):

  | $m_\chi$ (MeV) | ELDER line (lower edge of SIMP band) | WIMP / complex-scalar line (upper edge) |
  |---|---|---|
  | 1 | $1.5\times10^{-37}$ | off scale ($>10^{-36}$) |
  | 3 | $\sim5\times10^{-39}$ | $\sim4\times10^{-37}$ |
  | 10 | $\sim3\times10^{-40}$ | $\sim4\times10^{-38}$ |
  | 30 | $\sim1\times10^{-41}$ | $\sim4\times10^{-39}$ |
  | 100 | $\sim6\times10^{-43}$ | $\sim3\times10^{-40}$ |
  | 260 | $10^{-44}$ (exits plot) | $\sim3\times10^{-41}$ |
  | 1000 | — | $\sim1.5\times10^{-42}$ |

  So the ELDER line scales about as $m_\chi^{-2.7}$. The SIMP band spans about 2–3.5 decades of $\sigma_e$ at fixed mass.
  The physical window is $5\lesssim m_\chi\lesssim\mathcal O(200$–$1000)$ MeV. The BRN report (1707.04591) quotes $5\lesssim m_\chi\lesssim200$ MeV for SIMP/ELDER.
- **Check of the analytic formula** **[my eval]**: Eqs. (3.5)+(3.7) with $x_d=17$ and $g_*=10$ give $\sigma_e=2.2\times10^{-41}$ (10 MeV), $2.7\times10^{-42}$ (20), $2.2\times10^{-44}$ (100) cm², scaling as $m^{-3}$.
  - This is about 14× (10 MeV) to about 30× (100 MeV) **below** the plotted line.
  - The $(x_d/17)^6$ factor is very sensitive: $x_d\approx22$–24 closes the gap.
  - **Use the numerical Fig. 3 line, not Eq. (3.5) with $x_d=17$, for target curves.**
  - The analytic $y_{\rm WIMP}$ (with $\xi=1$, $x_f=20$) gives $5.2\times10^{-38}$ (10 MeV) and $5.2\times10^{-40}$ (100 MeV), which agrees with the figure to within a factor of 2.
- Self-interaction for the $\chi^3$ toy model:
  - Eq. (4.8): $\bar\sigma_{2\to2}/m_\chi\le0.47$ cm²/g. Eq. (4.9): $\bar\sigma_{\rm SIMP}/m_\chi\simeq30\,(m_\chi/10\,{\rm MeV})^{-1}$ cm²/g.
  - The single-field model is therefore excluded and needs the two-field Choi–Lee model. Perturbativity gives $m_\chi\lesssim230$ MeV (Eq. 4.7).

### 3.3 How ELDER/SIMP appear in community reports
- Dark Sectors 2016 (1608.08632), Sec. V B, Fig. 13 / Fig. "ELDER (thick orange line), SIMP above it".
  - It writes $\bar\sigma_e=(16\pi\mu_{\chi e}^2/m_\chi^4)\,y$. Compared with ELDER Eq. (3.7) the factor $\alpha$ appears to be missing (a typo or an extraction artefact). The correct form is $16\pi\alpha\mu_{\chi e}^2y/m_\chi^4$.
  - Benchmarks: $m_{A'}=3m_\chi$ and $\alpha_D=0.5$ when mapping accelerator limits.
- BRN / US Cosmic Visions 2017 (1707.04591), Sec. VII D, Fig. 25 reproduces the ELDER Fig. 2. Its text: "SIMP … defines a region … lower boundary … ELDER line … upper boundary … elastic scalar line"; the mass range is 5–200 MeV.
- Snowmass 2021 (2203.08297), Fig. 2 top left: SIMP (blue region) and ELDER (blue dashed) in the $F_{\rm DM}=1$ panel, together with the complex scalar (off- and near-resonance), asymmetric Dirac, Majorana and coscattering lines.

---

## 4. Other strongly interacting / large-cross-section light DM relevant to electron recoils

### 4.1 Not-Forbidden DM — Cline, Liu, Slatyer, Xue, "Enabling Forbidden Dark Matter", arXiv:1702.07716, PRD 96, 083521 (2017)
If $\chi\chi\to A'A'$ is kinematically forbidden but $3\to2$ is open, the latter sets the relic density in vector-portal models with $m_\chi\sim$ MeV–10 GeV. The paper calls this "Not-Forbidden DM" (NFDM).
It predicts SIDM-size self-interactions, is CMB-safe and is "potentially discoverable at future direct detection" (abstract). No $\bar\sigma_e$ band was extracted.

### 4.2 Co-SIMP — Smirnov & Beacom, "Co-SIMP Miracle", arXiv:2002.04038, PRL 125, 131301 (2020)
- Freeze-out proceeds through $\chi\chi+{\rm SM}\to\chi+{\rm SM}$, which needs a $Z_3$ symmetry. The same process keeps kinetic equilibrium, so there is no overheating.
- Mass range: $5$ keV $\lesssim m\lesssim1$ GeV. Leptophilic ($\mathcal O_\ell=\bar\ell\ell\chi^3/\Lambda^2$): $m\lesssim$ MeV. Nucleophilic: $m\lesssim$ GeV.
- Eq. (1), Boltzmann: $sHzY'=-\langle\sigma_{32}v^2\rangle(n^2-n\,n_{\rm eq})n_{\rm SM,eq}$.
- **Eq. (5):** $\langle\sigma_{32}v^2\rangle_{\rm f.o.}\approx10^{12}\,(10^{-9}/\eta)(\mathrm{MeV}/M_{\rm DM})^3(0.12/\Omega h^2)$ GeV$^{-5}$ (the $\eta$ dependence is as printed; $\eta$ is the asymmetry of the SM species).
- Eq. (6), edge case $M_{\rm DM}\approx M_{\rm SM}$: $\approx5\times10^3(10\,{\rm MeV}/M)^3(0.12/\Omega h^2)$ GeV$^{-5}$.
- Signature: a **monoenergetic** SM recoil from the $3\to2$ process happening inside the detector. It was proposed as an explanation of the XENON1T excess.
- Loop-induced elastic electron scattering: $\sigma^{el}_{SI}\approx10^{-37}$ cm² at $M\sim100$ keV and $\approx10^{-40}$ cm² at $M\sim1$ MeV (text below their Eq. 9; unconstrained at the time).
- Follow-up: Parikh, Smirnov, Xu, Zhou, "Scalar Co-SIMP DM: models and sensitivities", arXiv:2302.00008, JHEP 2023, 91 (contents not read).

### 4.3 Overburden ceiling — Emken, Essig, Kouvaris, Sholapurkar, "Direct Detection of Strongly Interacting Sub-GeV DM via Electron Recoils", arXiv:1905.06348, JCAP 09 (2019) 070
- Models: heavy and ultralight dark photon, electric dipole, and electron-only couplings.
- Eqs. (2.3)–(2.4): $d\sigma_N/dq^2=\frac{4\pi\alpha\alpha_D\epsilon^2}{(q^2+m_{A'}^2)^2v^2}F_N^2Z^2$ and $d\sigma_e/dq^2=\frac{4\pi\alpha\alpha_D\epsilon^2}{(q^2+m_{A'}^2)^2v^2}$.
- Eqs. (2.5)–(2.6): $\bar\sigma_{p,e}=\frac{16\pi\alpha\alpha_D\epsilon^2\mu_{\chi p,e}^2}{(q_{\rm ref}^2+m_{A'}^2)^2}$. **Eq. (2.7): $\bar\sigma_p/\bar\sigma_e=(\mu_{\chi p}/\mu_{\chi e})^2$.** For dark-photon DM, nuclear stopping in the crust therefore dominates the attenuation.
- Tools: **DaMaSCUS-CRUST** MC (github.com/temken/DaMaSCUS-CRUST; Zenodo DOI 10.5281/zenodo.2846401), with geometric importance splitting. The analytic stopping-power approach *overestimates* the ceiling at low mass (Fig. 3 discussion).
- **Projections (Fig. 8)**: SENSEI at MINOS (107 m, 10 g·yr), SENSEI at SNOLAB (2000 m, 100 g·yr) and DAMIC-M at LSM (1780 m, 1000 g·yr), with 1 $e^-$ threshold and $10^3$/$10^4$/$10^5$ background events in the 1$e^-$ bin.
  - Upper edges for $F_{\rm DM}=1$ with nuclear plus electronic stopping, MC **[fig-read]**: about $10^{-27}$–$10^{-28}$ cm² at 1 MeV, about $10^{-29}$–$10^{-30}$ at 10 MeV, and about $10^{-33}$–$10^{-35}$ near 1 GeV. MINOS reaches highest; SNOLAB and LSM sit slightly lower.
  - With electronic stopping only, the edges would be about $10^{-22}$–$10^{-24}$.
- **Updated ceiling from DAMIC-M (2503.14617, Fig. 2 caption, computed with `verne`)**: heavy mediator from $\bar\sigma_e=2\times10^{-27}$ cm² at 1 MeV to $7\times10^{-36}$ cm² at 1 GeV; ultralight mediator above $10^{-27}$ cm².
- Balloon or satellite Skipper-CCDs (1 g·hr or 0.1 g·month) could probe a sub-dominant ($f_\chi\lesssim0.4$%) ultralight-mediator component near $\bar\sigma_e\sim10^{-23}$ cm², with large orbital/daily modulation.
- **Relevance:** the SIMP/ELDER band ($\lesssim10^{-37}$ cm²) lies **8–10 decades below** the ceiling. Attenuation is irrelevant for thermal SIMP/ELDER targets and matters only for sub-dominant, strongly coupled components.
- Related: DAMIC-M daily modulation search, arXiv:2511.13962 (1.257 kg·day, 0.53–2 MeV, dark photon; improves limits below 1.2 MeV).

### 4.4 Solar reflection
- An, Pospelov, Pradler, Ritz, "Directly Detecting MeV-scale DM via Solar Reflection", arXiv:1708.03642, PRL 120, 141801 (2018). DM-electron scattering in the Sun hardens the spectrum. They derive $\sigma_e$ limits in the MeV and sub-MeV range from XENON10/100, LUX, PandaX-II and XENON1T.
- Emken, "Solar reflection of light DM with heavy mediators", arXiv:2102.12483, PRD 105, 063020 (2022). MC tool **DaMaSCUS-SUN** (github.com/temken/DaMaSCUS-SUN); predicts a distinct annual modulation.
- DAMIC-M, "Constraints on sub-MeV DM from solar reflection", arXiv:2607.09352 (2026; journal **[UNVERIFIED]**): 1.3 kg·day reaches $\bar\sigma_e\sim3.16\times10^{-37}$ cm² at 0.1 MeV.

### 4.5 Cosmic-ray-boosted DM with electron scattering
- Ema, Sala, Sato, "Light DM at Neutrino Experiments", arXiv:1811.00520, PRL 122, 181802 (2019). CR electrons upscatter DM, giving Super-K and MiniBooNE limits on $\sigma_e$ down to sub-keV masses.
- Cappiello, Ng, Beacom, "Reverse Direct Detection: CR scattering with light DM", arXiv:1810.07705, PRD 99, 063004 (2019).
- Cappiello & Beacom, "Strong New Limits on Light DM from Neutrino Experiments", arXiv:1906.11283, PRD 100, 103011 (2019). Covers DM–nucleon and **DM–electron**.
- Bringmann & Pospelov, arXiv:1810.10543, PRL 122, 171801 (2019) (nucleon CRDM).
- These limits apply at large $\sigma_e$ ($\gg10^{-35}$ cm²), far above the SIMP/ELDER band. (Numbers were not extracted.)

---

## 5. Thermal-relic target lines for $\bar\sigma_e$ and where the data are

### 5.1 Formulas
- Complex-scalar freeze-out through an $s$-channel $A'$ (p-wave): $y_{\rm WIMP}$ of ELDER Eq. (3.6) above, with $\bar\sigma_e=16\pi\alpha\mu_{\chi e}^2y/m_\chi^4$.
- Majorana: the target is scaled from the elastic-scalar line, "multiplied by a factor of $2(\mu^2_{\chi,e/n}/m_\chi^2)v_\chi^2$" (BRN 1707.04591, Sec. IV, text near Eq. 16).
  - BRN Eq. (16) converts nuclear to electron projections: $\bar\sigma_e=4(\mu_{\chi e}^2/\mu_{\chi N}^2)\sigma_N$.
- Pseudo-Dirac (inelastic): no elastic direct-detection signal if the splitting exceeds about 10s of eV (DS2016 Sec. V B).
- Asymmetric Dirac: a lower bound from CMB limits on the symmetric component (DS2016, $m_{A'}=3m_\chi$).
- Freeze-in (ultralight $A'$, $F_{\rm DM}=(\alpha m_e/q)^2$): a line in the $\bar\sigma_e$–$m$ plane (Essig et al. 2012; Dvorkin, Lin, Schutz; Chu et al.; see DS2016, Snowmass).
- ELDER: Eqs. (3.5) and (3.7) of 1706.05381, but see the warning in §3.2. SIMP: the band between ELDER and $y_{\rm WIMP}$.

### 5.2 Current status (2025–2026)
- **DAMIC-M, "Probing Benchmark Models of Hidden-Sector DM with DAMIC-M"**, arXiv:2503.14617, PRL 135, 071002 (2025). The data are 1.3 kg·day; they found 144 2$e^-$ candidates with 141.5 expected, and 1 4$e^-$ candidate with 0.071 expected.
  - Freeze-in is excluded for 3.5–490 MeV.
  - Complex-scalar freeze-out is excluded for **2.9–21.5 MeV (any DM fraction)**; only about 25 MeV remains viable once all constraints are combined.
  - Heavy-mediator limit **[fig-read]**: minimum about $7\times10^{-39}$ cm² near 10–20 MeV.
  - **Implication for SIMP/ELDER [my eval]:** the top of the SIMP band (which coincides with the scalar line) is now excluded for about 3–20 MeV. The ELDER line (about $3\times10^{-40}$ at 10 MeV) and most of the SIMP band remain open. It needs about 1–2 more decades of sensitivity, i.e. kg·yr-class exposure.
- SENSEI at SNOLAB: arXiv:2312.13342 (100.72 g·day; 55 2$e^-$ and 4 3$e^-$ events) and arXiv:2410.18716 (single-electron rate $(1.39\pm0.11)\times10^{-5}$ e$^-$/pix/day). Journal refs **[UNVERIFIED]**.
- Krnjaic, "Testing thermal-relic DM with a dark photon mediator", arXiv:2505.04626 (2025). The complex scalar is fully excluded except near the $m_{A'}\approx2m_\chi$ resonance; Majorana and pseudo-Dirac targets remain. Journal **[UNVERIFIED]**; OSTI 2568597.
- Han & Krnjaic, "New thermal-relic targets for sub-GeV DM direct detection", arXiv:2603.03444 (2026): targets for $A'$, $L_i-L_j$, $B-L$ and $B-3L_i$ mediators.
- Borah, Mahapatra, Sahu, Thounaojam, arXiv:2509.16319: light thermal DM models after DAMIC-M 2025.

### 5.3 Where numeric curves can be obtained
- **No public machine-readable SIMP/ELDER target curve was found.** I checked the arXiv ancillary files of 1706.05381, 1905.06348, 2203.08297, 1707.04591, 1608.08632, 2505.04626 and 2603.03444 (none have ancillary files), and GitHub repository search.
- `dtemps123/DarkMatterLimits` (cloned): `limit_data/eDM_*` has DAMIC 2019, SuperCDMS 2018, XENON1T 2019 and PandaX 2021 $F_{\rm DM}=1$ and $q^{-2}$ limits. It has **no thermal, SIMP or ELDER targets**.
- `xjw44/QuantumDMLimits`: nuclear-recoil limits only (Zenodo 10.5281/zenodo.21344219).
- `anafoguel/ReD-DeLiVeR`: computes relic abundances and thermal targets for user-defined vector-mediator DM. This could generate scalar, Majorana and pseudo-Dirac lines. Not inspected because the GitHub API was denied in this session.
- `temken/DaMaSCUS-CRUST`, `temken/DaMaSCUS-SUN`, and `verne` (Kavanagh, arXiv:1712.04901, PRD 97, 123013 (2018)) provide ceilings and attenuation.
- `tientienyu/QEdark` provides Si/Ge crystal form factors for rates.
- **Recommended route:**
  - Digitize ELDER Fig. 3 (1706.05381, page 13), or use the table in §3.2 as a coarse check.
  - Generate $y_{\rm WIMP}$ analytically, or numerically with ReD-DeLiVeR.
  - Cross-check against Snowmass 2203.08297 Fig. 2 (top left) and DAMIC-M 2503.14617 Fig. 2 (light-blue freeze-out and freeze-in lines).
  - The "Essig group website" and "DM limit plotter" sources were **not verified**.

---

## 6. Self-interaction, CMB and BBN constraints relevant to SIMPs

- **Bullet Cluster:** $\sigma/m<1.25$ cm²/g (68% CL). Randall, Markevitch, Clowe, Gonzalez, Bradač, arXiv:0704.0261, ApJ 679, 1173 (2008); the value is as quoted in Harvey et al.
- **72 colliding clusters:** $\sigma/m<0.47$ cm²/g (95% CL). Harvey, Massey, Kitching, Taylor, Tittley, arXiv:1503.07675, Science 347, 1462 (2015). This is the value used in ELDER Eq. (4.8).
- **Velocity dependence:** Kaplinghat, Tulin, Yu, arXiv:1508.03339, PRL 116, 041302 (2016). Dwarf-to-cluster fits favour $\sigma/m\sim$ few cm²/g at dwarf velocities, falling to about 0.1 at cluster velocities.
- **Consequences for SIMPs:**
  - SIMP and SIMPlest require $\sigma/m\lesssim1$ cm²/g, which pushes $m_\pi\gtrsim$ 100–300 MeV for pure $3\to2$.
  - Vector-meson semi-annihilation (Berlin et al.) and resonant $3\to2$ (Choi–Lee 1601.03566; Braat–Postma) relax this.
  - A 2026 axion-portal paper (arXiv:2609.11254) predicts $\sigma/m=0.20$ cm²/g at $m_\pi=140$ MeV, in an 82–169 MeV window. It argues that kinetic contact through a sub-GeV ALP is excluded, so the dark sector freezes out at its own temperature.
- **BBN/CMB:**
  - Sabti, Alvey, Escudero, Fairbairn, arXiv:1910.01649 (journal **[UNVERIFIED]**; probably JCAP 01 (2020) 004). BBN alone gives $m_\chi>0.4$ MeV at 2σ for any thermal species. BBN plus CMB gives **$m_\chi>3.7$ MeV** for electrophilic or neutrinophilic species. Future CMB experiments could reach 10–15 MeV.
  - This is consistent with the ELDER lower bound $m\gtrsim5$ MeV (Eq. 2.20 of 1706.05381).
- **CMB energy injection:** SIMP-to-SM annihilation through a dark photon is p-wave, hence harmless (SIMP Spectroscopy §4.3; ELDER §3.1). The scalar s-wave piece is suppressed by $(m_e/m_\chi)^2$.
  - Berlin et al. show that unstable pion components (the $G$-parity issue in $SU(N)$ models) can be strongly CMB-constrained unless the pions are stabilized.
- **Recent SIMP theory (2024–2026, arXiv listing):**
  - Lattice $Sp(4)$ dark-pion scattering: Dengler, Maas, Zierler, arXiv:2501.18368; Bennett et al., arXiv:2606.14546; finite-temperature $Sp(4)$, arXiv:2611.21493 and 2611.30493.
  - NLO chiral observables: Kolešová, Krichevskiy, Kulkarni, arXiv:2509.07102, JHEP 2026, 42. Unitarized ChPT: Watanabe, arXiv:2512.07339.
  - Bound states in SIMP sectors: Chu, Pradler, Samart, arXiv:2512.08517.
  - SIMPs during low-$T_{\rm RH}$ reheating: arXiv:2410.02871, 2406.17039, 2603.05590.
  - ALP electrophilic portal for pion DM: arXiv:2602.02678.
  - Dark pions at MoEDAL-MAPP: arXiv:2509.02821, JHEP 2026, 253.
  - Co-SIMP and 21-cm: arXiv:2510.21633.
  - None of these (titles and abstracts only) gives a new electron-recoil target band. **I found no 2024–2026 paper that specifically updates the SIMP/ELDER $\bar\sigma_e$ band against DAMIC-M/SENSEI data [search not exhaustive].**

---

## 7. Bottom line for Skipper-CCD sensitivity studies

1. **ELDER line** (minimum $\bar\sigma_e$ for thermal SIMP-type DM with a dark-photon portal) **[fig-read, 1706.05381 Fig. 3]**: about $5\times10^{-39}$ (3 MeV), $3\times10^{-40}$ (10 MeV), $10^{-41}$ (30 MeV), $6\times10^{-43}$ (100 MeV), $10^{-44}$ (about 260 MeV).
2. **SIMP band** = between the ELDER line and the complex-scalar freeze-out line (about $4\times10^{-38}$ at 10 MeV and $3\times10^{-40}$ at 100 MeV). It is physically restricted to about $5\lesssim m\lesssim200$ MeV (perturbative) or $\lesssim1$ GeV (unitarity).
3. DAMIC-M 2025 already excludes the top of the band for about 3–20 MeV. Kg·yr Si exposures (DAMIC-M full, SENSEI-100, Oscura) are needed to reach the ELDER line at 10–30 MeV. Below the Si gap-limited mass (about 1–2 MeV) cosmology excludes SIMPs anyway.
4. The overburden ceiling ($\gtrsim10^{-30}$ cm²) is irrelevant for these targets.
5. In the vector-meson (Berlin et al.) and Braat–Postma realizations the band is model dependent and can extend to GeV masses. The SIMP Spectroscopy realization at $m_\pi=300$ MeV gives $\bar\sigma_e\sim10^{-47}$–$10^{-40}$ cm² (only the top is reachable).

---

## References

1. Y. Hochberg, E. Kuflik, T. Volansky, J. G. Wacker, "The SIMP Miracle" (published title "Mechanism for Thermal Relic Dark Matter of Strongly Interacting Massive Particles" [from memory, UNVERIFIED]), Phys. Rev. Lett. 113, 171301 (2014), arXiv:1402.5143.
2. Y. Hochberg, E. Kuflik, H. Murayama, T. Volansky, J. G. Wacker, "The SIMPlest Miracle" (published title "Model for Thermal Relic Dark Matter of Strongly Interacting Massive Particles" [from memory, UNVERIFIED]), Phys. Rev. Lett. 115, 021301 (2015), arXiv:1411.3727.
3. H. M. Lee, M.-S. Seo, "Communication with SIMP dark mesons via Z′-portal", Phys. Lett. B 748, 316 (2015), arXiv:1504.00745.
4. S.-M. Choi, H. M. Lee, "SIMP dark matter with gauged Z3 symmetry", JHEP 09 (2015) 063, arXiv:1505.00960.
5. Y. Hochberg, E. Kuflik, H. Murayama, "SIMP Spectroscopy", JHEP 05 (2016) 090, arXiv:1512.07917.
6. E. Kuflik, M. Perelstein, N. Rey-Le Lorier, Y.-D. Tsai, "Elastically Decoupling Dark Matter", Phys. Rev. Lett. 116, 221302 (2016), arXiv:1512.04545.
7. E. Kuflik, M. Perelstein, N. Rey-Le Lorier, Y.-D. Tsai, "Phenomenology of ELDER Dark Matter", JHEP 08 (2017) 078, arXiv:1706.05381.
8. A. Berlin, N. Blinov, S. Gori, P. Schuster, N. Toro, "Cosmology and Accelerator Tests of Strongly Interacting Dark Matter", Phys. Rev. D 97, 055033 (2018), arXiv:1801.05805.
9. J. M. Cline, H. Liu, T. R. Slatyer, W. Xue, "Enabling Forbidden Dark Matter", Phys. Rev. D 96, 083521 (2017), arXiv:1702.07716.
10. S.-M. Choi, H. M. Lee, M.-S. Seo, "Cosmic abundances of SIMP dark matter", JHEP 04 (2017) 154, arXiv:1702.07860.
11. Y. Hochberg, E. Kuflik, R. McGehee, H. Murayama, K. Schutz, "SIMPs through the axion portal", Phys. Rev. D 98, 115031 (2018), arXiv:1806.10139.
12. Y. Hochberg, E. Kuflik, H. Murayama, "Twin SIMPs", Phys. Rev. D 99, 015005 (2019), arXiv:1805.09345.
13. A. Kamada, M. Yamada, T. T. Yanagida, "Strongly-interacting massive particle and dark photon in the era of intensity frontier", Phys. Rev. D 102, 075001 (2020), arXiv:2004.13966.
14. P. Braat, M. Postma, "SIMPly add a dark photon", JHEP 03 (2023) 216, arXiv:2301.04513.
15. R. Frumkin, E. Kuflik, I. Lavie, T. Silverwater, "Roadmap to Thermal Dark Matter Beyond the WIMP Unitarity Bound", Phys. Rev. Lett. 130, 171001 (2023), arXiv:2207.01635.
16. J. Smirnov, J. F. Beacom, "Co-SIMP Miracle", Phys. Rev. Lett. 125, 131301 (2020), arXiv:2002.04038.
17. A. Parikh, J. Smirnov, W. L. Xu, B. Zhou, "Scalar Co-SIMP Dark Matter: Models and Sensitivities", JHEP 2023, 91, arXiv:2302.00008.
18. T. Emken, R. Essig, C. Kouvaris, M. Sholapurkar, "Direct Detection of Strongly Interacting Sub-GeV Dark Matter via Electron Recoils", JCAP 09 (2019) 070, arXiv:1905.06348.
19. B. J. Kavanagh, "Earth scattering of superheavy dark matter: updated constraints from detectors old and new" (verne), Phys. Rev. D 97, 123013 (2018), arXiv:1712.04901.
20. H. An, M. Pospelov, J. Pradler, A. Ritz, "Directly Detecting MeV-scale Dark Matter via Solar Reflection", Phys. Rev. Lett. 120, 141801 (2018), arXiv:1708.03642.
21. T. Emken, "Solar reflection of light dark matter with heavy mediators", Phys. Rev. D 105, 063020 (2022), arXiv:2102.12483.
22. Y. Ema, F. Sala, R. Sato, "Light Dark Matter at Neutrino Experiments", Phys. Rev. Lett. 122, 181802 (2019), arXiv:1811.00520.
23. C. V. Cappiello, K. C. Y. Ng, J. F. Beacom, "Reverse Direct Detection: Cosmic Ray Scattering With Light Dark Matter", Phys. Rev. D 99, 063004 (2019), arXiv:1810.07705.
24. C. V. Cappiello, J. F. Beacom, "Strong New Limits on Light Dark Matter from Neutrino Experiments", Phys. Rev. D 100, 103011 (2019), arXiv:1906.11283.
25. T. Bringmann, M. Pospelov, "Novel direct detection constraints on light dark matter", Phys. Rev. Lett. 122, 171801 (2019), arXiv:1810.10543.
26. R. Essig, J. Mardon, T. Volansky, "Direct Detection of Sub-GeV Dark Matter", Phys. Rev. D 85, 076007 (2012), arXiv:1108.5383.
27. J. Alexander et al., "Dark Sectors 2016 Workshop: Community Report", arXiv:1608.08632 (2016).
28. M. Battaglieri et al., "US Cosmic Visions: New Ideas in Dark Matter 2017: Community Report", arXiv:1707.04591 (2017).
29. R. Essig et al., "Snowmass2021 Cosmic Frontier: The landscape of low-threshold dark matter direct detection in the next decade", arXiv:2203.08297 (2022).
30. DAMIC-M Collaboration (K. Aggarwal et al.), "Probing Benchmark Models of Hidden-Sector Dark Matter with DAMIC-M", Phys. Rev. Lett. 135, 071002 (2025), arXiv:2503.14617.
31. DAMIC-M Collaboration (K. Aggarwal et al.), "Daily Modulation Constraints on Light Dark Matter with DAMIC-M", arXiv:2511.13962 (2025).
32. DAMIC-M Collaboration (K. Aggarwal et al.), "Constraints on Sub-MeV Dark Matter from Solar Reflection with DAMIC-M", arXiv:2607.09352 (2026).
33. SENSEI Collaboration (P. Adari et al.), "SENSEI: First Direct-Detection Results on sub-GeV Dark Matter from SENSEI at SNOLAB", arXiv:2312.13342 (2023).
34. SENSEI Collaboration (I. M. Bloch et al.), "SENSEI at SNOLAB: Single-Electron Event Rate and Implications for Dark Matter", arXiv:2410.18716 (2024).
35. G. Krnjaic, "Testing Thermal-Relic Dark Matter with a Dark Photon Mediator", arXiv:2505.04626 (2025).
36. X. Han, G. Krnjaic, "New Thermal-Relic Targets for sub-GeV Dark Matter Direct Detection", arXiv:2603.03444 (2026).
37. D. Borah, S. Mahapatra, N. Sahu, V. S. Thounaojam, "Light thermal dark matter models in the light of DAMIC-M 2025 constraints", arXiv:2509.16319 (2025).
38. S. W. Randall, M. Markevitch, D. Clowe, A. H. Gonzalez, M. Bradač, "Constraints on the Self-Interaction Cross-Section of Dark Matter from Numerical Simulations of the Merging Galaxy Cluster 1E 0657-56", Astrophys. J. 679, 1173 (2008), arXiv:0704.0261.
39. D. Harvey, R. Massey, T. Kitching, A. Taylor, E. Tittley [5th author from memory], "The non-gravitational interactions of dark matter in colliding galaxy clusters", Science 347, 1462 (2015), arXiv:1503.07675.
40. M. Kaplinghat, S. Tulin, H.-B. Yu, "Dark Matter Halos as Particle Colliders", Phys. Rev. Lett. 116, 041302 (2016), arXiv:1508.03339.
41. N. Sabti, J. Alvey, M. Escudero, M. Fairbairn, "Refined Bounds on MeV-scale Thermal Dark Sectors from BBN and the CMB", arXiv:1910.01649 (journal [UNVERIFIED]).
42. N. Thongyoi, C. Pongkitivanichkul, "Relocating the SIMP Miracle in the Axion Portal", arXiv:2609.11254 (2026).
43. Y. Dengler, A. Maas, F. Zierler, "Scattering of SIMPlectic Dark Pions", arXiv:2501.18368 (2025).
44. H. Kolešová, D. Krichevskiy, S. Kulkarni, "NLO observables for QCD-like theories and application to pion dark matter", JHEP 2026, 42, arXiv:2509.07102.
45. X. Chu, J. Pradler, D. Samart, "On the existence of bound states in SIMP dark sectors", arXiv:2512.08517 (2025).
46. S.-M. Choi, H. M. Lee, "Resonant SIMP dark matter", arXiv:1601.03566 (journal not checked).
47. R. Essig, M. Fernandez-Serra, J. Mardon, A. Soto, T. Volansky, T.-T. Yu, "Direct Detection of sub-GeV Dark Matter with Semiconductor Targets", JHEP 05 (2016) 046 [journal from memory, UNVERIFIED], arXiv:1509.01598.
