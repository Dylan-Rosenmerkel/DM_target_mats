# Higgs-portal light dark matter (keV–GeV): models, cross sections, Migdal, constraints

Literature notes for the JHU Skipper-CCD program (DAMIC-M / SENSEI / Oscura). Compiled 2026-12-06.

**How this was sourced.** Equations were copied from the arXiv PDFs (text extracted with `pdftotext`).
Each one cites the paper and its equation number. Code statements come from a clone of
`github.com/tongylin/DarkELF` (HEAD of the default branch, cloned 2026-12-06). The file is
`darkelf/Migdal.py`, with a capital M; `migdal.py` does not exist. Two kinds of statement are flagged:
**[UNVERIFIED]** means I could not confirm it from the primary source, and **[INFERENCE]** means my own
derivation or estimate, not a quoted result. Notation: $v \simeq 246$ GeV, $s_\theta \equiv \sin\theta$.

---

## 0. Executive summary

- **Mediator couplings.** The light scalar $\phi$ picks up SM Yukawa couplings scaled by $s_\theta$:
  $g_f = (m_f/v)\,s_\theta$ (Krnjaic Eq. 4). For electrons, $g_e = 2.08\times10^{-6}\,s_\theta$.
  For nucleons, $g_N = f_N (m_N/v)\,s_\theta \approx 1.16\times10^{-3}\,s_\theta$
  (Bondarenko et al. Eq. 2.6 and text), with $f_N = 0.308(18)$ (Hoferichter et al. 2017).
- **Electrons are strongly suppressed.** $g_e/g_N = m_e/(f_N m_N) \approx 1.8\times10^{-3}$ **[INFERENCE, arithmetic]**.
  At fixed $g_\chi$, $\bar\sigma_e/\bar\sigma_n = (g_e/g_N)^2(\mu_{\chi e}/\mu_{\chi n})^2$. This is
  $\approx 4\times10^{-7}$ at $m_\chi = 1$ MeV, $8\times10^{-9}$ at 10 MeV, $10^{-10}$ at 100 MeV and
  $3\times10^{-12}$ at 1 GeV (heavy mediator) **[INFERENCE, arithmetic]**. A Si nucleus gains a further
  coherent $A^2 = 784$.
- **Consequence for Si CCDs.** Nuclear recoil and its ionization signal through the **Migdal effect** are
  the natural channels for Higgs-portal light DM. Direct electron scattering is only sub-leading. The
  rate is written with the energy-loss function $\mathrm{Im}[-1/\epsilon(k,\omega)]$
  (Knapen–Kozaczuk–Lin, PRL 127, 081805; Eq. 6).
- **Thermal-relic status.** Thermal freeze-out through $\chi\chi\to\phi^*\to f\bar f$ with
  $m_\phi > m_\chi$ is **ruled out** (Krnjaic 2016). **Secluded** freeze-out $\chi\chi\to\phi\phi$ with
  $m_\phi < m_\chi$ and p-wave annihilation (scalar coupling, fermion DM) is **still viable**. It is
  bounded below by thermalization ($g_\chi^2 s_\theta \gtrsim 2\times10^{-13}$; Krnjaic Eq. 26) and above
  by meson decays, supernovae, beam dumps and direct detection. Scalar DM, or a pseudoscalar coupling,
  gives s-wave annihilation, which the CMB excludes for $m_\chi \lesssim 1$–$10$ GeV.
- **DAMIC-M.** PRL 135, 071002 (2025), arXiv:2503.14617, sets Migdal limits on $\bar\sigma_n$ (heavy
  mediator). They are the strongest for DM–nucleus scattering at $m_\chi = 1$–$35$ MeV. The light-mediator
  Migdal limit is released only online.

---

## 1. Model Lagrangians

### 1.1 Krnjaic 2016: Dirac fermion DM plus a Higgs-mixed scalar (arXiv:1512.04119, PRD 94, 073009)

- **Portal operators.** Eq. (2): $\mathcal L_{\Phi,H} = (A_{\Phi H}\Phi + \lambda_{\Phi H}\Phi^2)H^\dagger H$.
  Diagonalizing after EWSB gives mass eigenstates $\phi$ (the mediator) and $h$.
- **DM coupling.** Eq. (3): $\mathcal L_{\phi,\rm DM} = \phi(g_\chi\bar\chi\chi + g'_\chi\bar\chi\gamma^5\chi)$.
  The benchmark sets $g'_\chi = 0$, because a parity-odd coupling gives s-wave annihilation that the
  CMB excludes (Sec. VII).
- **SM coupling.** Eq. (4): $\mathcal L_{\phi,\rm SM} = \phi\,s_\theta\sum_f \frac{m_f}{v}\bar f f$, with
  $g_f \equiv \frac{m_f}{v}s_\theta$.
- **Relic variable.** Eq. (6): $\kappa_f \equiv g_\chi^2 g_f^2 (m_\chi/m_\phi)^4$. Thermal relic through
  electrons needs Eq. (7): $\kappa_e \simeq 10^{-11}\,(0.1/\Omega_\chi h^2)(m_\chi/10\,\mathrm{MeV})^2$.
- **Direct annihilation is p-wave.** Eq. (5):
  $\sigma v(\chi\bar\chi\to f\bar f) = \frac{g_\chi^2 g_f^2 m_\chi^2 v_{\rm rel}^2}{8\pi(m_\phi^2-4m_\chi^2)^2}$.
- **Secluded annihilation is also p-wave.** Eq. (10):
  $\sigma v(\chi\bar\chi\to\phi\phi) = \frac{3 g_\chi^4 v_{\rm rel}^2}{128\pi m_\chi^2}$.
  This rate is independent of $\theta$.
- **Variations (Sec. VII).**
  - Majorana DM: changes are O(1).
  - Scalar DM: annihilation is s-wave, so the CMB excludes it below 10 GeV.
  - Asymmetric DM: the CMB is evaded, but direct annihilation is still excluded.
  - Inelastic DM: with a scalar mediator the elastic and inelastic pieces are comparable, so it is
    not an escape.

### 1.2 Matsumoto, Tsai, Tseng 2019 (arXiv:1811.03292, JHEP 07 (2019) 050)

- **Title.** "Light Fermionic WIMP Dark Matter with Light Scalar Mediator". The requested title,
  "Light thermal DM with Higgs portal", does not match a paper by these three authors.
- **Lagrangian.** Eq. (1), with Majorana $\chi$:
  $\mathcal L = \mathcal L_{SM} + \tfrac12\bar\chi(i\partial\!\!\!/ - m_\chi)\chi + \tfrac12(\partial\Phi)^2 - \tfrac{c_s}{2}\Phi\bar\chi\chi - \tfrac{c_p}{2}\Phi\bar\chi i\gamma_5\chi - V(\Phi,H)$.
- **Potential.** Eq. (2):
  $V_{\Phi H} = A_{\Phi H}\Phi H^\dagger H + \tfrac{\lambda_{\Phi H}}{2}\Phi^2 H^\dagger H$ and
  $V_\Phi = \mu_1^3\Phi + \tfrac{\mu_\Phi^2}{2}\Phi^2 + \tfrac{\mu_3}{3!}\Phi^3 + \tfrac{\lambda_\Phi}{4!}\Phi^4$.
- **SI cross section (micrOMEGAs form).** Eq. (18):
  $$\sigma_{SI} = c_s^2 s_\theta^2 c_\theta^2\,\frac{m_\chi^2 m_N^4 f_N^2}{\pi v_H^2 (m_\chi+m_N)^2}\left(\frac{1}{m_\phi^2}-\frac{1}{m_h^2}\right)^2.$$
- **Summary (Sec. 5).** "A very wide parameter region is still surviving at present in the region of
  10 MeV ≲ $m_\phi$ ≲ $m_\chi$." Relic density and kinetic equilibrium can both hold at very small
  $\theta$, because equilibrium can run through the $\phi\phi h$ ($\Phi^2|H|^2$) coupling. Direct
  detection matters most for $m_\chi \gtrsim 100$ MeV.
- **Follow-up.** Chen, Matsumoto, Tang, Tsai, Wu, arXiv:2403.02721 (JHEP 05 (2024) 281).
  - Same minimal model, now with $c_s$ and $c_p$ both nonzero.
  - Abstract: with pseudoscalar dominance (s-wave), the CMB makes "s-wave annihilation viable only for
    $m_\chi > 1$ GeV".
  - A nonzero $c_p$ weakens direct-detection constraints.
  - The broad allowed region is 10 MeV $< m_\chi \lesssim m_\phi$ at 2σ.

### 1.3 Evans, Gori, Shelton 2018, "Looking for the WIMP next door" (arXiv:1712.03974, JHEP 02 (2018) 100)

- **Model HSFO-HP: Majorana $\chi$ plus a real scalar $S$.** Eq. (5.1):
  $\mathcal L = \mathcal L_{\rm kin} - \tfrac12(yS)(\chi\chi + {\rm h.c.}) + \tfrac{\mu_s^2}{2}S^2 - \tfrac{\lambda_s}{4!}S^4 - \tfrac{\epsilon}{2}S^2|H|^2 - V(|H|)$.
  - A $Z_2$ symmetry ($S\to -S$, $\chi\to i\chi$) forbids a bare Majorana mass, so $m_\chi = y v_s$.
  - Mixing: $\tan\theta \approx \epsilon v_h v_s/(m_h^2 - m_s^2)$ (Eq. 5.6).
- **Mass-basis couplings.** Eq. (5.7) contains $-s_\theta\frac{m_f}{v_h}sf\bar f$ and
  $+\tfrac12 s_\theta y h(\chi\chi + {\rm h.c.})$.
- **Nucleon matrix element.** Eqs. (5.13)–(5.14):
  $f_N^{(s)} = \frac1A[Zf_p^{(s)}+(A-Z)f_n^{(s)}]$ and
  $f_n^{(s)} = \sum_{q}\langle n|\frac{m_q}{m_n}\bar qq|n\rangle = \frac29 + \frac79\sum_{q=uds}f^{(s)}_{n,q}$.
  The authors use $f_n \approx 0.293$ and $f_p \approx 0.291$.
- **DM–nucleon cross section.** Eq. (5.15), with $y$ the Majorana Yukawa:
  $$\sigma^0_{\chi n} \approx \frac{2y^2 s_\theta^2 f_n^{(s)2} m_n^2\mu_{n\chi}^2}{\pi v_h^2}\left(\frac{1}{m_s^2}-\frac{1}{m_h^2}\right)^2.$$
  - For $m_s \lesssim \mu_{\chi N}v$ the propagator's $E_R$ dependence must be kept. Eq. (5.12) has the
    factor $[1/(2m_N E_R + m_s^2) - 1/m_h^2]^2$.
- **Key results.**
  - The thermalization floor on $s_\theta$ comes from requiring $T_{HS} = T_{SM}$.
  - Direct detection already reaches this floor in places.
  - Fig. 11 states that CMB bound-state constraints exclude all $s_\theta$ in part of the plane for
    $T_{HS} = T_{SM}$.
  - The plots cover $m_\chi \gtrsim 1$ GeV. There is only a short discussion of sub-GeV targets
    **[only skimmed]**.

### 1.4 Bondarenko et al. 2020 (arXiv:1909.08632, JHEP 03 (2020) 118)

This is the most complete compilation for a Dirac $\chi$ coupled to a Higgs-mixed $S$.

- **Lagrangian.** Eq. (2.1): $\mathcal L = \tfrac12\partial_\mu S\partial^\mu S + \bar\chi(i\partial\!\!\!/ - m_\chi)\chi - g_\chi S\bar\chi\chi - V(S,H)$.
- **Potential.** Eq. (2.2): $V = A_{hs}SH^\dagger H + \lambda_{hs}S^2H^\dagger H + \mu_h^2H^\dagger H + \lambda_h(H^\dagger H)^2 + V(S)$.
- **Mass-basis couplings.** Eq. (2.3): $\mathcal L \supset -s_\theta\frac{m_f}{v}Sf\bar f - s_\theta g_\chi h\bar\chi\chi$.
- **Mixing angle.** Eq. (2.4): $\tan2\theta = 2A_{hs}v/(\mu_s^2 - 2\lambda_h v^2)$.
- **Nucleon Yukawa.** Eq. (2.6): $g_{n,p} = \frac{m_{n,p}}{v}s_\theta\left(\sum_{q=u,d,s}f_q + \tfrac29 f_G\right)$,
  giving $g_n \approx g_p \approx 1.16\times10^{-3}s_\theta$.
- **Conclusions.** The paper uses p-wave annihilation, which makes the CMB harmless. "Some regions
  remain safe … motivating … future direct detection experiments", which need low thresholds and
  better sensitivity near $m_\chi \sim 1$ GeV.

### 1.5 Knapen, Lin, Zurek 2017, "Light dark matter: models and constraints" (arXiv:1709.07882, PRD 96, 115021)

- **No dedicated Higgs-portal section.** The paper treats hadrophilic and leptophilic scalars
  separately, with real scalar DM.
- **Hadrophilic case.** Eq. (6): $\mathcal L \supset -\tfrac12 m_\chi^2\chi^2 - \tfrac12m_\phi^2\phi^2 - \tfrac12 y_\chi m_\chi\phi\chi^2 - y_n\phi\bar nn$.
  - The nucleon coupling from a top-quark coupling is Eq. (10): $y_n = -\frac{2m_n}{3bv}\epsilon \approx -2.6\times10^{-4}\epsilon$, with $b = 29/3$.
  - The top coupling is written $\epsilon\,\frac{m_t}{\sqrt2 v}\phi t\bar t$ (Eq. 8; normalization as printed).
- **Leptophilic case.** Eq. (42), with $-y_e\phi\bar ee$.
- **Higgs-mixing remark (Sec. III).** The leptophilic constraints "have significant overlap with Higgs
  mixing models ([Krnjaic])". In Higgs-mixing models the **stellar** constraints on the electron coupling
  "dominate over nucleon couplings despite the Yukawa coupling suppression."
- **Meson decays.** B→Kφ uses Eq. (16): $f_0(q) = 0.33(1-q^2/38\,{\rm GeV}^2)^{-1}$, the same form as
  Krnjaic Eq. (14).

### 1.6 Essig et al. 2016 (arXiv:1509.01598, JHEP 05 (2016) 046)

- **No Higgs-portal target.** Benchmarks are dark-photon models only (Sec. 2). Eq. (2.2) gives
  $\bar\sigma_e = 16\pi\mu_{\chi e}^2\alpha\epsilon^2\alpha_D/(m_{A'}^2+\alpha^2m_e^2)^2$, and Eq. (2.3)
  gives $F_{DM}$.
- **General definitions.** Eqs. (3.7)–(3.8):
  $|\mathcal M_{\rm free}(\vec q)|^2 \equiv |\mathcal M_{\rm free}(\alpha m_e)|^2|F_{DM}(q)|^2$ and
  $\bar\sigma_e \equiv \mu_{\chi e}^2|\mathcal M_{\rm free}(\alpha m_e)|^2/(16\pi m_\chi^2m_e^2)$.
  These are what a Higgs-portal $\bar\sigma_e$ should be mapped onto.

### 1.7 Other Higgs-portal / scalar-mediator model papers

- **Batell, Pospelov, Ritz.** arXiv:0906.5614, PRD 80, 095024 (2009). Fixed-target probes of the Higgs
  portal.
- **Batell, Freitas, Ismail, McKeen.** "Flavor-specific scalar mediators", arXiv:1712.10022, PRD 98,
  055026 (2018).
- **Batell et al.** "Probing light DM with a hadrophilic scalar mediator", arXiv:1812.05103, PRD 100,
  095020 (2019).
  - Neither Batell paper is pure Higgs mixing. Both relax the $m_f/v$ coupling hierarchy **[abstracts only]**.
- **Xu, Yang, Zhu.** arXiv:2410.20645 (2024). Higgs portal plus light SIDM.
  - Eq. (11): $g_N \approx \frac{m_p s_\theta}{v}f_p \approx 1.1\times10^{-3}s_\theta$ with $f_p \approx 0.3$.
  - Eq. (13): $g_e \approx \frac{m_e s_\theta}{v} = 2.077\times10^{-6}s_\theta$.
  - Conclusion: detectable electron recoil needs $s_\theta > 1$, so the electron channel is unphysical
    for the Higgs portal.

### 1.8 Direct (heavy-Higgs) portal

- **Scalar singlet DM $S$ with $\tfrac{\lambda_{hS}}{2}S^2|H|^2$.** Cline, Scott, Kainulainen, Weniger,
  arXiv:1306.4710, PRD 88, 055025 (2013).
  - Eq. (23): $\sigma_{SI} = \frac{\lambda_{hS}^2 f_N^2}{4\pi}\frac{\mu^2 m_n^2}{m_h^4 m_S^2}$.
  - Eq. (3), invisible width for $m_S < m_h/2$:
    $\Gamma_{\rm inv} = \frac{\lambda_{hS}^2v_0^2}{32\pi m_h}(1-4m_S^2/m_h^2)^{1/2}$.
- **Not viable sub-GeV.** Matsumoto et al. (1811.03292, Introduction) state that minimal scalar-WIMP
  Higgs-portal DM is already excluded by invisible-Higgs limits in this mass range.
  - **[INFERENCE]** For sub-GeV DM the $m_h^{-4}$ propagator makes $\sigma_{SI}$ hopelessly small.
  - **[INFERENCE]** Thermal freeze-out would need a $\lambda_{hS}$ that the $h\to SS$ bound forbids.
- **Fermion DM coupled directly to $h$.** In the mixing models the term $-s_\theta g_\chi h\bar\chi\chi$
  (Bondarenko Eq. 2.3) gives the $-1/m_h^2$ piece in Eqs. (5.15) and (18) above. It is negligible when
  $m_\phi \ll m_h$.
  - The same coupling drives $h\to\chi\bar\chi$. Bondarenko Sec. 4.1 uses BR(h→inv) < 0.19 and signal
    strength $\mu > 0.89$.
  - Current LHC numbers are tighter: BR(h→inv) ≲ 0.107 (ATLAS) and ≲ 0.15 (CMS) **[UNVERIFIED]**.

### 1.9 Nucleon Higgs coupling $f_N$

- **Definition.** Hoferichter, Klos, Menéndez, Schwenk, arXiv:1708.02245, PRL 119, 181803 (2017).
  - Eq. (1): $m_N f_q^N = \langle N|m_q\bar qq|N\rangle$.
  - Eq. (2), with heavy quarks integrated out:
    $f_N = \sum_{q=u,d,s,c,b,t}f_q^N = \frac29 + \frac79\sum_{q=u,d,s}f_q^N$.
  - Result: $f_N = 0.307(9)_{ud}(15)_s(5)_{\rm pert} = 0.307(18)$ for single-nucleon couplings.
  - Including two-nucleon (pion-exchange) currents gives $f_N = 0.308(18)$, the abstract value.
- **Earlier value.** Cline et al. 1306.4710 Eq. (15) gives $f_N = \frac29 + \frac79\sum_{u,d,s}f_q$,
  with numerical estimate $f_N = 0.30\pm0.03$ (Sec. on Higgs-nucleon coupling, $m_N = 0.946$ GeV).
- **Krnjaic's form.** Eq. (23):
  $$C_{\phi N} = \frac{\sqrt2\,s_\theta m_N}{v}\Big[\frac{6}{27}f^{(N)}_{TG} + \sum_{q=u,d,s}f^{(N)}_{Tq}\Big].$$
  - This uses $6/27 = 2/9$ and $f_{TG} = 1-\sum_q f_{Tq}$.
  - **[NOTE]** The $\sqrt2$ appears in the PDF as extracted. It is not present in the other
    references, which have $g_N = f_N m_N s_\theta/v$. Treat it as a convention or typo
    **[UNVERIFIED which]**.
- **Numbers used here.** $g_N = f_N m_N s_\theta/v = 1.17\times10^{-3}s_\theta$ for $f_N = 0.308$, and
  $g_e = m_e s_\theta/v = 2.075\times10^{-6}s_\theta$.

---

## 2. Reference cross sections and form factors

### 2.1 DM–nucleon

- **Krnjaic Eq. (22), heavy mediator:** $\sigma_{\chi N} = \frac{|C_{\phi N}|^2g_\chi^2\mu_{\chi N}^2}{\pi m_\phi^4}$.
  - Eq. (24), parametric: $\sigma_{\chi N} \sim 0.1\,\frac{m_N^2}{m_e^2}\frac{\mu_{\chi N}^2}{\pi m_\chi^4}(g_\chi g_e)^2\left(\frac{m_\chi}{m_\phi}\right)^4$.
  - Eq. (25): $\kappa_e \sim 10^{-15}\,(10^{-38}\,{\rm cm^2}/\sigma_{\chi N})^{-1}(m_\chi/{\rm GeV})^2$ (as printed).
- **Bondarenko Eq. (3.4):** $\sigma^{SI}_{\chi N}(Q^2=0) = \frac{g_\chi^2 g_N^2\mu_{\chi N}^2}{\pi m_S^4}$,
  with $g_N = Ag_p$.
  - Eq. (3.5), per proton:
    $$\sigma_{SI} = 1.7\times10^{-34}\,{\rm cm^2}\;g_\chi^2 s_\theta^2\left(\frac{m_S}{\rm GeV}\right)^{-4}\left(\frac{m_\chi}{\rm GeV}\right)^2\left(1+\frac{m_\chi}{m_p}\right)^{-2}.$$
  - Light-mediator rescaling, Eq. (3.6): $\sigma_{\chi N}(0) \simeq \tilde\sigma_{\chi N}(0)\,(m_S^2+Q_{\rm ref}^2)^2/m_S^4$.
- **DarkELF convention for scalar mediators.** Knapen, Kozaczuk, Lin, arXiv:2104.12786, PRD 105, 015014 (2022).
  - Eq. (11): $H = g_\chi\phi\bar\chi\chi + g_n\phi(\bar nn + \bar pp)$.
  - Eq. (12): $$\bar\sigma_n = \frac{\mu_{\chi n}^2 g_n^2 g_\chi^2}{\pi\,(q_0^2+m_\phi^2)^2},\qquad q_0 = m_\chi v_0.$$
  - Eq. (13): $F_{DM}(q) = \frac{q_0^2+m_\phi^2}{q^2+m_\phi^2}$.
  - **Higgs-portal map [INFERENCE]:** $g_n \to f_N m_N s_\theta/v$.
- **KLZ convention (real scalar DM, $\tfrac12 y_\chi m_\chi\phi\chi^2$).** Eq. (7):
  $\sigma_n \equiv \frac{\mu_{\chi n}^2}{4\pi}\frac{y_n^2y_\chi^2}{(m_\phi^2+v_{DM}^2m_\chi^2)^2}$, with $v_{DM} = 10^{-3}$.
  - $F^2 = 1$ for a heavy mediator and $F^2 = (v_{DM}m_\chi)^4/q^4$ for a light one.
  - **Factor of 4 [INFERENCE]:** $1/(4\pi)$ here against $1/\pi$ for Dirac fermion DM comes from the
    real-scalar normalization. Check conventions before comparing limits.
- **Essig–Pradler–Sholapurkar–Yu.** arXiv:1908.10881, PRL 124, 021801 (2020).
  - Eq. (8): $\frac{d\sigma}{dE_R} = \frac{\bar\sigma_n m_N}{2\mu_n^2v^2}[f_pZ+f_n(A-Z)]^2|F_{DM}(q)|^2|F_N(q)|^2$.
  - The reference momentum is **$q_0 = \alpha m_e$**, not $m_\chi v_0$. Eq. (9):
    $|F_{DM}|^2 = 1$ (contact), or $\left(\frac{m_V^2+q_0^2}{m_V^2+q^2}\right)^2$ (light mediator).
  - **Caveat:** light-mediator Migdal limits from different groups use different $q_0$, so they cannot
    be compared directly.

### 2.2 DM–electron

- **KKL dielectric paper.** Knapen, Kozaczuk, Lin, arXiv:2101.08275, PRD 104, 015031 (2021).
  - Eq. (7): $-\mathcal L \supset g_\chi\phi\bar\chi\chi + g_e\phi\bar ee \to g_\chi\phi n_\chi + g_e\phi n$, nonrelativistic.
  - Eq. (11): $$\bar\sigma_e = \frac{\mu_{\chi e}^2 g_e^2 g_\chi^2}{\pi\,[(\alpha m_e)^2+m_V^2]^2}.$$
  - Eq. (12): $F_{DM}(k) = \frac{m_V^2+\alpha^2m_e^2}{m_V^2+k^2}$.
  - "In the non-relativistic limit the scalar and vector mediators ought to give identical rates, up to
    the rescaling of the coupling constants."
- **DarkELF Eqs. (4)–(8).**
  - Eq. (4): $H = g_\chi\phi\bar\chi\chi + g_e\phi n$, where "φ could represent a scalar mediator or the
    time-like component of a vector mediator".
  - Eq. (7), rate:
    $$R = \frac{1}{\rho_T}\frac{\rho_\chi}{m_\chi}\frac{\bar\sigma_e\pi}{\mu_{\chi e}^2\alpha}\int d^3v f_\chi(v)\int\frac{d^3k}{(2\pi)^3}k^2|F_{DM}(k)|^2\int\frac{d\omega}{2\pi}\frac{1}{1-e^{-\beta\omega}}\mathrm{Im}\left[\frac{-1}{\epsilon(\omega,k)}\right]\delta\!\left(\omega+\frac{k^2}{2m_\chi}-\vec k\cdot\vec v\right).$$
- **KLZ leptophilic.** Eq. (43): $\bar\sigma_e \equiv \frac{\mu_{\chi e}^2}{4\pi}\frac{y_\chi^2y_e^2}{(m_\phi^2+\alpha^2m_e^2)^2}$ (real scalar DM).
- **Xu–Yang–Zhu.** Eq. (32): $\bar\sigma_e = \frac{g_\chi^2g_e^2\mu_{\chi e}^2}{4\pi(m_\phi^2+\alpha^2m_e^2)^2}$.
  - Eq. (33) keeps relativistic factors:
    $F = \frac{(m_\phi^2+q_0^2)^2(4m_e^2+q^2)(4m_\chi^2+q^2)}{(m_\phi^2+q^2)^2(4m_e^2+q_0^2)(4m_\chi^2+q_0^2)}$.
- **Light vs heavy summary [INFERENCE from the above].**
  - Electrons: $m_\phi \gg \alpha m_e \approx 3.7$ keV gives $F_{DM} = 1$; $m_\phi \ll \alpha m_e$ gives $F_{DM} = (\alpha m_e/q)^2$.
  - Nuclei: the scale is $q_0 = m_\chi v_0$ (DarkELF) or $\alpha m_e$ (EPSY).
  - For $m_\phi \gtrsim$ few MeV, the heavy-mediator ($F = 1$) limit applies in both channels for all
    sub-GeV $m_\chi$.
  - Light-mediator forms matter only for $m_\phi \lesssim$ 10–100 keV. There the stellar (RG/HB),
    solar and SN bounds on $s_\theta$ are extremely strong (Balaji et al. 2022: RG excludes
    $5.3\times10^{-13} < s_\theta < 0.39$ for $m_\phi < 392$ keV). So for the Higgs portal the
    **heavy-mediator form is the phenomenologically relevant one**.

### 2.3 Ratio and the Migdal implication

| $m_\chi$ | $\bar\sigma_e/\bar\sigma_n$ (heavy med., same $g_\chi$) | $\div A^2_{\rm Si}$ (784) |
|---|---|---|
| 1 MeV | $3.6\times10^{-7}$ | $4.6\times10^{-10}$ |
| 10 MeV | $7.5\times10^{-9}$ | $9.6\times10^{-12}$ |
| 100 MeV | $9.9\times10^{-11}$ | $1.3\times10^{-13}$ |
| 1 GeV | $3.5\times10^{-12}$ | $4.4\times10^{-15}$ |

- **Table basis [INFERENCE].** Computed from $(g_e/g_N)^2(\mu_{\chi e}/\mu_{\chi n})^2$ with $f_N = 0.308$
  and $v = 246.22$ GeV.
- **Comparison with Migdal [INFERENCE].** The Migdal penalty is the shake-off probability. DarkELF
  Fig. 5 shows $dP/d\omega \sim 10^{-3}$–$10^{-5}$ eV$^{-1}$ for $E_N = 100$ eV in Si at $\omega \sim$ 5–15 eV.
  That penalty is far smaller than the $10^{-8}$–$10^{-14}$ suppression of electron scattering.
- **Implication [INFERENCE].** For the Higgs portal, the Migdal ionization signal from nuclear recoil
  dominates over direct DM–electron scattering in a Si CCD for all $m_\chi$ where Migdal is kinematically
  open ($\omega \le \mu_{\chi N}v^2/2$, so $m_\chi \gtrsim$ few MeV for a 2e⁻ threshold).
  - This is the reverse of the dark-photon case. EPSY 1908.10881 state that "for a dark photon mediator,
    the dark matter–electron scattering rates dominate over the Migdal rates for dark matter masses
    below 100 MeV."
  - For $m_\chi \gtrsim 0.5$–1 GeV, elastic nuclear recoil above phonon/heat thresholds (CRESST,
    SuperCDMS) also competes. In a CCD (ionization-only, with a Lindhard-quenched NR signal), Migdal
    dominates below ~1 GeV.
- **Not found.** I did not find a paper that quotes this electron/nucleon ratio for the Higgs portal in
  exactly this form. Krnjaic Eq. (24) carries the same physics through $(m_N/m_e)^2$.

---

## 3. Migdal effect in semiconductors

### 3.1 Knapen, Kozaczuk, Lin, PRL 127, 081805 (2021), arXiv:2011.09496

- **Setup.**
  - Contact DM–nucleus interaction $H_\chi = (2\pi b_\chi/m_\chi)\delta(\mathbf r_\chi - \mathbf r_N)$,
    with $\sigma_N = 4\pi b_\chi^2 = A^2\sigma_n$.
  - The electron–ion interaction is screened by the microscopic dielectric function and uses an ionic
    charge $Z_{\rm ion}(k)$ (nucleus plus core electrons) taken from tabulated ionic form factors.
  - Eq. (2): $H_e = -4\pi\alpha\sum_K\int\frac{d^3k}{(2\pi)^3}\frac{Z_{\rm ion}(|\mathbf k+\mathbf K|)\,e^{i(\mathbf r-\mathbf r_N)\cdot(\mathbf k+\mathbf K)}}{\epsilon_{KK}(\mathbf k,\omega)\,|\mathbf k+\mathbf K|^2}$.
- **Full result.** Eq. (3), impulse approximation with plane-wave intermediate and final ion states:
  $$\frac{d\sigma}{d\omega} = \frac{2\pi^2A^2\sigma_n}{m_\chi^2 v_\chi}\int\!\frac{d^3q_N}{(2\pi)^3}\frac{d^3p_f}{(2\pi)^3}\sum_K\int\!\frac{d^3k}{(2\pi)^3}\,\delta(E_i-E_f-\omega-E_N)\,F(\mathbf p_i-\mathbf p_f-\mathbf q_N-\mathbf k-\mathbf K)\,\frac{4\alpha Z_{\rm ion}^2(|\mathbf k+\mathbf K|)}{|\epsilon_{KK}(\mathbf k,\omega)|^2}\left[\frac1\omega-\frac{1}{\omega-\mathbf q_N\cdot(\mathbf k+\mathbf K)/m_N}\right]^2\mathrm{Im}[\epsilon_{KK}(\mathbf k,\omega)].$$
  - The bracketed electron sum is identified with $\mathrm{Im}\,\epsilon$ in RPA.
  - $\mathrm{Im}\,\epsilon/|\epsilon|^2 = \mathrm{Im}[-1/\epsilon]$, which is the ELF.
- **Harmonic-crystal ion form factor.** Eq. (4):
  $F(\mathbf p) = \left(\frac{4\pi}{m_N\bar\omega}\right)^{3/2}\exp\!\left(-\frac{|\mathbf p|^2}{2m_N\bar\omega}\right)$,
  with $\bar\omega$ the DOS- and Bose-averaged phonon frequency.
  - The PDF shows exponent 3/4 in the prefactor for the amplitude-level $F$. DarkELF Eq. (14) writes
    $F(q) = (4\pi/\Delta^2)^{3/4}e^{-q^2/2\Delta^2}$, with $\Delta = \sqrt{m_N\bar\omega_{ph}}$.
- **Soft limit.** Eq. (1), valid for $|\mathbf q_N\cdot\mathbf k| \ll m_N\omega$ and $k \ll q_N$:
  $\frac{d\sigma_{\rm ion}}{dE_Nd\omega} \approx \frac{d\sigma_{\rm el}}{dE_N}\frac{dP(E_N)}{d\omega}$.
  - Eqs. (5)–(6), with $\mathbf v_N = \mathbf q_N/m_N$:
    $$\boxed{\frac{dP}{d\omega} = 4\alpha\int\frac{d^3k}{(2\pi)^3}\,Z_{\rm ion}^2(k)\,\frac{|\mathbf v_N\cdot\mathbf k|^2}{\omega^4\,k^2}\,\mathrm{Im}\!\left[\frac{-1}{\epsilon(\mathbf k,\omega)}\right]}$$
  - Eq. (6) "is only valid for k in the first Brillouin zone". Appendix A has the full expressions.
- **Validity.**
  - The impulse approximation holds for $q_N \gtrsim \sqrt{2m_N\bar\omega}$, so $m_\chi \gtrsim 70$ MeV.
  - The soft limit is valid for 50 MeV ≲ $m_\chi$ ≲ 1 GeV and $\omega \gtrsim$ eV.
  - Plasmon production is the resonant part of the Migdal rate and is subleading for standard-halo DM.
- **Atomic comparison.** Eq. (9) is the atomic dipole form:
  $\frac{dP}{d\omega} \approx \left(\frac{4\pi Z_N\alpha}{\omega^2}\right)^2\sum_{i,f}\int\frac{d^3k}{(2\pi)^3}\left|\frac{\mathbf v_N\cdot\mathbf k}{k^2}\langle f|e^{i\mathbf k\cdot\mathbf r}|i\rangle\right|^2\delta(E_i+\omega-E_f)$.
  - The boost argument (Eq. 7) fails in a crystal.
  - The semiconductor rate is much larger than the isolated-atom rate.
- **Rate.** $dR/d\omega = N_T n_\chi\int d^3v_\chi f(v_\chi)v_\chi\,d\sigma/d\omega$, with
  $\rho_\chi = 0.4$ GeV/cm³, $v_{\rm esc} = 500$ km/s and $v_e = 240$ km/s. The ELF comes from GPAW.

### 3.2 DarkELF, arXiv:2104.12786 (PRD 105, 015014), Sec. IV

- **Full rate.** Eq. (10), monatomic target:
  $$R = \frac{8\pi^2Z_{\rm ion}^2\,\alpha A^2\rho_\chi\bar\sigma_n}{m_Nm_\chi\mu_{\chi n}^2}\int d^3v f_\chi\int d\omega\int\frac{d^3q_N}{(2\pi)^3}\frac{d^3p_f}{(2\pi)^3}\frac{d^3k}{(2\pi)^3}\frac{1}{k^2}\left[\frac1\omega-\frac{1}{\omega-\frac{\mathbf q_N\cdot\mathbf k}{m_N}}\right]^2\mathrm{Im}\!\left[\frac{-1}{\epsilon(\mathbf k,\omega)}\right]|F_{DM}(\mathbf p_i-\mathbf p_f)|^2|F(\mathbf p_i-\mathbf p_f-\mathbf q_N-\mathbf k)|^2\delta(E_i-E_f-E_N-\omega).$$
  - $\bar\sigma_n$ and $F_{DM}$ are from Eqs. (12)–(13); the scalar-mediator definition is in §2.1.
- **Soft limit plus isotropy.**
  - Eq. (15): $\frac{dR}{dE_Nd\omega} \approx \frac{\rho_\chi}{m_Nm_\chi}\int d^3v\,vf_\chi(v)\frac{d\sigma_{qe}}{dE_N}\frac{dP}{d\omega}$.
  - Eqs. (17)–(18): $$\frac{dP}{d\omega} = \frac{4\alpha Z_{\rm ion}^2}{\omega^4}\int\frac{d^3k}{(2\pi)^3}\frac{|\mathbf v_N\cdot\mathbf k|^2}{k^2}\mathrm{Im}\!\left[\frac{-1}{\epsilon}\right] = \frac{4\alpha Z_{\rm ion}^2}{3\pi^2\omega^4}\frac{E_N}{m_N}\int dk\,k^2\,\mathrm{Im}\!\left[\frac{-1}{\epsilon(k,\omega)}\right],$$
    using $v_N^2 = 2E_N/m_N$.
- **Factorization.**
  - Eqs. (19)–(21): $I(\omega) \equiv \frac{1}{E_N}\frac{dP}{d\omega}$, $J(v,\omega) \equiv \int dE_N E_N\frac{d\sigma_{qe}}{dE_N}$,
    and $\frac{dR}{d\omega} \approx \frac{\rho_\chi}{m_Nm_\chi}I(\omega)\int d^3v\,vf_\chi(v)J(v,\omega)$.
- **Free-ion closed form.** Eq. (22):
  $J = \frac{A^2\bar\sigma_n}{8v^2m_N\mu_{\chi n}^2}(q_0^2+m_\phi^2)^2\left[\log\frac{q_+^2+m_\phi^2}{q_-^2+m_\phi^2} - \frac{m_\phi^2}{q_+^2+m_\phi^2} + \frac{m_\phi^2}{q_-^2+m_\phi^2}\right]$.
  - Eq. (23): $q_\pm = v\mu_{\chi N}\left(1\pm\sqrt{1-\frac{2\omega}{v^2\mu_{\chi N}}}\right)$. The lower limit
    is raised to $\sqrt{2m_NE_N^{\rm th}}$.
- **Mediator limits.** Eqs. (24)–(25):
  - Heavy mediator: $J_\infty = \frac{A^2\bar\sigma_n}{16v^2m_N\mu_{\chi n}^2}(q_+^4-q_-^4)$.
  - Light mediator: $J_0 = \frac{A^2\bar\sigma_n q_0^4}{4v^2m_N\mu_{\chi n}^2}\log\frac{q_+}{q_-}$.
- **Recoil threshold.** The default is $E_N^{\rm th} = 4\bar\omega_{ph}$, below which the impulse and
  free-ion approximations fail.
  - The impulse approximation is valid for $E_N \gg \bar\omega_{ph}$.
  - DarkELF excises $E_N < E_N^{\rm th}$.
  - The light-mediator rate is more sensitive to this cut and is "a conservative estimate".

### 3.3 DarkELF code (`darkelf/Migdal.py`, cloned 2026-12-06)

- **`dPdomegadk(omega,k,En,...)`, soft limit.**
  - Implements `2*alphaEM*Zion_k(k)**2*vN**2/(3*pi**2*omega**4) * k**2 * elf(omega,k)`, with
    `vN = sqrt(2 En/mN)`.
  - This equals $\frac{2\alpha Z_{\rm ion}^2(k)v_N^2}{3\pi^2\omega^4}k^2\,\mathrm{Im}[-1/\epsilon]$, which
    is Eq. (18) with $v_N^2 = 2E_N/m_N$. $Z_{\rm ion}(k)$ is used when `Zionkdependence=True` and the
    table is loaded; otherwise a constant `Zion` is used.
- **`dPdomega`.** Integrates over $\log k$ from $k = 1$ eV to `kcut` (default: the grid's `kmax`).
  `method="Ibe"` instead uses the atomic FAC tables (Ibe et al. 1707.07258, prefactor from their Eq. 91).
- **`_J(v,omega,approximation,Enth,sigma_n)`.**
  - Prefactor `2 pi^2 A^2 sigma_n/(v mu_xn^2)`.
  - `"free"`: closed form, Eq. (22), switching to the heavy limit $(q_{\max}^4 - q_{\min}^4)/(32\pi^2m_Nv)$
    when `mMed > 10 v mX`.
  - `"impulse"`: numerical $q$-integral with $\Delta = \sqrt{\bar\omega m_N}$, Gaussian and erf terms,
    and the nuclear mediator form factor `Fmed_nucleus_SI(q)**2`.
- **`dRdomega_migdal(...)`.**
  - Formula: `rhoX/(mN*mX) * I(omega) * ∫_{vmin}^{vesc+ve} v f(v) J(v,omega) dv`, with
    `vmin = sqrt(2 omega/mu_xN)`.
  - Defaults: `Enth = 4*ombar`, `approximation="free"`.
  - Units: counts/kg/yr/eV.

### 3.4 Other formalisms and cross-checks

- **Essig, Pradler, Sholapurkar, Yu.** PRL 124, 021801 (2020), arXiv:1908.10881.
  - Isolated atoms, Eqs. (1)–(4): the Migdal probability maps onto the DM–electron ionization form
    factor evaluated at $q_e = (m_e/m_N)q$. In particular
    $\frac{dp_{nl\to E_e}}{d\ln E_e} = \frac{\pi}{2}|f^{\rm ion}_{nl}(p_e,q_e)|^2$ (Eq. 4).
  - Factorization: $\frac{d\sigma}{dE_RdE_e} \simeq \frac{d\sigma}{dE_R}\times\frac{1}{2\pi}\frac{dp_{nl\to E_e}}{dE_e}$ (Eq. 7).
  - First Si-crystal estimate from the crystal form factor, giving Migdal limits from SENSEI
    prototype data down to 500 keV.
  - KKL (2011.09496) and DarkELF Fig. 5 show that boosting a crystal is not equivalent to their
    approach. The EPSY Si curve is shown for comparison.
- **Liang, Mo, Zheng, Zhang.** "Describing the Migdal effect with a bremsstrahlung-like process and
  many-body effects", arXiv:2011.13352, PRD 104, 056009 (2021).
  - Derived simultaneously with KKL. Also in terms of the dielectric response.
- **Liang, Zhang, Zheng, Zhang.** Diamond with Wannier functions, arXiv:1912.13484, PRD 102, 043007 (2020).
- **Berghaus, Esposito, Essig, Sholapurkar.** arXiv:2210.06490, JHEP 01 (2023) 023.
  - An EFT extends Migdal in semiconductors to small $q_N$, where the plane-wave (impulse)
    approximation fails, down to $m_\chi \gtrsim 1$ MeV.
  - The result is expressed through the ELF and the phonon dynamic structure factor.
  - Because of sum rules, the inclusive rate and the electron spectrum are well captured by free ions.
  - **DAMIC-M 2025 computes its Migdal rates with this method** (ref. [87]), using the DarkELF
    dielectric table.
- **Dolan, Kahlhoefer, McCabe.** arXiv:1711.09906, PRL 121, 101801 (2018). Earlier atomic Migdal for
  sub-GeV DM.

---

## 4. In-medium effects for a scalar coupled to electrons

### 4.1 Gelmini, Takhistov, Vitagliano, PLB 809, 135779 (2020), arXiv:2006.13909

- **Coupling.** Eq. (1): $\mathcal L \supset \tfrac12(\partial\phi)^2 - \tfrac12m_\phi^2\phi^2 + \sum_f g_{\phi f}\phi\bar ff$.
  The scalar mixes with the longitudinal plasmon.
- **Scalar DM absorption.**
  - Self-energy, Eq. (7): $\Pi_\phi = \Pi^{\phi\phi} - \frac{(\Pi^{A\phi})^2}{\Pi^{AA}-m_\phi^2}$.
  - Rate, Eq. (8): $\Gamma^\phi_{\rm abs} = f_\phi\frac{g^2}{e^2}k^2\omega^2\frac{\Gamma_L}{(\omega^2-\omega_p^2)^2+(\omega\Gamma_L)^2}$.
  - Effective coupling, Eq. (9): $g_{\rm eff}^2 = g^2\frac{m_\phi^4}{(m_\phi^2-\omega_p^2)^2+(m_\phi\Gamma_L)^2}$.
  - The authors say this is "just like in the case of dark photon DM".
- **Scalar-mediated scattering.**
  - Eq. (13): $g_{\rm eff} = g\,q^2/(q^2-\Pi_L)$.
  - Amplitude, Eq. (14): $g_{DM}g\,\bar u_{DM}u_{DM}\frac{1}{K^2-m_\phi^2}\frac{q^2}{q^2-\Pi_L}\bar u_eu_e$.
  - This "coincides with the dark photon mediated scattering amplitude … if we replace $g \to e$".
  - **So the scalar mediator sees the same screening ($1/\epsilon$) as the dark photon.**

### 4.2 Knapen, Kozaczuk, Lin, PRD 104, 015031 (2021), arXiv:2101.08275

- **Scattering.** Confirmed in the dielectric formalism.
  - Scalar and vector (time-like) mediators both couple to the electron number density $n$, Eq. (7).
  - The rate is governed by $S(\omega,k) \propto \mathrm{Im}[-1/\epsilon(\omega,k)]$ (DarkELF Eq. 6):
    $S(\omega,k) = \frac{k^2}{2\pi\alpha}\frac{1}{1-e^{-\beta\omega}}\mathrm{Im}\frac{-1}{\epsilon}$.
  - The $1/|\epsilon|^2$ screening "should apply to scalars too". It reduces Si/Ge rates by a factor of
    a few at low $\omega$, more for a light mediator.
- **Answer: in scattering the scalar mediator sees the loss function $\mathrm{Im}[-1/\epsilon]$, the
  same as the dark photon.**
- **Migdal is mediator-independent [INFERENCE].** The ELF enters through the ion–electron Coulomb
  interaction, so the same $\mathrm{Im}[-1/\epsilon]$ applies whatever the DM–nucleus mediator is.
  - For the Higgs portal, $\phi$ also couples directly to electrons.
  - An interference between "DM–nucleus plus Coulomb shake-off" and "DM–electron through $\phi$"
    amplitudes is possible in principle. It should be negligible given $g_e/(Ag_N) \sim 10^{-4}$–$10^{-5}$
    **[UNVERIFIED; no paper found treating it]**.

### 4.3 Scalar DM absorption: not screened at leading order

Mitridate, Trickle, Zhang, Zurek, "Dark matter absorption via electronic excitations",
arXiv:2106.12586, JHEP 09 (2021) 123. This applies if $\phi$ itself is the DM, e.g. a Higgs-mixed
relaxion or modulus.

- **Coupling.** $\mathcal L_{\rm int} = g\phi\bar\psi\psi$, with $g = d_{\phi ee}\sqrt{4\pi}\,m_e/M_{\rm Pl}$ (Eq. 3).
  - Higgs-mixed scalar **[INFERENCE]**: $g = s_\theta m_e/v$.
- **Leading-order operator is q-suppressed.** The NR expansion, Eq. (18), gives
  $g\phi\psi^\dagger_+\psi_+ + \frac{g}{8m_e^2}\phi\,\psi_+^\dagger\overleftrightarrow\nabla^2\psi_+ + \dots$.
  - The LO term couples to the charge density. Its matrix elements vanish as $q\to0$ ($\rho = \mathbf q\cdot\mathbf J/\omega$).
- **General rate.** Eq. (55):
  $$R_{\rm scalar} = -d_{\phi ee}^2\frac{4\pi m_e^2}{M_{\rm Pl}^2}\frac{\rho_\phi}{\rho_T}\frac{1}{m_\phi^2}\mathrm{Im}\left[\Pi_{\bar v^2,\bar v^2} + \frac{e^2}{q^2}\frac{(1-\frac{e^2}{q^2}\Pi_{\bar v^2,1})(1-\frac{e^2}{q^2}\Pi_{1,\bar v^2})}{1-\frac{e^2}{q^2}\Pi_{1,1}}\right]$$
  (structure as extracted; check the PDF for exact placement of factors).
- **Dominant term.** Eq. (56):
  $$R_{\rm scalar} \simeq -d_{\phi ee}^2\frac{4\pi m_e^2}{M_{\rm Pl}^2}\frac{\rho_\phi}{\rho_T}\frac{1}{m_\phi^2}\mathrm{Im}\,\Pi_{\bar v^2,\bar v^2} = -g^2\frac{\rho_\phi}{\rho_T}\frac{1}{m_\phi^2}\mathrm{Im}\,\Pi_{\bar v^2,\bar v^2}.$$
  - Here $\bar v^2 \equiv \tfrac12 v^jv^j$ is the electron velocity-squared operator (Eq. 51).
  - This term "is not directly proportional to the photon absorption rate and is unscreened".
  - It was "overlooked in several previous calculations of scalar DM absorption [incl. Gelmini et al.]".
- **Scope.** LO screening suppression is specific to NR absorption, $q \ll \omega$. For scalar-mediated
  scattering ($q \gg \omega$) the LO $\phi\psi^\dagger\psi$ operator dominates and screening applies, as
  in §4.1–4.2.
- **Dark-photon comparison.** Eqs. (39)–(40):
  $R_{\rm vector} = -\kappa^2\frac{\rho_\phi}{\rho_T}\mathrm{Im}\frac{1}{\epsilon} = \kappa^2\frac{\rho_\phi}{\rho_T}\frac{\sigma_1}{|\epsilon|^2m_\phi}$, at $\omega = m_\phi$, $q = 0$.
  - $1/|\epsilon|^2 = m_\phi^4/[(m_\phi^2-{\rm Re}\Pi_L)^2+({\rm Im}\Pi_L)^2]$ (Eq. 41) is the in-medium
    suppression the scalar avoids.
  - DarkELF `absorption.py` implements the dark-photon rate as `kappa**2 * rhoX/rhoT * elf(mX, mX)` and
    has **no scalar absorption routine**.

---

## 5. Constraints on the Higgs-mixed mediator and thermal-relic viability

### 5.1 Rare meson decays

- **Effective FCNC operators (Krnjaic).**
  - Eq. (12): $\mathcal L_{FCNC} \supset (C_{sb}\bar s_Lb_R + C_{sd}\bar s_Ld_R)\phi$.
  - Eq. (13): $C_{sb} = \frac{3g_W^2m_bm_t^2V_{ts}^*V_{tb}}{64\pi^2m_W^2v}s_\theta = 6.4\times10^{-6}s_\theta$.
  - Eq. (19): $C_{sd} = \frac{3g_W^2m_sm_t^2V_{ts}^*V_{td}}{64\pi^2m_W^2v}s_\theta = 1.2\times10^{-9}s_\theta$.
- **B → Kφ.**
  - Eq. (14): $\Gamma_{B\to K\phi} = \frac{|C_{sb}|^2f_0(m_\phi)^2}{16\pi m_B^3}\left(\frac{m_B^2-m_K^2}{m_b-m_s}\right)^2\xi(m_B,m_K,m_\phi)$.
  - Eq. (15): $\xi(a,b,c) = \sqrt{(a^2-b^2-c^2)^2-4b^2c^2}$.
  - $f_0(q) = 0.33(1-q^2/38\,{\rm GeV}^2)^{-1}$.
  - Eq. (16): ${\rm Br}(B^+\to K^+\phi) \approx 1.5\,s_\theta^2$.
- **K → πφ.** Eq. (18) has the same form with $f_0 \approx 1$. Eq. (20): ${\rm Br}(K^+\to\pi^+\phi) \approx 6.7\times10^{-3}s_\theta^2$.
  - E787/E949 then gives $s_\theta^2 \lesssim 2.5\times10^{-8}$ for invisible φ.
- **Experiments.**
  - **NA62** $K^+\to\pi^+\nu\bar\nu$ (2016–18): BR $= 10.6^{+4.0}_{-3.4}\times10^{-11}$, plus limits on
    BR($K^+\to\pi^+X$) for (pseudo)scalar $X$. arXiv:2103.15389, JHEP 06 (2021) 093.
  - **Later NA62 data** (2021–22 runs, arXiv:2412.12015) **[UNVERIFIED: not opened]**.
  - **KOTO** $K_L\to\pi^0\nu\bar\nu$ gives $s_\theta \lesssim 6.5\times10^{-4}$ for $m \lesssim 400$ MeV,
    as quoted in a search summary of the Higgs-portal literature **[UNVERIFIED in primary KOTO paper]**.
  - **Dev–Mohapatra–Zhang:** a scalar near 100 MeV with $s_\theta \sim 3\times10^{-4}$ could explain the
    old KOTO excess.
- **LHCb.** Displaced or prompt $B\to K^{(*)}\phi(\to\mu\mu)$ give the strongest bounds for $2m_\mu < m_\phi < m_B-m_K$.
  - Papers: arXiv:1508.04094 (PRL 115, 161802) and arXiv:1612.07818 (PRD 95, 071101).
  - Ovchynnikov, Schmidt, Schwetz (arXiv:2306.09508) say these "provide the strongest constraints on the
    mixing of a light scalar with the Higgs boson for GeV-scale masses". They weaken if φ has an
    invisible width (e.g. φ→χχ when $m_\phi > 2m_\chi$). That case is probed by $B\to K+{\rm inv}$.
- **Belle II.** Evidence for $B^+\to K^+\nu\bar\nu$, arXiv:2311.14647 (PRD 109, 112006): BR $= (2.3\pm0.7)\times10^{-5}$, about 3σ above SM.
  - McKeen, Ng, Tuckler (arXiv:2312.00982) fit it with an invisibly decaying Higgs-mixed scalar,
    $m_K < m_\phi < m_B$ and $s_\theta \approx 6\times10^{-6}$ (abstract and search summary).
- **Hadronic decay widths.** Winkler, arXiv:1809.01876, PRD 99, 015018 (2019).
  - A dispersive analysis of GeV-scalar decay widths resolves orders-of-magnitude disagreements and
    updates CHARM, LHCb and other limits.
  - Use it for φ lifetimes. Krnjaic Eq. (9) uses an older interpolation.

### 5.2 Beam dumps

- **CHARM** (400 GeV p on Cu). Krnjaic Fig. 4 uses the reinterpretation of his ref. [29]. Bondarenko
  uses the reinterpretation in their ref. [105] and the updated widths of Winkler 2018.
- **LSND.** Foroughi-Abari & Ritz, arXiv:2004.14515, PRD 102, 035015 (2020).
  - Proton bremsstrahlung dominates production.
  - LSND gives the strongest limits in two mass windows inside roughly 100–350 MeV, for φ→ee and μμ
    below the dipion threshold (abstract and search summary).
- **Future.** SHiP and MATHUSLA (Bondarenko Sec. 4.2).

### 5.3 SN1987A and stars

- **Krnjaic (order of magnitude).** $Q_\phi \sim C_{\phi N}^2 p_F^{11}T^4/m_\pi^4$ with a finite-mass
  correction, requiring $P_{\rm esc}Q_\phi V_{SN} \lesssim 10^{53}$ erg/s (Eqs. 34–37).
- **Dev, Mohapatra, Zhang.** arXiv:2005.00490, JCAP 08 (2020) 003. $NN\to NNS$ with nucleon and pion
  couplings excludes only $3.9\times10^{-7} < s_\theta < 7.0\times10^{-6}$, for $m_\phi \lesssim 147$ MeV
  (v3 abstract).
- **Balaji, Dev, Silk, Zhang.** arXiv:2205.01669, JCAP 12 (2022) 024. Updated limits:
  - SN1987A: $1.0\times10^{-7} \lesssim s_\theta \lesssim 3.0\times10^{-5}$ for $m_\phi \le 219$ MeV.
  - Sun: $1.5\times10^{-12} < s_\theta < 1$ for $m_\phi \le 45$ keV.
  - RG: $5.3\times10^{-13} < s_\theta < 0.39$ ($\le 392$ keV).
  - WD: $2.8\times10^{-18} < s_\theta < 1.8\times10^{-4}$ ($\le 290$ keV).
- **2026 updates.** Gamma rays from SN1987A (arXiv:2603.08695) and improved SN bounds (arXiv:2603.04513)
  **[UNVERIFIED: search snippets only]**.

### 5.4 BBN, $N_{\rm eff}$, CMB

- **BBN lifetime.**
  - Krnjaic demands $\tau_\phi \lesssim 1$ s.
  - Eq. (27), as printed: $\Gamma(\phi\to f\bar f) = s_\theta^2\frac{G_Fm_f^2m_\phi}{4\sqrt2\pi}\left(1-\frac{4m_\chi^2}{m_\phi^2}\right)^{3/2}$.
    The PDF has $m_\chi$ inside the bracket, presumably a typo for $m_f$. The $\pi$ in the denominator
    is not cleanly extracted **[UNVERIFIED]**.
  - Fradette & Pospelov (arXiv:1706.01920, PRD 96, 075033) require $\tau_S < 0.1$ s for
    $2m_\mu < m_S < m_h/2$, relaxing to about 1 s below $2m_\mu$. The driver is hadronic decays raising $n/p$.
- **Freeze-in "cosmological beam dump".** Fradette, Pospelov, Pradler, Ritz, arXiv:1812.07585, PRD 99, 075004 (2019).
  - Applies to scalars that never thermalize.
  - X-ray, CMB anisotropy, spectral-distortion, $N_{\rm eff}$ and BBN constraints reach
    $\theta \sim 10^{-16}$, for keV ≲ $m_S$ ≲ 100 GeV.
- **$N_{\rm eff}$.**
  - Thermal DM freezing out after neutrino decoupling is constrained below about 10 MeV (Krnjaic Sec. III).
  - KLZ Eq. (5): ΔN_eff ≈ 0.06 if the mediator decouples before the QCD transition.
- **CMB.** The Planck bound is $\langle\sigma v\rangle_{\rm cmb}/m_\chi \lesssim 3\times10^{-28}$ cm³ s⁻¹ GeV⁻¹
  (as quoted by Krnjaic Sec. III). This excludes s-wave thermal DM below about 10 GeV.
  - Fermion DM with **scalar** coupling: both topologies are p-wave (Eqs. 5, 10), so the CMB is safe.
  - Pseudoscalar coupling, or scalar DM: s-wave, excluded below about 1–10 GeV (Krnjaic Sec. VII;
    Chen et al. 2024).
  - Bound-state formation (EGS Fig. 11) can constrain secluded Majorana DM with light $S$.

### 5.5 Thermalization floor and viability

- **Direct annihilation ($m_\chi < m_\phi$).** Krnjaic says it is "ruled out" by collider, meson-decay
  and direct-detection limits, even for $g_\chi = 2\pi$ near resonance ($m_\phi = 2.2m_\chi$).
  - The compressed regime $m_\chi < m_\phi < 2m_\chi$ is also ruled out. It needs $s_\theta \sim O(1)$,
    since Eq. (38) gives $\kappa_e \approx 4.3\times10^{-12}g_\chi^2s_\theta^2$, while visible-φ bounds
    give $s_\theta^2 \lesssim 10^{-5}$.
- **Secluded annihilation ($m_\chi > m_\phi$, $\chi\chi\to\phi\phi$) is viable.**
  - Lower bound from DM–SM thermalization near $T \sim m_t$, Eq. (26): $g_\chi^2s_\theta \gtrsim 2\times10^{-13}$.
  - Matsumoto et al. show equilibrium can instead come from $\lambda_{\Phi H}$, which removes the floor
    on θ.
  - EGS compute the floor as a function of equilibration temperature.
- **Overall assessment.** Bondarenko et al. 2020, Matsumoto et al. 2019 and Chen et al. 2024 all find
  surviving parameter space, typically 10 MeV ≲ $m_\phi < m_\chi$ and $s_\theta \sim 10^{-6}$–$10^{-3}$
  depending on $m_\phi$.
  - Direct detection near $m_\chi \sim$ 0.1–1 GeV is the main future probe of the DM side.
- **Notes [INFERENCE].**
  - Because $m_\phi \gtrsim 10$ MeV is needed (BBN/$N_{\rm eff}$ and SN), the mediator is "heavy" for
    every sub-GeV direct-detection process: $q \lesssim 2m_\chi v \sim 2$ MeV × ($m_\chi$/GeV).
  - So $F_{DM} = 1$ applies.

---

## 6. Direct-detection limits relevant to the Higgs portal

- **DAMIC-M 2025.** "Probing Benchmark Models of Hidden-Sector Dark Matter with DAMIC-M",
  arXiv:2503.14617, PRL 135, 071002 (2025), DOI 10.1103/2tcc-bqck (erratum noted Dec 2025 in search
  results **[UNVERIFIED]**).
  - Exposure: 1.257 kg-day selected (D2) plus 0.139 kg-day (D1).
  - Background: single-e⁻ rate down by a factor 50.
  - Candidates: 144 at 2e⁻ (141.5 expected) and 1 at 4e⁻ (0.071 expected).
  - Fig. 3 (right): Migdal limits on $\bar\sigma_n$ for a **heavy mediator**, the "most stringent …
    on DM–nucleus scattering for DM masses between 1 and 35 MeV/c²".
  - Method: Migdal rates from Berghaus et al. (2210.06490) with the DarkELF/GPAW dielectric table.
  - The light-mediator Migdal limit is released online only.
  - Caveats stated in the paper: the Migdal effect "has not been experimentally calibrated yet"; Earth
    shielding near 1 MeV may alter the limit.
  - DM–e⁻ rates use QCDark.
- **DAMIC-M 2023.** First DM–e⁻ result, arXiv:2302.02372, PRL 130, 171003 (2023), 85.23 g-day.
  Companion daily-modulation paper: PRD 114, 032010 (2026) **[UNVERIFIED arXiv ID]**.
- **SENSEI at SNOLAB.** arXiv:2312.13342, PRL 134, 011804 (2025). Includes Migdal limits, cited by
  DAMIC-M as ref. [29].
- **Earlier SENSEI-data Migdal limits.** EPSY 1908.10881 used SENSEI prototype data, giving the first
  limits down to 500 keV.
- **Other Migdal limits** (as compiled in DAMIC-M Fig. 3):
  - DarkSide-50: arXiv:2207.11967, PRL 130, 101001 (2023).
  - PandaX-4T: arXiv:2308.01540, PRL 131, 191002 (2023).
  - SuperCDMS: arXiv:2203.02594, PRD 107, 112013 (2023).
  - XENON1T: arXiv:1907.12771, PRL 123, 241803 (2019).
  - CDEX-1B (Ge, Migdal): arXiv:1905.00354, PRL 123, 161301 (2019).
  - LZ Migdal result: not checked **[UNVERIFIED]**.
- **Mapping onto the Higgs portal.** No experiment publishes limits directly in ($s_\theta$, $g_\chi$)
  form that I found.
  - **Recipe [INFERENCE]:**
    $\bar\sigma_n = \frac{\mu_{\chi n}^2g_\chi^2}{\pi m_\phi^4}\left(\frac{f_Nm_Ns_\theta}{v}\right)^2$, Dirac χ, heavy φ.
  - Equivalent to Bondarenko Eq. (3.5) and Krnjaic Eq. (22) with $C_{\phi N} = f_Nm_Ns_\theta/v$.
  - Then compare with the Migdal limits on $\bar\sigma_n$.
  - Theory papers (Krnjaic, EGS, Bondarenko) plot elastic NR limits (CRESST, SuperCDMS, LUX, XENON1T,
    PandaX) in $\kappa_e$ or $s_\theta$ space. Bondarenko notes that inelastic (Migdal/brems) channels
    "in principle allow to improve sensitivities in the few 100 MeV range" but does not include them.
- **Skipper-CCD projections.**
  - KKL (2011.09496) and DarkELF give Si projections for Migdal with 1 kg-yr, and 2e⁻ / 5e⁻ thresholds.
  - DAMIC-M full detector: about 1 kg-yr **[UNVERIFIED for Migdal projection]**.
  - Oscura (10 kg): projection papers exist for DM–e⁻; I did not verify an Oscura Migdal projection
    **[UNVERIFIED]**.

---

## 7. Open items and caveats

1. **$\sqrt2$ in Krnjaic Eq. (23).** Check against his ref. [49] before using his $\sigma_{\chi N}$ normalization.
2. **Reference-momentum conventions.** Migdal $\bar\sigma_n$ uses $q_0 = m_\chi v_0$ (DarkELF) or
   $q_0 = \alpha m_e$ (EPSY). This only matters for light mediators.
3. **Real-scalar normalization.** The $1/(4\pi)$ normalization (KLZ Eqs. 7, 43; Xu et al. Eq. 32)
   differs from the $1/\pi$ normalization for Dirac fermion DM (KKL Eq. 11; DarkELF Eq. 12; Krnjaic
   Eq. 22; Bondarenko Eq. 3.4).
4. **Light-mediator Migdal.** Highly sensitive to $E_N^{\rm th}$ and the impulse approximation (DarkELF
   Sec. IV). Not relevant for $m_\phi \gtrsim 10$ MeV.
5. **Not verified.** Interference of φ–electron and φ–nucleus amplitudes in Migdal; LZ / CDEX-50 /
   KOTO-2024 / NA62-2025 numbers.

---

## References (BibTeX-ready)

```bibtex
@article{Krnjaic:2015mbs, author={Krnjaic, G.}, title={Probing Light Thermal Dark-Matter With a Higgs Portal Mediator},
  journal={Phys. Rev. D}, volume={94}, pages={073009}, year={2016}, eprint={1512.04119}, doi={10.1103/PhysRevD.94.073009}}
@article{Matsumoto:2018acr, author={Matsumoto, S. and others}, title={Light Fermionic WIMP Dark Matter with Light Scalar Mediator},
  journal={JHEP}, volume={07}, pages={050}, year={2019}, eprint={1811.03292}, doi={10.1007/JHEP07(2019)050}}
@article{Chen:2024njd, author={Chen, Y.-T. and others}, title={Light Thermal Dark Matter Beyond p-Wave Annihilation in Minimal Higgs Portal Model},
  journal={JHEP}, volume={05}, pages={281}, year={2024}, eprint={2403.02721}, doi={10.1007/JHEP05(2024)281}}
@article{Evans:2017kti, author={Evans, J. A. and others}, title={Looking for the WIMP Next Door},
  journal={JHEP}, volume={02}, pages={100}, year={2018}, eprint={1712.03974}, doi={10.1007/JHEP02(2018)100}}
@article{Bondarenko:2019vrb, author={Bondarenko, K. and others}, title={Direct detection and complementary constraints for sub-GeV dark matter},
  journal={JHEP}, volume={03}, pages={118}, year={2020}, eprint={1909.08632}, doi={10.1007/JHEP03(2020)118}}
@article{Knapen:2017xzo, author={Knapen, S. and others}, title={Light Dark Matter: Models and Constraints},
  journal={Phys. Rev. D}, volume={96}, pages={115021}, year={2017}, eprint={1709.07882}, doi={10.1103/PhysRevD.96.115021}}
@article{Essig:2015cda, author={Essig, R. and others}, title={Direct Detection of sub-GeV Dark Matter with Semiconductor Targets},
  journal={JHEP}, volume={05}, pages={046}, year={2016}, eprint={1509.01598}, doi={10.1007/JHEP05(2016)046}}
@article{Batell:2009di, author={Batell, B. and others}, title={Exploring Portals to a Hidden Sector Through Fixed Targets},
  journal={Phys. Rev. D}, volume={80}, pages={095024}, year={2009}, eprint={0906.5614}, doi={10.1103/PhysRevD.80.095024}}
@article{Batell:2017kty, author={Batell, B. and others}, title={Flavor-specific scalar mediators},
  journal={Phys. Rev. D}, volume={98}, pages={055026}, year={2018}, eprint={1712.10022}, doi={10.1103/PhysRevD.98.055026}}
@article{Batell:2018fqo, author={Batell, B. and others}, title={Probing Light Dark Matter with a Hadrophilic Scalar Mediator},
  journal={Phys. Rev. D}, volume={100}, pages={095020}, year={2019}, eprint={1812.05103}, doi={10.1103/PhysRevD.100.095020}}
@article{Xu:2024hsidm, author={Xu, W.-L. and others}, title={Direct detection of Higgs portal for light self-interacting dark matter},
  journal={(preprint)}, year={2024}, eprint={2410.20645}}
@article{Cline:2013gha, author={Cline, J. M. and others}, title={Update on scalar singlet dark matter},
  journal={Phys. Rev. D}, volume={88}, pages={055025}, year={2013}, eprint={1306.4710}, doi={10.1103/PhysRevD.88.055025}}
@article{Hoferichter:2017olk, author={Hoferichter, M. and others}, title={Improved limits for Higgs-portal dark matter from LHC searches},
  journal={Phys. Rev. Lett.}, volume={119}, pages={181803}, year={2017}, eprint={1708.02245}, doi={10.1103/PhysRevLett.119.181803}}
@article{Knapen:2020aky, author={Knapen, S. and others}, title={The Migdal effect in semiconductors},
  journal={Phys. Rev. Lett.}, volume={127}, pages={081805}, year={2021}, eprint={2011.09496}, doi={10.1103/PhysRevLett.127.081805}}
@article{Knapen:2021bwg, author={Knapen, S. and others}, title={DarkELF: A python package for dark matter scattering in dielectric targets},
  journal={Phys. Rev. D}, volume={105}, pages={015014}, year={2022}, eprint={2104.12786}, doi={10.1103/PhysRevD.105.015014}}
@article{Knapen:2021run, author={Knapen, S. and others}, title={Dark matter-electron scattering in dielectrics},
  journal={Phys. Rev. D}, volume={104}, pages={015031}, year={2021}, eprint={2101.08275}, doi={10.1103/PhysRevD.104.015031}}
@article{Essig:2019xkx, author={Essig, R. and others}, title={Relation between the Migdal Effect and Dark Matter-Electron Scattering in Isolated Atoms and Semiconductors},
  journal={Phys. Rev. Lett.}, volume={124}, pages={021801}, year={2020}, eprint={1908.10881}, doi={10.1103/PhysRevLett.124.021801}}
@article{Liang:2020ryg, author={Liang, Z.-L. and others}, title={Describing the Migdal effect with a bremsstrahlung-like process and many-body effects},
  journal={Phys. Rev. D}, volume={104}, pages={056009}, year={2021}, eprint={2011.13352}, doi={10.1103/PhysRevD.104.056009}}
@article{Liang:2019nnx, author={Liang, Z.-L. and others}, title={Describing Migdal effects in diamond crystal with atom-centered localized Wannier functions},
  journal={Phys. Rev. D}, volume={102}, pages={043007}, year={2020}, eprint={1912.13484}, doi={10.1103/PhysRevD.102.043007}}
@article{Berghaus:2022pbu, author={Berghaus, K. V. and others}, title={The Migdal Effect in Semiconductors for Dark Matter with Masses below ~100 MeV},
  journal={JHEP}, volume={01}, pages={023}, year={2023}, eprint={2210.06490}, doi={10.1007/JHEP01(2023)023}}
@article{Ibe:2017yqa, author={Ibe, M. and others}, title={Migdal Effect in Dark Matter Direct Detection Experiments},
  journal={JHEP}, volume={03}, pages={194}, year={2018}, eprint={1707.07258}, doi={10.1007/JHEP03(2018)194}}
@article{Dolan:2017xbu, author={Dolan, M. J. and others}, title={Directly detecting sub-GeV dark matter with electrons from nuclear scattering},
  journal={Phys. Rev. Lett.}, volume={121}, pages={101801}, year={2018}, eprint={1711.09906}, doi={10.1103/PhysRevLett.121.101801}}
@article{Gelmini:2020xir, author={Gelmini, G. B. and others}, title={Scalar Direct Detection: In-Medium Effects},
  journal={Phys. Lett. B}, volume={809}, pages={135779}, year={2020}, eprint={2006.13909}, doi={10.1016/j.physletb.2020.135779}}
@article{Mitridate:2021ctr, author={Mitridate, A. and others}, title={Dark Matter Absorption via Electronic Excitations},
  journal={JHEP}, volume={09}, pages={123}, year={2021}, eprint={2106.12586}, doi={10.1007/JHEP09(2021)123}}
@article{Winkler:2018qyg, author={Winkler, M. W.}, title={Decay and Detection of a Light Scalar Boson Mixing with the Higgs},
  journal={Phys. Rev. D}, volume={99}, pages={015018}, year={2019}, eprint={1809.01876}, doi={10.1103/PhysRevD.99.015018}}
@article{Dev:2020eam, author={Dev, P. S. B. and others}, title={Revisiting supernova constraints on a light CP-even scalar},
  journal={JCAP}, volume={08}, pages={003}, year={2020}, eprint={2005.00490}, doi={10.1088/1475-7516/2020/08/003}}
@article{Balaji:2022noj, author={Balaji, S. and others}, title={Improved stellar limits on a light CP-even scalar},
  journal={JCAP}, volume={12}, pages={024}, year={2022}, eprint={2205.01669}, doi={10.1088/1475-7516/2022/12/024}}
@article{Fradette:2017sdd, author={Fradette, A. and Pospelov, M.}, title={BBN for the LHC: constraints on lifetimes of the Higgs portal scalars},
  journal={Phys. Rev. D}, volume={96}, pages={075033}, year={2017}, eprint={1706.01920}, doi={10.1103/PhysRevD.96.075033}}
@article{Fradette:2018hhl, author={Fradette, A. and others}, title={Cosmological beam dump: constraints on dark scalars mixed with the Higgs boson},
  journal={Phys. Rev. D}, volume={99}, pages={075004}, year={2019}, eprint={1812.07585}, doi={10.1103/PhysRevD.99.075004}}
@article{Foroughi-Abari:2020gju, author={Foroughi-Abari, S. and Ritz, A.}, title={LSND Constraints on the Higgs Portal},
  journal={Phys. Rev. D}, volume={102}, pages={035015}, year={2020}, eprint={2004.14515}, doi={10.1103/PhysRevD.102.035015}}
@article{Ovchynnikov:2023von, author={Ovchynnikov, M. and others}, title={Complementarity of B->K(*)mumu and B->K(*)+inv for searches of GeV-scale Higgs-like scalars},
  journal={Eur. Phys. J. C (as listed in search; vol. unverified)}, year={2023}, eprint={2306.09508}}
@article{McKeen:2023uzo, author={McKeen, D. and others}, title={Higgs Portal Interpretation of the Belle II B+ -> K+ nu nu Measurement},
  journal={(preprint)}, year={2023}, eprint={2312.00982}}
@article{NA62:2021zjw, author={{NA62 Collaboration}}, title={Measurement of the very rare K+ -> pi+ nu nubar decay},
  journal={JHEP}, volume={06}, pages={093}, year={2021}, eprint={2103.15389}, doi={10.1007/JHEP06(2021)093}}
@article{BelleII:2023esi, author={{Belle II Collaboration}}, title={Evidence for B+ -> K+ nu nubar decays},
  journal={Phys. Rev. D}, volume={109}, pages={112006}, year={2024}, eprint={2311.14647}, doi={10.1103/PhysRevD.109.112006}}
@article{LHCb:2015nkv, author={{LHCb Collaboration}}, title={Search for hidden-sector bosons in B0 -> K*0 mu+ mu- decays},
  journal={Phys. Rev. Lett.}, volume={115}, pages={161802}, year={2015}, eprint={1508.04094}, doi={10.1103/PhysRevLett.115.161802}}
@article{LHCb:2016awg, author={{LHCb Collaboration}}, title={Search for long-lived scalar particles in B+ -> K+ chi(mu+ mu-) decays},
  journal={Phys. Rev. D}, volume={95}, pages={071101}, year={2017}, eprint={1612.07818}, doi={10.1103/PhysRevD.95.071101}}
@article{Agrawal:2021dbo, author={Agrawal, P. and others}, title={Feebly-Interacting Particles: FIPs 2020 Workshop Report},
  journal={Eur. Phys. J. C}, volume={81}, pages={1015}, year={2021}, eprint={2102.12143}, doi={10.1140/epjc/s10052-021-09703-7}}
@article{Antel:2023hkf, author={Antel, C. and others}, title={Feebly Interacting Particles: FIPs 2022 workshop report},
  journal={Eur. Phys. J. C (vol. unverified)}, year={2023}, eprint={2305.01715}}
@article{DAMIC-M:2025luv, author={{DAMIC-M Collaboration}, Aggarwal, K. and others}, title={Probing Benchmark Models of Hidden-Sector Dark Matter with DAMIC-M},
  journal={Phys. Rev. Lett.}, volume={135}, pages={071002}, year={2025}, eprint={2503.14617}, doi={10.1103/2tcc-bqck}}
@article{DAMIC-M:2023gxo, author={{DAMIC-M Collaboration}, Arnquist, I. and others}, title={First Constraints from DAMIC-M on Sub-GeV Dark-Matter Particles Interacting with Electrons},
  journal={Phys. Rev. Lett.}, volume={130}, pages={171003}, year={2023}, eprint={2302.02372}, doi={10.1103/PhysRevLett.130.171003}}
@article{SENSEI:2023zdf, author={{SENSEI Collaboration}, Adari, P. and others}, title={SENSEI: First Direct-Detection Results on sub-GeV Dark Matter from SENSEI at SNOLAB},
  journal={Phys. Rev. Lett.}, volume={134}, pages={011804}, year={2025}, eprint={2312.13342}, doi={10.1103/PhysRevLett.134.011804}}
@article{DarkSide:2022dhx, author={{DarkSide-50 Collaboration}}, title={Search for dark matter-nucleon interactions via Migdal effect with DarkSide-50},
  journal={Phys. Rev. Lett.}, volume={130}, pages={101001}, year={2023}, eprint={2207.11967}, doi={10.1103/PhysRevLett.130.101001}}
@article{PandaX:2023xgl, author={Huang, D. and others}, title={Search for Dark-Matter-Nucleon Interactions with a Dark Mediator in PandaX-4T},
  journal={Phys. Rev. Lett.}, volume={131}, pages={191002}, year={2023}, eprint={2308.01540}, doi={10.1103/PhysRevLett.131.191002}}
@article{SuperCDMS:2022kgp, author={{SuperCDMS Collaboration}}, title={A Search for Low-mass Dark Matter via Bremsstrahlung Radiation and the Migdal Effect in SuperCDMS},
  journal={Phys. Rev. D}, volume={107}, pages={112013}, year={2023}, eprint={2203.02594}}
@article{XENON:2019zpr, author={{XENON Collaboration}, Aprile, E. and others}, title={Search for Light Dark Matter Interactions Enhanced by the Migdal effect or Bremsstrahlung in XENON1T},
  journal={Phys. Rev. Lett.}, volume={123}, pages={241803}, year={2019}, eprint={1907.12771}, doi={10.1103/PhysRevLett.123.241803}}
@article{CDEX:2019hzn, author={Liu, Z. Z. and others}, title={Constraints on Spin-Independent Nucleus Scattering with sub-GeV WIMP Dark Matter from the CDEX-1B Experiment at CJPL},
  journal={Phys. Rev. Lett.}, volume={123}, pages={161301}, year={2019}, eprint={1905.00354}, doi={10.1103/PhysRevLett.123.161301}}
```

Journal refs and DOIs come from the arXiv API metadata (fetched 2026-12-06). There are four exceptions:
- **From the papers or search results:** Essig 2016 JHEP 05 (2016) 046; Chen 2024 JHEP 05 (2024) 281; SuperCDMS PRD 107, 112013.
- **From general knowledge:** FIPs 2020 EPJC 81, 1015.

The FIPs 2020 reference and the "vol. unverified" entries should be re-checked on INSPIRE.
