# Nielsen & Fischetti, arXiv:2610.16949 (Oct 2026): first-principles pair-creation energy — comparison with our item g

**What they do.**
- DFT bands; DFPT phonons; Fermi-golden-rule carrier–phonon rates.
- Ionization *plus* plasmon emission from the TDDFT energy-loss function ("energy-loss rates", ELR).
- Full-band Monte Carlo of electrons injected at ~100 eV in AlN, 3C/4H-SiC, Si and SiO2.

**Results.**
- Pair energies: 12.2, 6.5, 7.3, **3.10 (Si)** and 16.7 eV.
- Si is the outlier: 14.9% below the ~3.6 eV measured.
- With GW quasiparticle bands and a BSE dielectric function: **Si 3.50 eV**.
- The improvement comes from a slightly *lower* loss function below ~10–15 eV.

**Their physics conclusions (relevant to us).**
1. The pair energy is set mainly by the competition between phonon emission and ionization where the two rates cross (Si: ~5.24 eV kinetic). The location and shape of the plasmon peak matter second.
2. The full-band random-k ionization rate differs strongly from the free-electron one. The free-electron random-k rate (Alig et al.) happens to resemble the ELR, i.e. it includes plasmons "by accident". This is why Alig's model works for Si.
3. Alig's constant A (ratio of rates) is roughly constant (~4) near the rate crossing for Si, and ~5 for AlN.
4. The quantum yield vs electron kinetic energy flattens at ~1 for 4–5 eV in Si (Alig's p1 ≈ 0.95 there). It agrees with the ballistic-electron-emission measurement of Bauer & Ludeke, PRL 72, 928 (1994).

**Overlap with our work.**
- Their method *is* our item g: first-principles e-ph rates, loss-function ionization and plasmons, full-band MC.
- It works for Si within 3% at the GW/BSE level, with nothing fitted. That is strong prior evidence that g's first decision criterion (pair energies within ~5% without a fitted constant) can be met.
- Their result also says our loss function's magnitude below ~15 eV matters at the ~10% level for the pair energy. That level is comparable to our 3.91 vs 3.73 eV excess.

**What they do not do (still open, and ours).**
- No photon or dark-matter first pair: electrons are injected at 100 eV.
- No near-threshold photon data (Canfield, Lewis, WFC3), and no temperature dependence.
- No Fano factor or yield tables for detectors.
- No narrow-gap materials.
- Electrons only.

**Actions for us.**
- (i) Add Bauer & Ludeke 1994 (electron-injected quantum yield vs kinetic energy) to the Si benchmark. It tests the cascade without any first-pair split.
- (ii) Compare our Si loss function below 15 eV with their TDDFT and GW/BSE curves (their Fig. 2), and with our RPA/TB09/scissor setup.
- (iii) In g, use the e-ph rates with *our* loss function. Check whether the pair energy comes out near 3.6 eV, as their GW/BSE result suggests it can.
