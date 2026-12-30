# TB09 (mBJ) code cross-check: our GPAW gaps vs published mBJ (research notes)

Context: plan item E1 (`docs/plans/plan_improvements.md`). Our TB09 gaps come from GPAW 26.7 (`xc='TB09'`, PW 600 eV,
Gamma-centred 8x8x8 SCF grid, gaps read on the SCF grid). They use experimental (300 K) lattice constants and
non-self-consistent SOC, plus the additive QE-derived SOC correction in `data/benchmarks/soc_correction.json`
(`corrected = gpaw + delta_soc`). The question: does our GPAW TB09 reproduce published TB09/mBJ? If it does, the
remaining error vs experiment belongs to the functional. If it does not, we should suspect our setups, SOC treatment,
c or k-grid.
These notes come from literature and log reading only. No calculations were run.

Labels: **[V]** means I checked it in the cited text, or in our logs and source code. **[I]** means it is my inference or estimate.
**Access limits:** journals.aps.org, link.aps.org, ADS, Crossref, OpenAlex, ResearchGate, sfb-vicom.at and TU Wien
servers are proxy-blocked here, and only arXiv could be read. So the tables of **Tran & Blaha PRL 102, 226401 (2009)**,
**Koller, Tran, Blaha PRB 83, 195134 (2011)**, **Koller, Tran, Blaha PRB 85, 155109 (2012)** and **Kim, Marsman,
Kresse, Tran, Blaha PRB 82, 205212 (2010)** were *not* read directly. Their numbers below are quoted from arXiv papers
that cite them, and I say so in each case.
(The paper in the task brief, "Kim, Hummer, Kresse PRB 82, 205212", is actually Kim, **Marsman**, Kresse, **Tran, Blaha**.
Kim, Hummer & Kresse is a different HSE/GW paper with no mBJ.)

---

## 1. What our TB09 runs actually used (from the logs, [V])

- **Setups.** GPAW's TB09 class requests LDA setups (`gpaw/xc/tb09.py`: `get_setup_name() -> 'LDA'`). All `bench_*_tb09.txt`
  logs load the **stock** `gpaw_data/setups/*.LDA.gz`, not our generated `/root/opt/gpaw-setups/*.PBE`. Valences:
  **Ga 3e (3d frozen), Ge 4e (3d frozen)**, As 5, In 13 (4d in valence), Sb 15, Sn 14, Pb 14 (5d), **Te 6 (4d frozen)**, Bi 15, Se 6, Si 4.
  The PBE and r2SCAN runs used the PBE setups with Ga 13e and Ge 14e. So the `gap_benchmark.py` note
  "3d semicore setup" for Ge does not hold for TB09.
  Also, the QE SOC correction (`delta_soc = QE_PBE+scSOC - GPAW_PBE+nscSOC`) was derived with the PBE setups and then
  applied to TB09 runs that used different (LDA) setups. That is consistent only if the GPAW SOC error does not depend on the setup [I].
- **c parameter.** It is self-consistent: alpha = -0.012, beta = 1.023 bohr^1/2. The integral of |grad n|/n uses the grid
  plus the AE-minus-PS PAW sphere corrections (`tb09.py`), so it is approximately the all-electron c. The value of c is
  **not printed in the logs**, so I cannot compare our c with published values. Fix: log `calc.hamiltonian.xc.c` after SCF.
- **Correlation** is LDA (PW92), as in WIEN2k "mBJLDA". **k-grid:** 8^3 including Gamma. L and X lie on the grid. The
  Si conduction-band minimum (about 0.85 of Gamma-X) does not, so the Si gap is an upper bound [I].

## 2. Published mBJ gaps found

All numbers are in eV. "noSOC" means scalar-relativistic band states.

| Source (code) | lattice | SOC | Si | Ge | GaAs | GaSb | InAs | InSb | notes |
|---|---|---|---|---|---|---|---|---|---|
| Tran & Blaha 2009 (WIEN2k), quoted in Camargo-Martínez & Baquero arXiv:1108.3094 Table II [V-secondary] | expt [I] | no [I] | 1.17 | 0.85 | 1.64 | – | – | – | PRL table not read |
| Camargo-Martínez & Baquero, PRB 86, 195106 (2012), Table IV (WIEN2k 2011) [V] | a_LT (expt low-T) | not mentioned (=> no [I]) | 1.17 | 0.84 | 1.62 | – | – | – | |
| same, a_Avg = (a_LDA+a_GGA)/2 [V] | GaSb 6.127, InAs 6.100, InSb 6.543 Å (all > expt) | no [I] | 1.17 | 0.80 | 1.56 | 0.90 | 0.55 | 0.31 | |
| same, a_LDA [V] | GaSb 6.045, InAs 6.019, InSb 6.450 Å | no [I] | 1.13 | 0.91 | 1.84 | 1.20 | 0.77 | 0.59 | shows that dEg/da is large |
| Jana, Myneni, Samal arXiv:1707.01071, Table II (WIEN2k, "experimental geometry") [V] | Si 5.430, Ge 5.652, GaAs 5.648, GaSb 6.096 | not stated | 1.162 | 0.824 | 1.886 | 0.986 | – | – | GaAs is an outlier vs the other WIEN2k values |
| Koller 2012 as quoted by Dacal & Cantarero, Mater. Res. Express 1, 015702 (2014), arXiv:1310.5652 [V-secondary] | not stated | not stated | – | – | – | – | 0.59 (orig. mBJ), 0.57 (reparam.) | – | quote: "the re-parametrization lowered the band gap from 0.59 to 0.57 eV" |
| Bartók & Yates, PRB 99, 235103 (2019), Table II, AE(TB) (**ELK** FP-LAPW) [V] | GGA-optimized (larger than expt) | no [I] | 1.24 (c 1.13) | 0.51 (1.21) | 1.67 (1.23) | 0.58 (1.20) | 0.74 (1.23) | 0.10 (1.20) | the only self-consistent **c** values found |
| Rauch, Marques, Botti, JCTC (2020), doi:10.1021/acs.jctc.9b01147, arXiv:1911.00368, Table 1, "MBJ" column (**VASP** PAW) [V] | not stated | no [I] | 1.27 | – | 1.59 | – | – | – | |
| Bannow et al., MSMSE 25, 065001 (2017), arXiv:1704.00983, Table 1 (**VASP**) [V] | 5.689 (PBE-D3) | **yes** (Delta_SO 0.32) | – | – | 1.44 | – | – | – | larger a |
| Kim et al. 2010 (**VASP**) "MBJV", quoted in Wang et al. PRB 87, 235203 (2013), arXiv:1303.7419, Table II [V-secondary] | expt [I] | unverified | – | – | 1.52 | 0.82 | 0.43 | 0.25 | **c was fitted to experiment**: Bannow et al. say c was varied "as done by Kim et al" to fit the GaAs gap [V]. The values match expt to <=0.01 eV [I]. **Not a test of standard TB09.** |
| Waroquiers et al., PRB 87, 075121 (2013), arXiv:1302.6756 (ABINIT, **LDA NC PP**) [V] | expt | no | 0.98 | 0.71 | – | – | – | – | shows that pseudopotential TB09 can be far off |

**Chalcogenides:**
- **SnTe:** Sihi & Pandey, J. Phys.: Condens. Matter (2021), doi:10.1088/1361-648X/abeca8, arXiv:2008.05694 [V]. WIEN2k,
  "mBJ exchange potential with GGA correlation", **SOC included**, **a = 6.291 Å** (PBEsol-optimized), 10^3 k-mesh.
  mBJ+SOC gap **about 0.13 eV**, direct at L. Quote: *"mBJ is still underestimating the bandgap as compared to experimental value"*.
  No c value is given.
- **PbTe:** **no verified mBJ+SOC number.** Ekuma, Singh, Moreno, Jarrell, PRB 85, 085205 (2012), doi:10.1103/PhysRevB.85.085205
  (TB-mBJ, LAPW, optics of PbTe/PbSe) is the right primary source, but I could not read it (no arXiv version, APS blocked).
  Nie et al., Chin. Phys. B 25, 037311 (2016), arXiv:1510.07823, show mBJ for PbTe **without SOC**, and only in a figure.
  A search snippet quoting "0.28 eV ... with mBJ" for PbTe could not be traced to a source and is **not used**.
- **Bi2Se3:** **no published mBJ+SOC bulk gap found.** None of the arXiv or web-search hits gives a TB-mBJ+SOC value.

## 3. Comparison

To compare the published noSOC values with our SOC numbers, I subtract the Gamma_8 valence-band raise, Delta_SO/3 [I]. For
Delta_SO I take the mBJ+SOC values of Gmitra & Fabian, PRB 94, 165202 (2016), arXiv:1606.00588, Table I, WIEN2k [V]:
GaAs 0.294, GaSb 0.66, InAs 0.31, InSb 0.685. For Ge and Si I take experiment: Ge 0.29, Si 0.044.
The resulting lowerings are Si -0.015, Ge -0.10, GaAs -0.10, GaSb -0.22, InAs -0.10, InSb -0.23.
For GaSb, InAs and InSb, the experimental lattice constant lies between Camargo-Martínez's a_LDA and a_Avg. I interpolate
linearly between those two points to get the published noSOC gap at the experimental a [I]: GaSb 1.01, InAs 0.66, InSb 0.50.

| Material | ours (GPAW TB09+SOC, corrected) | published mBJ (code, SOC, c) | published, SOC-adjusted to our setting [I] | expt | ours - published |
|---|---|---|---|---|---|
| Si | 1.236 | 1.17 (WIEN2k TB09 2009 and Camargo a_LT; noSOC; c n/a); 1.24 (ELK, GGA a, c 1.13); 1.27 (VASP) | 1.155 (WIEN2k) | 1.17 | **+0.08** vs WIEN2k; about 0 vs ELK/VASP |
| Ge | 0.731 | 0.85 (WIEN2k TB09 2009, noSOC); 0.84 (Camargo a_LT); 0.824 (Jana) | 0.72-0.75 | 0.744 | **-0.02 to +0.01** |
| GaAs | 1.572 | 1.64 (TB09 2009); 1.62 (Camargo a_LT); 1.59 (VASP); 1.67 (ELK, c 1.23); [1.886 Jana, outlier] | 1.52-1.54 | 1.519 | **+0.03 to +0.05** |
| GaSb | 0.787 | 1.01 interp. (WIEN2k, noSOC); 0.986 (Jana, a 6.096, noSOC); ELK 0.58 (GGA a); [Kim 0.82, fitted c] | 0.77-0.79 | 0.812 | **0.00 to +0.02** |
| InAs | 0.588 | 0.66 interp. (WIEN2k, noSOC); 0.59 (Koller 2012 via Dacal; SOC and a unverified); [Kim 0.43, fitted c] | 0.56 (or 0.59 if Koller included SOC) | 0.417 | **+0.00 to +0.03** |
| InSb | 0.292 | 0.50 interp. (WIEN2k, noSOC); [Kim 0.25, fitted c] | 0.27 | 0.235 | **+0.02** |
| PbTe | 0.292 (a 6.462; 0.251 at a-0.5%) | not verified (Ekuma 2012 not readable) | – | 0.190 | **n/a** |
| SnTe | 0.068 (a 6.327); **0.124 at a 6.295** (`bench_SnTe_lowT_tb09`: 0.165 - 0.042) | 0.13 (WIEN2k mBJ+GGA-corr., **SOC**, a 6.291, c n/a) | 0.13 at about the same a | 0.18 | **-0.01** (same a) |
| Bi2Se3 | 0.039 | none found | – | 0.30 | **n/a** |

## 4. Conclusion

- **Our GPAW TB09 reproduces published mBJ for Si, Ge, GaAs, GaSb, InAs, InSb and SnTe.** Six of the seven agree to within
  about ±0.05 eV, and Si is +0.08 eV. That is inside the published code-to-code spread of mBJ: for Si, WIEN2k gives 1.16-1.17,
  ELK 1.24 and VASP 1.27; for GaAs, WIEN2k gives 1.56-1.64 and VASP 1.59. The Si excess is consistent with our gap being read on
  the 8^3 grid (the CBM is off-grid) [I].
  For these materials the remaining error vs experiment comes from the functional. This holds despite our frozen Ga/Ge 3d
  and our LDA (not TB09-consistent) setups. Bartók & Yates found PBE PPs cost about 0.4 eV RMS for TB09, so the good agreement
  suggests the GPAW PAW reconstruction handles c and the potential well here [I].
  - Caveat [I]: the "published" values for GaSb, InAs and InSb are estimates from a lattice interpolation plus a Delta_SO/3 shift.
    They are good to about ±0.05 eV, not better.
- **The InAs and InSb overestimates are features of mBJ, not of our code.** At experimental a, the WIEN2k mBJ+SOC estimates are
  InAs about 0.56-0.59 (expt 0.417) and InSb about 0.27 (expt 0.235). Even at the *larger* a_Avg lattice, Camargo-Martínez report
  +31% (InAs) and +29% (InSb) noSOC. Dacal & Cantarero cite Koller 2012 as InAs 0.59, reparametrized to 0.57, against 0.42.
  The only published mBJ results that match experiment for these (Kim 2010, "MBJV") use **fitted c**.
- **The SnTe underestimate is also a feature of mBJ.** WIEN2k mBJ+SOC gives about 0.13 eV at a = 6.291 Å, and the authors say
  explicitly that mBJ underestimates. Our run at nearly the same lattice (6.295 Å) gives 0.124 eV. So our nsc-SOC + QE correction
  works for Sn/Te.
  The SnTe gap is very lattice-sensitive: in our runs it falls from 0.124 to 0.068 eV over 0.5% in a. So the 300 K vs low-T
  choice of lattice constant matters at the 50 meV level [V, our data].
- **PbTe and Bi2Se3: undecided.** No verified published mBJ+SOC value exists for either, so these two cannot be split into functional
  error and code error. Both also rest on the **largest** QE-derived SOC corrections, +0.28 eV (PbTe) and -0.16 eV (Bi2Se3), and
  GPAW nsc-SOC is known to be unreliable for Pb and Bi.
  So for Bi2Se3 (0.04 vs 0.30) and PbTe (+0.10, or +0.06 at low-T a), the SOC treatment is the prime suspect, not c or the k-grid [I].
  Bi2Se3 also has Se and Bi at their stock-LDA valences; the role of the frozen Te 4d in PbTe/SnTe is untested.

## 5. Suggested checks (not run; no CPU available)

1. Log the self-consistent c (`calc.hamiltonian.xc.c`) for every TB09 run and compare it with the ELK c above: Si 1.13,
   Ge 1.21, GaAs/InAs 1.23, GaSb/InSb 1.20. Those were computed at GGA lattices, so expect slightly larger values at expt a.
2. Self-consistent-SOC TB09 for PbTe and Bi2Se3 in a second code, or a GPAW check of nsc-SOC vs QE under TB09 rather than PBE.
   This is item E5 and it decides the two open cases.
3. Si TB09 on a shifted grid or with line points (`dft/SrSn2As2/tb09_lines.py` approach) to remove the off-grid Delta-minimum bias.
4. Rerun Ge and GaAs TB09 with a 3d-in-valence LDA setup (generate it with `gpaw-setup -f LDA`, after checking the flags) to measure
   the frozen-3d effect. Bartók & Yates show that GaAs/Ge TB09 is sensitive to the core treatment.
5. Get the full texts of Tran & Blaha 2009, Koller 2011/2012, Kim 2010 and Ekuma 2012 (APS, via library access) to replace the
   secondary quotes and interpolations above. In particular: Kim's self-consistent-c MBJLDA+SOC column (if it exists), and the PbTe mBJ+SOC gap.

## Sources
- F. Tran, P. Blaha, PRL 102, 226401 (2009), doi:10.1103/PhysRevLett.102.226401. Not read; values via Camargo-Martínez & Baquero.
- D. Koller, F. Tran, P. Blaha, PRB 83, 195134 (2011), doi:10.1103/PhysRevB.83.195134. Not read.
- D. Koller, F. Tran, P. Blaha, PRB 85, 155109 (2012), doi:10.1103/PhysRevB.85.155109. Not read; InAs value via Dacal & Cantarero.
- Y.-S. Kim, M. Marsman, G. Kresse, F. Tran, P. Blaha, PRB 82, 205212 (2010), doi:10.1103/PhysRevB.82.205212. Not read;
  values via Wang et al.; c fitting via Bannow et al.
- J. A. Camargo-Martínez, R. Baquero, PRB 86, 195106 (2012), doi:10.1103/PhysRevB.86.195106, arXiv:1206.3780 (Table IV);
  also arXiv:1108.3094 (Superficies y Vacío 26, 54 (2013)) and arXiv:1208.2057 (Rev. Mex. Fís. 59, 453 (2013)).
- S. Jana, H. Myneni, P. Samal, arXiv:1707.01071 (Table II).
- L. C. O. Dacal, A. Cantarero, Mater. Res. Express 1, 015702 (2014), doi:10.1088/2053-1591/1/1/015702, arXiv:1310.5652.
- A. P. Bartók, J. R. Yates, PRB 99, 235103 (2019), doi:10.1103/PhysRevB.99.235103, arXiv:1901.11301 (Table II).
- T. Rauch, M. A. L. Marques, S. Botti, J. Chem. Theory Comput. (2020), doi:10.1021/acs.jctc.9b01147, arXiv:1911.00368 (Table 1).
- L. C. Bannow et al., Modelling Simul. Mater. Sci. Eng. 25, 065001 (2017), doi:10.1088/1361-651X/aa7478, arXiv:1704.00983.
- Y. Wang et al., PRB 87, 235203 (2013), doi:10.1103/PhysRevB.87.235203, arXiv:1303.7419 (Table II, "MBJV" column).
- D. Waroquiers et al., PRB 87, 075121 (2013), doi:10.1103/PhysRevB.87.075121, arXiv:1302.6756.
- M. Gmitra, J. Fabian, PRB 94, 165202 (2016), arXiv:1606.00588 (mBJ+SOC Delta_SO).
- A. Sihi, S. K. Pandey, J. Phys.: Condens. Matter (doi only verified), doi:10.1088/1361-648X/abeca8, arXiv:2008.05694 (SnTe).
- C. E. Ekuma, D. J. Singh, J. Moreno, M. Jarrell, PRB 85, 085205 (2012), doi:10.1103/PhysRevB.85.085205. Not read.
- S. Nie, X. Y. Xu, G. Xu, Z. Fang, Chin. Phys. B 25, 037311 (2016), arXiv:1510.07823 (PbTe mBJ, no SOC, figure only).
- F. Tran, S. Ehsan, P. Blaha, PRMaterials 2, 023802 (2018), arXiv:1712.06508: the WIEN2k 76-solid benchmark (which contains
  InAs, InSb, GaSb and SnTe) treats band states scalar-relativistically, and the per-material values are in an SM I could not get.
- Our data: `data/benchmarks/bench_*_tb09.json`, `soc_correction.json`, `logs/gpaw/bench_*_tb09.txt`; GPAW `xc/tb09.py` (26.7).
