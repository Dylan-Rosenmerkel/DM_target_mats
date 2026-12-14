# Si | InAs valence-band offset and reverse-bias verdict

- Si|AlAs (110), 4+4 cells, a_par 5.599 A (PBE 5.469 / 5.728): natural -0.362, core route -0.391, strained -0.476 eV; strain corrections -0.224 / -0.110 eV; flatness 0.014 / 0.011 eV; band overlap -0.45 eV
- AlAs|InAs (110), 4+4 cells, a_par 5.958 A (PBE 5.728 / 6.188): natural +0.488, core route +0.529, strained +0.353 eV; strain corrections -0.321 / -0.186 eV; flatness 0.003 / 0.011 eV; band overlap -0.04 eV

Corrections: SOC +0.103 eV, HSE06 -0.157 eV. Eg(InAs, low T) 0.417 eV; phi_min 10 K 0.05, 40 K 0.21 eV.

| route | dEv PBE | dEv final | hole drop | Ec(InAs) - Ev(Si) | 10 K | 40 K |
|---|---|---|---|---|---|---|
| AlAs bridge: (AlAs - Si) + (InAs - AlAs), natural | +0.126 | +0.072 | -0.072 | +0.489 | fail | fail |
| AlAs bridge, core route | +0.138 | +0.084 | -0.084 | +0.501 | fail | fail |
| ionization potentials (Si(111)-H vs InAs(110)) | | -0.339 | +0.339 | +0.078 | | |
| experiment: Bjork et al., APL 97, 163501 (2010), Si-InAs nanowire Esaki diodes (magnitude) | | -0.130 | +0.130 | +0.287 | | |
| experiment: Brenneis et al., ACS Nano (2015), arXiv:1510.01143, phi_B - V_oc | | -0.020 | +0.020 | +0.397 | | |
