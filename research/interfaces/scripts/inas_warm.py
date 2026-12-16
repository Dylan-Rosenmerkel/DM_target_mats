"""InAs straight on Si(100), run warm (77-100 K): can holes hop the small valence step thermally before they recombine?

Inputs: our InAs valence-band step vs Si, dEv = Ev(InAs) - Ev(Si) = +0.07 eV (DFT + SOC + HSE, +-0.1), scanned here.
Model: ifx.device1d (drift-diffusion + thermionic emission at the abrupt step + interface recombination S), absorber screened
(quasi-neutral n-InAs carries no field), Si drift field 1.5 kV/cm. Dark-current limits from ifx.lowT:
  T_max  - InAs's own thermal generation (N_D 1e15, tau, thickness) below 1e-3 e/pix/day
  inj    - Ec(InAs) - Ev(Si): barrier against Si valence electrons spilling into InAs; must exceed phi_min(T).
Writes results/inas_warm.md.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import ifx.device1d as dev
import ifx.lowT as lowT

EG, MH, ME = 0.415, 0.41, 0.023          # InAs low-T gap, heavy-hole and electron mass
EV_SI, EG_SI = -5.17, 1.17


def cce(dEv, T, t_um, tau, S, E_si=1500.0):
    inas = dev.Layer('InAs', t_um, EV_SI + dEv + EG, EV_SI + dEv, 500.0, tau, MH, eps=1e6)   # eps huge = screened
    si = dev.Layer('Si', 5.0, EV_SI + EG_SI, EV_SI, 1500.0, 1e-3, 0.81, eps=11.7)
    r = dev.solve([inas, si], carrier='h', T=T, V_drive=E_si * 5e-4, S_int=S, S_back=1e3)
    return r.cce_absorber


def main():
    out = ['# InAs on Si(100), warm operation: hole collection vs valence step', '',
           'dEv = Ev(InAs) - Ev(Si) (> 0: a step the hole must hop). Our best value: +0.07 +- 0.1 eV. Si field 1.5 kV/cm,',
           'absorber screened, back surface S 1e3 cm/s. CCE = fraction of absorber holes collected in the CCD.', '']
    T_dark = {t: lowT.T_max(EG, ME, MH, N_D=1e15, tau=1e-6, t_um=t) for t in (0.2, 1.0)}
    out += ['Dark-current limits: InAs own generation T_max = ' + ', '.join(f'{T_dark[t]:.0f} K ({t} um)' for t in T_dark) +
            '; Si-to-InAs spill-over needs inj = Ec(InAs) - Ev(Si) = 0.415 + dEv > phi_min(T): ' +
            ', '.join(f'{T} K {lowT.phi_min(T):.2f} eV' for T in (77, 85, 92, 100)), '']
    steps = [-0.05, 0.0, 0.05, 0.07, 0.10, 0.15]
    for t_um, tau, S in [(0.2, 1e-6, 1e4), (1.0, 1e-6, 1e4), (1.0, 1e-7, 1e5)]:
        out += [f'**{t_um} um InAs, tau {tau:.0e} s, interface S {S:.0e} cm/s**', '',
                '| T (K) | ' + ' | '.join(f'{s:+.2f}' for s in steps) + ' |', '|---' * (len(steps) + 1) + '|']
        for T in (77, 85, 92, 100):
            row = []
            for s in steps:
                ok = (EG + s) > lowT.phi_min(T)
                row.append(f'{cce(s, T, t_um, tau, S):.2f}' + ('' if ok else ' (leak)'))
            out.append(f'| {T} | ' + ' | '.join(row) + ' |')
        out.append('')
    p = os.path.join(os.path.dirname(__file__), '..', 'results', 'inas_warm.md')
    open(p, 'w').write('\n'.join(out) + '\n')
    print('\n'.join(out))


if __name__ == '__main__':
    main()
