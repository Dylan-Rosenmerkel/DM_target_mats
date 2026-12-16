"""Group-IV graded template on Si(100): GeSn (or Ge) absorber -> grade -> Ge -> graded SiGe -> Si, in the CCD back-side field.

The point: a grade turns the abrupt valence step into a slope that the drift field pushes holes up (needs q E L > step), so the
alignment does not have to be known or tuned precisely. Si/Ge valence step scanned 0.3-0.5 eV (DFT+HSE vacuum route 0.31,
electron-affinity rule 0.51); GeSn sits 0.1 eV above Ge (x ~ 0.12, Eg ~ 0.45 eV). Absorber screened (quasi-neutral) or
carrying the field; lifetime 100 ns (threading dislocations); every interface S = 1e4 cm/s. Writes results/group4_grade.md.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import ifx.device1d as dev

EV_SI, EG_SI, EG_GE = -5.17, 1.17, 0.74


def run(step, L_grade, T, E_si, absorber='GeSn', screened=True, tau=1e-7, t_abs=1.0):
    ev_ge = EV_SI + step
    if absorber == 'GeSn':
        ev_a, eg_a = ev_ge + 0.10, 0.45
    else:
        ev_a, eg_a = ev_ge, EG_GE
    Ls = [dev.Layer('abs', t_abs, ev_a + eg_a, ev_a, 1000.0, tau, 0.3, eps=1e6 if screened else 16.5)]
    if absorber == 'GeSn':     # GeSn -> Ge grade, 2 um (0.1 eV; must be gentler than the field)
        Ls.append(dev.Layer('GeSn>Ge', 2.0, ev_a + eg_a, ev_a, 1000.0, tau, 0.3, eps=16.5,
                            Ec_right=ev_ge + EG_GE, Ev_right=ev_ge))
    Ls.append(dev.Layer('SiGe', L_grade, ev_ge + EG_GE, ev_ge, 500.0, tau, 0.5, eps=14.0,
                        Ec_right=EV_SI + EG_SI, Ev_right=EV_SI))
    Ls.append(dev.Layer('Si', 5.0, EV_SI + EG_SI, EV_SI, 1500.0, 1e-3, 0.81, eps=11.7))
    tot = sum(L.thick_um * 1e-4 * 11.7 / L.eps for L in Ls)
    r = dev.solve(Ls, carrier='h', T=T, V_drive=E_si * tot, S_int=1e4, S_back=1e3)
    return r.cce_absorber


def main():
    out = ['# Graded group-IV template on Si(100): hole collection', '',
           'CCE = fraction of absorber holes collected. Absorber 1 um, tau 100 ns, interfaces S 1e4 cm/s. E = drift field in',
           'the Si; the grade carries it (scaled by eps_Si/eps). "step" = Ev(Ge) - Ev(Si). Rule of thumb: works once',
           'E x L_grade (x eps_Si/eps_SiGe) exceeds the step.', '']
    for absorber, T in [('Ge', 135), ('GeSn', 77)]:
        for screened in (True, False):
            out += [f'**{absorber} absorber, {T} K, absorber {"screened (quasi-neutral)" if screened else "depleted (carries field)"}**',
                    '', '| step (eV) | E (kV/cm) | grade 1 um | 3 um | 10 um |', '|---|---|---|---|---|']
            for step in (0.3, 0.5):
                for E in (1500.0, 5000.0):
                    c = [run(step, L, T, E, absorber, screened) for L in (1.0, 3.0, 10.0)]
                    out.append(f'| {step:.1f} | {E/1e3:.1f} | ' + ' | '.join(f'{x:.2f}' for x in c) + ' |')
            out.append('')
    # abrupt reference: no grade (0.01 um SiGe)
    out += ['Reference, abrupt Ge|Si (grade 0.01 um), 135 K, 5 kV/cm, step 0.3 / 0.5 eV: ' +
            ', '.join(f'{run(s, 0.01, 135, 5000.0, "Ge", True):.2f}' for s in (0.3, 0.5)), '']
    p = os.path.join(os.path.dirname(__file__), '..', 'results', 'group4_grade.md')
    open(p, 'w').write('\n'.join(out) + '\n')
    print('\n'.join(out))


if __name__ == '__main__':
    main()
