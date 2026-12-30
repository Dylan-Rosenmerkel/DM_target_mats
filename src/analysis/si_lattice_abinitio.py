"""Ab initio Si lattice constant a(T) with a computed error: replaces the LDA/PBE bracket of si_gap_abinitio.py (2026-12-18).

Why: the bracket a* = (a_LDA + a_PBE)/2 +- half-spread (5.4316 +- 0.0374 A) is the largest piece of the gap error after G0W0
(0.037 of 0.063 eV) and the gap is the largest error on eps. A better static lattice plus explicit zero-point / thermal expansion:

  a(T) = a_static(RPA) + [a_QHA(T) - a_static]_DFT

  * a_static(RPA): equation of state E(V) = E_EXX@PBE(V) + E_c^RPA(V) (adiabatic-connection fluctuation-dissipation RPA; Harl &
    Kresse PRL 103, 056401 (2009); Harl, Schimka & Kresse PRB 81, 115126 (2010); GPAW implementation Olsen et al. npj CM 5, 106
    (2019)). E_c^RPA extrapolated in the response cutoff, E_c(G) = E_c(inf) + A / G^3 (Harl & Kresse 2008).
  * Functional ladder on the same footing (same PAW setups, cutoffs, k mesh): LDA, PBE, PBEsol, r2SCAN, HSE06. Not inputs: r2SCAN
    and HSE06 enter only the method-spread error together with RPA.
  * QHA: Helmholtz F(V, T) = E_static(V) + F_vib(V, T) (zero-point included), phonons by finite displacements (phonopy) in the
    2x2x2 conventional supercell (64 atoms) at 7 volumes, in LDA and PBE; the relative shift [a(T) - a_static] / a_static is
    transferred to the RPA static lattice; LDA vs PBE spread = its error.
  * Error: sigma^2 = (method spread: max - min of RPA, r2SCAN, HSE06 static lattices, / 2)^2 + (RPA cutoff/k convergence)^2 +
    (QHA functional spread)^2. Experiment (5.4310 A at 295 K; 5.4298 A near 135 K, Okada & Tokumaru JAP 56, 314 (1984)) is a
    cross-check only.

Stages (gpaw python si_lattice_abinitio.py STAGE [XC] [kN] [test]):  eos XC | rpa [kN] | qha XC | table
Workdir $DMT_WORK/lattice_si; output data/si_ionization/si_lattice_abinitio.json (table). Every point is resumable (json per point).
"""
import argparse
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

WD = dmt_expand('$DMT_WORK/lattice_si')
A_GRID = np.round(np.linspace(5.34, 5.52, 7), 4)          # covers LDA (5.39) ... PBE (5.47) and beyond for the fits
XC = {'LDA': 'LDA', 'PBE': 'PBE', 'PBEsol': 'PBEsol', 'r2SCAN': 'MGGA_X_R2SCAN+MGGA_C_R2SCAN', 'HSE06': 'HSE06'}


SETUPS = os.path.join(WD, 'setups')          # Si.{LDA,PBE,PBEsol} from `gpaw dataset Si -f XC -w` (one generator, with core-core
                                              # exact exchange: the chain's own Si.PBE has none, which HSE06 / EXX need)


def use_setups():
    from gpaw import setup_paths
    if not setup_paths or str(setup_paths[0]) != SETUPS:
        setup_paths.insert(0, SETUPS)


def check_setup(txt):
    """The GPAW text output must show the lattice datasets (no silent fallback to another Si dataset)."""
    if world().rank == 0:
        files = [l for l in open(txt) if 'file:' in l and 'Si.' in l]
        assert files and all(SETUPS in l for l in files), (txt, files[:2])


def world():
    from gpaw.mpi import world as w
    return w


def say(*a):
    if world().rank == 0:
        print(*a, flush=True)


def save(p, d):
    if world().rank == 0:
        json.dump(d, open(p, 'w'), indent=1)
    world().barrier()


def cfg(test):
    return dict(ecut=300 if test else 800, k=4 if test else 12, k_hyb=4 if test else 8, k_rpa=4 if test else 8,
                ecut_gs_rpa=300 if test else 600, k_rpa2=3 if test else 6, ecut_rpa=[100, 120] if test else [200, 250, 300], nfreq=8 if test else 16,
                grid=A_GRID[::2] if test else A_GRID, sc=1 if test else 2, k_ph=2 if test else 3, ecut_ph=250 if test else 500,
                qha_scale=np.array([0.995, 1.0, 1.005]) if test else np.linspace(0.991, 1.009, 7))


def si(a):
    from ase.build import bulk
    return bulk('Si', 'diamond', a=float(a))


def eos_fit(a, E):
    """Birch-Murnaghan fit of E(a) (cubic, 2 atoms) -> a0, B (GPa)."""
    from ase.eos import EquationOfState
    V = np.asarray(a) ** 3 / 4
    eos = EquationOfState(V, np.asarray(E), eos='birchmurnaghan')
    v0, e0, B = eos.fit()
    return float((4 * v0) ** (1 / 3)), float(B * 160.21766208)                # eV/A^3 -> GPa


def stage_eos(xc, test):
    from gpaw import GPAW, PW, FermiDirac
    c = cfg(test); os.makedirs(WD, exist_ok=True); use_setups()
    k = c['k_hyb'] if xc == 'HSE06' else c['k']
    for a in c['grid']:
        p = os.path.join(WD, f'eos_{xc}_{a:.4f}{"_t" if test else ""}.json')
        if os.path.exists(p):
            continue
        at = si(a)
        name = XC[xc]
        x = {'name': 'HSE06', 'backend': 'pw'} if xc == 'HSE06' else name
        at.calc = GPAW(mode=PW(c['ecut']), xc=x, kpts={'size': (k, k, k), 'gamma': True}, occupations=FermiDirac(0.0),
                       convergence={'energy': 1e-7}, txt=os.path.join(WD, f'eos_{xc}_{a:.4f}.txt'))
        E = at.get_potential_energy(); check_setup(os.path.join(WD, f'eos_{xc}_{a:.4f}.txt'))
        save(p, dict(xc=xc, a=float(a), E=float(E), ecut=c['ecut'], k=k))
        say(f'{xc} a {a:.4f} E {E:.6f}')


def stage_rpa(test, kk=None):
    """E_EXX@PBE + E_c^RPA at each lattice constant (GPAW RPACorrelation, response-cutoff extrapolation), on a k^3 mesh (default
    k_rpa; a second mesh gives the k-convergence part of the RPA error). Files rpa_k{k}_{a}.json."""
    from gpaw import GPAW, PW, FermiDirac
    from gpaw.hybrids.energy import non_self_consistent_energy
    from gpaw.xc.rpa import RPACorrelation
    c = cfg(test); os.makedirs(WD, exist_ok=True); use_setups()
    for a in c['grid']:
        k = kk or c['k_rpa']; tg = f'k{k}_{a:.4f}{"_t" if test else ""}'
        p = os.path.join(WD, f'rpa_{tg}.json')
        if os.path.exists(p):
            continue
        gs = os.path.join(WD, f'rpa_gs_{tg}.gpw')
        at = si(a)
        at.calc = GPAW(mode=PW(c['ecut_gs_rpa']), xc='PBE', kpts={'size': (k, k, k), 'gamma': True}, occupations=FermiDirac(0.0),
                       convergence={'density': 1e-7}, txt=os.path.join(WD, f'rpa_gs_{tg}.txt'))
        e_pbe = at.get_potential_energy(); check_setup(os.path.join(WD, f'rpa_gs_{tg}.txt'))
        e_exx = non_self_consistent_energy(at.calc, 'EXX')          # terms; total EXX energy = sum
        e_exx_tot = float(np.sum(e_exx))
        at.calc.diagonalize_full_hamiltonian()
        at.calc.write(gs, mode='all')
        rpa = RPACorrelation(gs, nfrequencies=c['nfreq'], ecut=c['ecut_rpa'], txt=os.path.join(WD, f'rpa_{tg}.txt'))
        ec = np.atleast_1d(rpa.calculate())
        G = np.array(c['ecut_rpa'], float) ** 1.5                     # E_c(E_cut) = E_c(inf) + A / E_cut^(3/2)
        A = np.vstack([np.ones_like(G), 1 / G]).T
        ec_inf = float(np.linalg.lstsq(A, ec, rcond=None)[0][0])
        save(p, dict(a=float(a), E_pbe=float(e_pbe), E_exx=e_exx_tot, Ec=ec.tolist(), ecut_rpa=c['ecut_rpa'], Ec_inf=ec_inf,
                     E=e_exx_tot + ec_inf, E_last=e_exx_tot + float(ec[-1]), k=k))
        say(f'RPA k{k} a {a:.4f} EXX {e_exx_tot:.5f} Ec {ec} -> inf {ec_inf:.5f}')
        if world().rank == 0 and not test:
            os.remove(gs)                                                # large file (full diagonalisation)


def stage_qha(xc, test):
    """Phonons (phonopy, finite displacements, 2x2x2 conventional) at volume scalings around the static minimum of this xc."""
    from gpaw import GPAW, PW, FermiDirac
    from phonopy import Phonopy
    from phonopy.structure.atoms import PhonopyAtoms
    from ase.build import bulk
    c = cfg(test); os.makedirs(WD, exist_ok=True); use_setups()
    pts = sorted(glob.glob(os.path.join(WD, f'eos_{xc}_*{"_t" if test else ""}.json')))
    pts = [json.load(open(f)) for f in pts if test or not f.endswith('_t.json')]
    a0, _ = eos_fit([q['a'] for q in pts], [q['E'] for q in pts])
    for s in c['qha_scale']:
        a = a0 * s
        p = os.path.join(WD, f'qha_{xc}_{s:.4f}{"_t" if test else ""}.json')
        if os.path.exists(p):
            continue
        conv = bulk('Si', 'diamond', a=a, cubic=True)
        unit = PhonopyAtoms(symbols=conv.get_chemical_symbols(), cell=conv.cell[:], scaled_positions=conv.get_scaled_positions())
        ph = Phonopy(unit, supercell_matrix=np.eye(3, dtype=int) * c['sc'], primitive_matrix='auto')
        ph.generate_displacements(distance=0.01)
        forces = []
        from ase import Atoms
        for sc in ph.supercells_with_displacements:
            at = Atoms(sc.symbols, cell=sc.cell, scaled_positions=sc.scaled_positions, pbc=True)
            at.calc = GPAW(mode=PW(c['ecut_ph']), xc=XC[xc], kpts={'size': (c['k_ph'],) * 3, 'gamma': True},
                           occupations=FermiDirac(0.0), symmetry={'point_group': False},
                           convergence={'forces': 1e-5, 'density': 1e-7}, txt=os.path.join(WD, f'qha_{xc}_{s:.4f}.txt'))
            f = at.get_forces(); forces.append(f - f.mean(0))                 # remove the residual drift
        ph.forces = forces
        ph.produce_force_constants()
        ph.run_mesh([24, 24, 24], with_eigenvectors=False)
        T = np.array([0.0, 50.0, 100.0, 135.0, 163.0, 200.0, 300.0])
        md = ph.get_mesh_dict(); nu = np.asarray(md['frequencies']); wq = np.asarray(md['weights'], float)
        hw = nu * 4.135667696e-3                                             # THz -> eV
        nb = nu.shape[1]; per2 = 2.0 / (nb / 3)                              # phonon cell has nb/3 atoms -> per 2-atom cell
        n_neg = int((hw < -1e-4).sum())
        ok = hw > 1e-5
        KB = 8.617333262e-5
        Fv = []
        for t in T:                                                          # F_vib = sum [hw/2 + kT ln(1 - exp(-hw/kT))]
            f = 0.5 * hw
            if t > 0:
                f = f + KB * t * np.log(-np.expm1(-np.where(ok, hw, 1.0) / (KB * t)))
            Fv.append(float((wq[:, None] * np.where(ok, f, 0.0)).sum() / wq.sum() * per2))
        Fv = np.array(Fv)
        # static energy at this a: same xc, same settings as eos (primitive cell)
        at = si(a)
        at.calc = GPAW(mode=PW(c['ecut']), xc=XC[xc], kpts={'size': (c['k'],) * 3, 'gamma': True}, occupations=FermiDirac(0.0),
                       convergence={'energy': 1e-7}, txt=os.path.join(WD, f'qha_static_{xc}_{s:.4f}.txt'))
        E = at.get_potential_energy()
        save(p, dict(xc=xc, a0_static=a0, scale=float(s), a=float(a), E=float(E), T=T.tolist(), Fvib=Fv.tolist(), n_imag=n_neg,
                     hw_max_meV=float(hw.max() * 1e3), nbands=int(nb)))
        say(f'QHA {xc} s {s:.4f} a {a:.4f} E {E:.6f} Fvib(0) {Fv[0]:.5f} Fvib(135) {Fv[3]:.5f} hw_max {hw.max() * 1e3:.1f} meV imag {n_neg}')


def qha_shift(xc, test=False):
    """[a(T) - a_static] / a_static from F(V, T) = E(V) + F_vib(V, T) (cubic fit in a at each T)."""
    pts = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(WD, f'qha_{xc}_*.json')))
           if (f.endswith('_t.json') == test)]
    if len(pts) < 3:
        return None
    a = np.array([q['a'] for q in pts]); E = np.array([q['E'] for q in pts]); Fv = np.array([q['Fvib'] for q in pts])
    T = pts[0]['T']; a0 = pts[0]['a0_static']
    p = np.polyfit(a - a0, E, 3); r = np.roots(np.polyder(p)); r = r[np.isreal(r)].real
    a_st = a0 + r[np.argmin(np.abs(r))]
    out = {}
    for i, t in enumerate(T):
        p = np.polyfit(a - a0, E + Fv[:, i], 3); r = np.roots(np.polyder(p)); r = r[np.isreal(r)].real
        out[str(int(t))] = float((a0 + r[np.argmin(np.abs(r))] - a_st) / a_st)
    return dict(a_static=float(a_st), rel_shift=out)


def gap_update(aT):
    """E_g(T) and sigma_Eg(T) of si_gap_abinitio.json re-evaluated with the computed a(T) (production file NOT modified):
      E_g'(T) = E_g(T) + dE_g/da [a(T) - a*]          (same G0W0 and AHC terms; a(T) now includes zero-point + thermal expansion)
      sigma'^2 = sigma^2 - lattice^2 - expansion^2 + (dE_g/da sigma_a(T))^2   (the 'expansion' bracket is now computed)
    Consumers: pn_error_budget.py and fig_yield_like2like.py apply shift_Eg linearly through the chain's own +-1 sigma gap
    rebuild, and rescale the gap row by sigma'/sigma (valid while |shift| < sigma; else the chain must be rebuilt)."""
    g = json.load(open(os.path.join(ROOT, 'data', 'si_ionization', 'si_gap_abinitio.json')))
    d = g['dEg_da_eV_per_A']; a_old = g['lattice']['mid']; b = g['budget']
    out = dict(dEg_da=d, a_star_old=a_old, by_T={})
    for t, eg in g['Eg_at'].items():
        tt = min(aT, key=lambda x: abs(float(x) - float(t)))                 # nearest QHA temperature
        if abs(float(tt) - float(t)) > 40:
            continue
        s_old = g['sigma_at'][t]
        s_new = float(np.sqrt(max(s_old ** 2 - b['lattice'] ** 2 - b['expansion'] ** 2, 0) + (d * aT[tt]['sigma']) ** 2))
        out['by_T'][t] = dict(a=aT[tt]['a'], Eg_old=eg, shift_Eg=d * (aT[tt]['a'] - a_old), Eg_new=eg + d * (aT[tt]['a'] - a_old),
                              sigma_old=s_old, sigma_new=s_new, sigma_ratio=s_new / s_old,
                              valid_linear=bool(abs(d * (aT[tt]['a'] - a_old)) < s_old))
    return out


def stage_table(test):
    res = {}
    for xc in XC:
        pts = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(WD, f'eos_{xc}_*.json'))) if f.endswith('_t.json') == test]
        if len(pts) >= 4:
            a0, B = eos_fit([q['a'] for q in pts], [q['E'] for q in pts]); res[xc] = dict(a0=a0, B_GPa=B, n=len(pts))
    c = cfg(test)
    rk = {}
    for k in sorted({c['k_rpa'], c['k_rpa2']}):
        rp = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(WD, f'rpa_k{k}_*.json'))) if f.endswith('_t.json') == test]
        if len(rp) >= 4:
            a_rpa, B = eos_fit([q['a'] for q in rp], [q['E'] for q in rp])
            a_last, _ = eos_fit([q['a'] for q in rp], [q['E_last'] for q in rp])      # without the cutoff extrapolation
            rk[k] = dict(a0=a_rpa, B_GPa=B, n=len(rp), a0_no_extrap=a_last)
    if c['k_rpa'] in rk:
        r = dict(rk[c['k_rpa']]); r['conv_cut'] = abs(r['a0'] - r['a0_no_extrap'])
        r['conv_k'] = abs(r['a0'] - rk[c['k_rpa2']]['a0']) if c['k_rpa2'] in rk else None
        r['conv'] = float(np.hypot(r['conv_cut'], r['conv_k'] or 0.0)); r['by_k'] = rk
        res['RPA'] = r
    qha = {xc: qha_shift(xc, test) for xc in ('LDA', 'PBE')}
    out = dict(note=__doc__.split('\n')[0], static=res, qha=qha)
    if 'RPA' in res and all(qha.values()):
        hi = [res[x]['a0'] for x in ('RPA', 'r2SCAN', 'HSE06') if x in res]
        s_meth = (max(hi) - min(hi)) / 2
        aT = {}
        for t in qha['LDA']['rel_shift']:
            sh = [qha[x]['rel_shift'][t] for x in ('LDA', 'PBE')]
            aT[t] = dict(a=res['RPA']['a0'] * (1 + np.mean(sh)),
                         sigma=float(np.sqrt(s_meth ** 2 + res['RPA']['conv'] ** 2 + (res['RPA']['a0'] * abs(sh[0] - sh[1]) / 2) ** 2)))
        out.update(a_T=aT, sigma_parts=dict(method_spread=s_meth, rpa_conv=res['RPA']['conv']),
                   previous=dict(a=5.431577240343575, sigma=0.03740034552043703, rule='(LDA + PBE)/2 +- half spread'),
                   experiment_crosscheck={'295': 5.4310, '135': 5.4298})
        out['gap_update'] = gap_update(aT)
    p = os.path.join(ROOT, 'data', 'si_ionization', f'si_lattice_abinitio{"_test" if test else ""}.json')
    if world().rank == 0:
        json.dump(out, open(p, 'w'), indent=1, default=float); print(json.dumps(out, indent=1, default=float)); print('wrote', p)


if __name__ == '__main__':
    # plain tokens (gpaw python swallows --options): STAGE [XC] [test]
    toks = sys.argv[1:]
    a = argparse.Namespace(stage=toks[0], xc=next((t for t in toks[1:] if t in XC), 'PBE'), test='test' in toks[1:])
    assert a.stage in ('eos', 'rpa', 'qha', 'table'), a.stage
    kk = next((int(t[1:]) for t in toks[1:] if t.startswith('k') and t[1:].isdigit()), None)
    {'eos': lambda: stage_eos(a.xc, a.test), 'rpa': lambda: stage_rpa(a.test, kk), 'qha': lambda: stage_qha(a.xc, a.test),
     'table': lambda: stage_table(a.test)}[a.stage]()
