"""beta-FeSi2 on Si(001): explicit valence-band offset (Quantum ESPRESSO, PBE, scalar-relativistic PseudoDojo set).

Why: queue 84 put beta-FeSi2 0.30 eV below Si (branch-point estimate + HSE shift, +-0.3 eV), which with the 0.85 eV gap leaves
Ec(FeSi2) - Ev(Si) ~ 0.55 eV: inside the 77-100 K window, and beta-FeSi2 grows epitaxially on Si(100). The branch-point rule
ignores the interface dipole, so this script computes the lineup from an explicit, relaxed beta-FeSi2(100)/Si(001) stack.

Geometry. beta-FeSi2 is Cmca, a = 9.863, b = 7.791, c = 7.833 A (COD 2106045). Its (100) face, b x c, matches the Si(001)
2x2 cell along <110> (a_Si sqrt2 = 7.68 A exp; misfit -1.4 / -2.0 %), the reported epitaxy (100)FeSi2 || (001)Si,
[010] || <110>Si. FeSi2 is grown pseudomorphically on the thick Si substrate: in-plane L = sqrt2 a_Si(PBE).
Cells are fixed, not vc-relaxed: the pseudo-dojo Fe potential needs ~90 Ry (normal hint) and at 60 Ry its Pulay stress
(-606 kbar at the experimental cell) drove a vc-relax to a cell 4 % below experiment. So the FeSi2 'equilibrium' cell is the
COD cell scaled by a_Si(PBE)/a_Si(exp) (this keeps the experimental misfit in the PBE Si frame), the strained cell has
in-plane L and a = a_eq (1 - 0.8 eps_par) (Poisson-type ratio 2 nu/(1 - nu) = 0.8, nu ~ 0.29), and only the positions are
relaxed. The natural offset is insensitive to this choice (the strain enters it only through Delta, computed in the same
cells). Axes here: x || b, y || c, z || a (growth).

Lineup (as qe_offset.py, core route): dEv = [Ev - Vsite]_FeSi2,strained + <Vsite>_FeSi2,mid - ([Ev - Vsite]_Si + <Vsite>_Si,mid),
with Vsite the electrostatic potential averaged in a 0.5 A sphere at each nucleus, from bulk references at the same cutoff;
the natural offset adds Delta = [Ev - Vsite]_FeSi2,eq - [Ev - Vsite]_FeSi2,strained (Si is unstrained).

Stages (checkpointed under --work; a rerun resumes): 'bulk' = Si reference (16-atom rotated cell), FeSi2 equilibrium
and strained cells (fixed, positions relaxed) with their SCF references; 'sl' = relaxed stack of model I or II (see build_stack), final
SCF, site-potential lineup; 'geom' = build and check the stack only. Usage:
    python qe_fesi2_si.py --stage bulk --np 4
    python qe_fesi2_si.py --stage sl --model I --np 4
"""
import argparse
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qe_offset as Q          # noqa: E402  (env, run_pw, pw_input, potential/site helpers)

Q.MASS['Fe'] = 55.845
Q.FTHR = '1d-3'
Q.NK = None
A_SI = 5.46899641749488        # PBE lattice constant of Si with this pseudopotential set (qe_offset.py scan, dft_offsets.json)
L = A_SI * math.sqrt(2)        # in-plane period: 2x2 Si(001) along <110>
A_SI_EXP = 5.431                # Si lattice constant, experiment (300 K)
ZVAL = {'Fe': 16, 'Si': 4}
RESULTS = os.path.join(os.path.dirname(HERE), 'results', 'dft_fesi2_si.json')
COD = os.path.join(os.path.dirname(HERE), 'data', 'cod', 'FeSi2_beta_2106045.cif')


def log(msg):
    print(msg, flush=True)


def fesi2_conventional():
    """48-atom conventional cell reoriented to x || b, y || c, z || a. Returns (cellpar a, b, c), symbols, fractional (x, y, z)."""
    from ase.io import read
    c = read(COD)
    a, b, cc = c.cell.lengths()
    f = c.get_scaled_positions() % 1.0
    frac = np.column_stack([f[:, 1], f[:, 2], f[:, 0]])
    return (a, b, cc), c.get_chemical_symbols(), frac


def si_rotated():
    """16-atom Si cell with x || [110], y || [-110], z || [001]: in-plane L x L, height a_Si (4 monolayers)."""
    from ase.build import bulk, make_supercell
    s = make_supercell(bulk('Si', 'diamond', a=A_SI, cubic=True), [[1, 1, 0], [-1, 1, 0], [0, 0, 1]])
    cell = np.diag([L, L, A_SI])
    pos = s.positions @ np.array([[1, -1, 0], [1, 1, 0], [0, 0, math.sqrt(2)]]).T / math.sqrt(2)   # rotate by -45 deg about z
    frac = (np.linalg.solve(cell.T, pos.T).T) % 1.0
    return cell, ['Si'] * len(frac), frac


def nocc(sym):
    return sum(ZVAL[s] for s in sym) // 2


def reference(tag, cell, sym, frac, kpts, ecut, np_, wd):
    """SCF with empty bands, VBM and site potentials. Returns dict(Ev, Ec, Ev_minus_Vbar, Ev_minus_Vsite per species)."""
    n = nocc(sym)
    Q.run_pw(tag, Q.pw_input(tag, cell, sym, frac, kpts, ecut, extra_sys=f', nbnd={n + 8}'), np_, wd)
    Ev, Ec = Q.edges(wd, tag, n)
    pot, atoms = Q.potential_and_atoms(tag, wd)
    vs = Q.site_potentials(pot, atoms)
    out = dict(Ev=Ev, Ec=Ec, gap=Ec - Ev, Ev_minus_Vbar=Ev - float(pot.mean()))
    for el in sorted(set(sym)):
        m = np.array(sym) == el
        out[f'Ev_minus_Vsite_{el}'] = Ev - float(vs[m].mean())
        out[f'Vsite_spread_{el}'] = float(vs[m].max() - vs[m].min())
    return out


def stage_bulk(a, wd, res):
    os.makedirs(wd, exist_ok=True)
    # Si reference (unstrained)
    if 'Si_ref' not in res:
        cell, sym, frac = si_rotated()
        res['Si_ref'] = reference('si_ref', cell, sym, frac, (4, 4, 6), a.ecut, a.np, wd)
        log(f"Si reference: {json.dumps(res['Si_ref'])}")
        save(res)
    (ca, cb, cc), sym, frac = fesi2_conventional()
    # FeSi2 'equilibrium': experimental cell in the PBE Si frame (see the module docstring), positions relaxed
    if 'FeSi2_eq' not in res:
        cell = np.diag([cb, cc, ca]) * (A_SI / A_SI_EXP)
        pos = relax_fixed('fe_eq_rlx', cell, sym, frac, a, wd)
        r = reference('fe_eq_ref', cell, sym, pos, (4, 4, 3), a.ecut, a.np, wd)
        r['cell_A'] = np.diag(cell).tolist()
        r['cell_note'] = 'COD cell x a_Si(PBE)/a_Si(exp), fixed; positions relaxed'
        res['FeSi2_eq'] = r
        log(f"FeSi2 eq: {json.dumps(r)}")
        save(res)
    # FeSi2 strained to the Si(001) in-plane period, a axis relaxed
    if 'FeSi2_str' not in res:
        eq = res['FeSi2_eq']['cell_A']
        eps = 0.5 * (L / eq[0] + L / eq[1]) - 1
        cell = np.diag([L, L, eq[2] * (1 - 0.8 * eps)])   # a axis from 2 nu/(1 - nu) = 0.8
        pos = relax_fixed('fe_str_rlx', cell, sym, frac, a, wd)
        r = reference('fe_str_ref', cell, sym, pos, (4, 4, 3), a.ecut, a.np, wd)
        r['cell_A'] = np.diag(cell).tolist()
        r['eps_par'] = [L / eq[0] - 1, L / eq[1] - 1]
        r['eps_perp'] = cell[2, 2] / eq[2] - 1
        res['FeSi2_str'] = r
        res['positions_str'] = dict(symbols=sym, frac=pos.tolist())
        log(f"FeSi2 strained: {json.dumps(r)}")
        save(res)



def relax_fixed(tag, cell, sym, frac, a, wd):
    """Fixed-cell relax of the 48-atom FeSi2 cell (k 3x3x2 is ample for forces in this 0.7 eV-gap cell); final positions.
    Resumable: an unfinished <tag>.out (container restart) is kept as <tag>.out.prev<k> and the relax restarts from its last
    positions, since one relax (~10 steps x 45 min) outlasts the ~5 h container lifetime."""
    out = os.path.join(wd, f'{tag}.out')
    if os.path.exists(out) and not os.path.exists(os.path.join(wd, f'{tag}.done')):
        last = Q.last_positions(open(out).read(), len(sym))
        k = sum(1 for f in os.listdir(wd) if f.startswith(f'{tag}.out.prev'))
        os.rename(out, f'{out}.prev{k}')
        if last:
            frac = last
            log(f"{tag}: restarting from the last positions of {tag}.out.prev{k}")
    txt = Q.run_pw(tag, Q.pw_input(tag, cell, sym, frac, (3, 3, 2), a.ecut, calc='relax', ions=True,
                                   extra_ctrl=", etot_conv_thr=1d-5, nstep=40, disk_io='nowf'",
                                   extra_sys=f', nbnd={nocc(sym) + 4}'), a.np, wd)
    pos = Q.last_positions(txt, len(sym))
    log(f"{tag}: {'bfgs converged' if 'bfgs converged' in txt else 'relax stopped'}, {txt.count(chr(10) + '!')} ionic steps")
    return np.array(pos) if pos else np.array(frac)


# ---------------------------------------------------------------------------------------------------------------- the stack
# Registry (checked on the COD cell in this frame): the Fe planes of beta-FeSi2 continue the fcc "cation" sublattice of the
# rotated diamond cell (flat Fe planes u = 0, 1/2 sit on the in-plane net of Si plane type 2, buckled ones u = 1/4, 3/4 on
# type 0), and each Si8 plane is the full fluorite anion net = Si plane types 1 + 3. beta-FeSi2 is a distorted fluorite and Si
# is fluorite with the metal replaced by Si and half the anion sites empty, which is why the two grow on each other.
# Film = Si8(u~0.127) Fe(1/4) Si8 Fe(1/2) Si8 Fe(3/4) Si8(u~0.872): mirror-symmetric about the Cmca mirror at u = 1/2, so both
# interfaces see buckled Fe. The substrate (2m+1 (001) planes, m even) ends on type-2 planes, which take the place of the
# flat Fe planes u = 0 and 1 of the crystal.
# Model 'I' (8-fold Fe): full Si8 interface planes (interface Si on the substrate side 6-fold). Model 'II' (6-fold Fe): only
# the diamond-continuing half of each interface Si8 plane is kept (every Si 4-fold). E(I) - E(II) - 8 mu_Si(bulk) ranks them
# for a film in equilibrium with the Si substrate.

def si_plane_types():
    cell, sym, frac = si_rotated()
    P = frac @ cell
    return {t: P[np.isclose(P[:, 2] % A_SI, t * A_SI / 4, atol=0.05), :2] for t in range(4)}


def nearest_type(xy, types):
    """Index (1 or 3) of the diamond anion net nearest to xy (in-plane, periodic L x L)."""
    best = None
    for t in (1, 3):
        d = types[t] - xy
        d -= L * np.round(d / L)
        r = np.min(np.hypot(d[:, 0], d[:, 1]))
        if best is None or r < best[0]:
            best = (r, t)
    return best[1]


def build_stack(res, model, m=6):
    """Returns cell (3x3, A), symbols, fractional positions, and per-atom tags ('sub', k) / ('film', index in the bulk cell)."""
    assert m % 2 == 0
    types = si_plane_types()
    st = res['FeSi2_str']
    aperp = st['cell_A'][2]
    sym_b = res['positions_str']['symbols']
    fr_b = np.array(res['positions_str']['frac']) % 1.0
    keep = [i for i, (s_, f) in enumerate(zip(sym_b, fr_b)) if (0.05 < f[2] < 0.95 if s_ == 'Si' else 0.1 < f[2] < 0.9)]
    u_si = sorted(fr_b[i, 2] for i in keep if sym_b[i] == 'Si')
    u_lo, u_hi = u_si[0], u_si[-1]
    d1 = 0.5 * (A_SI / 4 + u_lo * aperp)           # cation -> anion plane spacing at the interface (Si: a/4, FeSi2: u_lo a)
    ztop = 2 * m * A_SI / 4
    H = ztop + 2 * d1 + (u_hi - u_lo) * aperp
    pos, sym, tag = [], [], []
    for k in range(2 * m + 1):                       # substrate, plane types (k + 2) mod 4: type 2 at both ends
        for xy in types[(k + 2) % 4]:
            pos.append([xy[0], xy[1], k * A_SI / 4]); sym.append('Si'); tag.append(('sub', k))
    for i in keep:
        f = fr_b[i]
        u = f[2]
        if model == 'II' and sym_b[i] == 'Si' and (abs(u - u_lo) < 0.02 or abs(u - u_hi) < 0.02):
            want = 3 if abs(u - u_lo) < 0.02 else 1      # diamond continuation: type 3 above the top plane, type 1 below the bottom
            if nearest_type(f[:2] * L, types) != want:
                continue
        pos.append([f[0] * L, f[1] * L, ztop + d1 + (u - u_lo) * aperp]); sym.append(sym_b[i]); tag.append(('film', i))
    cell = np.diag([L, L, H])
    frac = np.array(pos) / np.array([L, L, H])
    return cell, sym, frac % 1.0, tag


def relax_resumable(tag, cell, sym, frac, kpts, ecut, np_, wd, nstep, extra_sys):
    """pw.x relax (no wavefunctions on disk) that resumes from the last printed positions after an interruption (old output kept
    as <tag>.out.prev<k>) and stops after nstep ionic steps in total. Returns the final positions and whether BFGS converged."""
    import glob
    nat = len(sym)
    out = os.path.join(wd, f'{tag}.out')
    prev = sorted(glob.glob(os.path.join(wd, f'{tag}.out.prev*')), key=lambda f: int(f.rsplit('prev', 1)[1]))
    if os.path.exists(out) and not os.path.exists(os.path.join(wd, f'{tag}.done')):
        txt = open(out).read()
        if txt.count('\n!') and Q.last_positions(txt, nat):
            os.rename(out, os.path.join(wd, f'{tag}.out.prev{len(prev)}'))
            prev = sorted(glob.glob(os.path.join(wd, f'{tag}.out.prev*')), key=lambda f: int(f.rsplit('prev', 1)[1]))
    done_steps = sum(open(f).read().count('\n!') for f in prev)
    start = np.array(Q.last_positions(open(prev[-1]).read(), nat)) if prev else frac
    if not os.path.exists(os.path.join(wd, f'{tag}.done')):
        txt = Q.pw_input(tag, cell, sym, start, kpts, ecut, calc='relax', ions=True,
                         extra_ctrl=f", nstep={max(1, nstep - done_steps)}, disk_io='nowf'", extra_sys=extra_sys)
        Q.run_pw(tag, txt.replace('conv_thr=1d-9', 'conv_thr=1d-7'), np_, wd)
    txt = open(out).read()
    pos = Q.last_positions(txt, nat)
    f = [l for l in txt.splitlines() if 'Total force' in l]
    return (np.array(pos) if pos else start), ('bfgs converged' in txt), done_steps + txt.count('\n!'), (float(f[-1].split()[3]) if f else None)


def stage_sl(a, wd, res, model):
    key = f'stack_{model}'
    if key in res and 'dEv_natural' in res[key]:
        return
    cell, sym, frac, tags = build_stack(res, model)
    nat = len(sym)
    nel = sum(ZVAL[s] for s in sym)
    smear = f", occupations='smearing', smearing='mv', degauss=0.005, nbnd={nel // 2 + 24}"
    log(f"stack {model}: {nat} atoms ({sym.count('Fe')} Fe, {sym.count('Si')} Si), {nel} electrons, cell {np.diag(cell).round(3).tolist()}")
    pos, conv, steps, tf = relax_resumable(f'sl{model}', cell, sym, frac, (2, 2, 1), a.ecut, a.np, wd, a.max_steps, smear)
    log(f"stack {model}: relax {'converged' if conv else 'stopped'} after {steps} ionic steps, total force {tf}")
    t = f'sl{model}_final'
    Q.run_pw(t, Q.pw_input(t, cell, sym, pos, (3, 3, 1), a.ecut, extra_sys=smear).replace('conv_thr=1d-9', 'conv_thr=1d-8'),
             a.np, wd)
    E = Q.energy(open(os.path.join(wd, f'{t}.out')).read())
    pot, atoms = Q.potential_and_atoms(t, wd)
    vs = Q.site_potentials(pot, atoms)
    # bulk site potentials, atom by atom
    p_si, at_si = Q.potential_and_atoms('si_ref', wd)
    v_si = Q.site_potentials(p_si, at_si).mean()
    p_fe, at_fe = Q.potential_and_atoms('fe_str_ref', wd)
    v_fe = Q.site_potentials(p_fe, at_fe)
    p_eq, at_eq = Q.potential_and_atoms('fe_eq_ref', wd)
    v_eq = Q.site_potentials(p_eq, at_eq)
    m = max(k for (w, k) in tags if w == 'sub') // 2
    mid_sub = [i for i, (w, k) in enumerate(tags) if w == 'sub' and abs(k - m) <= 1]
    zf = [frac[i, 2] for i, (w, _) in enumerate(tags) if w == 'film']
    uf = res['positions_str']['frac']
    mid_film = [i for i, (w, k) in enumerate(tags) if w == 'film' and abs((uf[k][2] % 1.0) - 0.5) < 0.15]
    s_si = float(np.mean([vs[i] - v_si for i in mid_sub]))
    sh = {el: float(np.mean([vs[i] - v_fe[k] for i, (w, k) in enumerate(tags) if i in mid_film and sym[i] == el]))
          for el in ('Fe', 'Si')}
    s_fe = 0.5 * (sh['Fe'] + sh['Si'])
    Ev_si, Ev_fe = res['Si_ref']['Ev'], res['FeSi2_str']['Ev']
    dEv_str = (Ev_fe + s_fe) - (Ev_si + s_si)
    # strained -> equilibrium FeSi2 (atomic-site reference, as qe_offset.py): Delta = [Ev - Vsite]_eq - [Ev - Vsite]_str
    delta = (res['FeSi2_eq']['Ev'] - v_eq.mean()) - (Ev_fe - v_fe.mean())
    r = dict(model=model, natoms=nat, n_Si=sym.count('Si'), n_Fe=sym.count('Fe'), relax_converged=conv, relax_steps=steps,
             total_force_final=tf, E_total_eV=E, shift_Si=s_si, shift_FeSi2_Fe=sh['Fe'], shift_FeSi2_Si=sh['Si'],
             dEv_strained=dEv_str, dEv_strained_FeOnly=(Ev_fe + sh['Fe']) - (Ev_si + s_si),
             dEv_strained_SiOnly=(Ev_fe + sh['Si']) - (Ev_si + s_si), Delta_strain=delta, dEv_natural=dEv_str + delta,
             mid_film_atoms=len(mid_film), mid_sub_atoms=len(mid_sub),
             planar_Vsite=[(float(frac[i, 2] * cell[2, 2]), sym[i], float(vs[i])) for i in np.argsort(frac[:, 2])])
    res[key] = r
    log(f"stack {model}: Ev(FeSi2) - Ev(Si) strained {dEv_str:+.3f} (Fe sites {r['dEv_strained_FeOnly']:+.3f}, Si sites "
        f"{r['dEv_strained_SiOnly']:+.3f}), strain correction {delta:+.3f}, natural {dEv_str + delta:+.3f} eV")
    save(res)
    import glob
    for f in glob.glob(os.path.join(wd, f'tmp_{t}', '*.save', 'wfc*.dat')):
        os.remove(f)


# ----------------------------------------------------------------------------------------------------- superlattice absorption
# User question (2026-12-20): do many thin absorber layers in Si let holes reach the readout more easily? The physics: across
# each FeSi2/Si interface an electron can be lifted from Si's valence band into FeSi2's conduction band, leaving the hole in Si.
# That spatially indirect transition starts at Ec(FeSi2) - Ev(Si) (~0.46-0.55 eV measured), below FeSi2's own gap (0.85 eV),
# but its oscillator strength lives only where the two wavefunctions overlap (~1 nm), so it needs many interfaces. The stack cell
# is periodic along z: it IS a FeSi2/Si superlattice (period H ~2.6 nm). This stage computes its independent-particle eps2
# (epsilon.x, no local fields, no excitons) and compares it with the volume-weighted eps2 of bulk strained FeSi2 at the same
# in-plane k density (bulk Si has no direct transitions below ~2.5 eV in PBE). The excess below FeSi2's onset is the interface
# (type-II) absorption. projwfc.x gives the layer-resolved DOS: local band edges and any interface states in the gap.

def _nscf_from(scf_in, nbnd, kpts):
    import re
    t = scf_in.replace("calculation='scf'", "calculation='nscf'")
    t = re.sub(r'nbnd=\d+', f'nbnd={nbnd}, nosym=.true., noinv=.true.', t)   # full uniform grid: epsilon.x (metals) rejects a k/-k-reduced one
    t = re.sub(r",? *disk_io='\w+'", '', t).replace('tprnfor=.true.,', "tprnfor=.true., disk_io='low',")   # wfc kept once
    t = re.sub(r'K_POINTS automatic\n\s*[\d ]+\n', 'K_POINTS automatic\n  ' + ' '.join(map(str, kpts)) + ' 0 0 0\n', t)
    return t


def _eps(tag, prefix, wd):
    Q.run_pw(tag, f"&inputpp\n  outdir='./tmp_{prefix}', prefix='{prefix}', calculation='eps'\n/\n&energy_grid\n"
             "  smeartype='gauss', intersmear=0.03, intrasmear=0.03, wmin=0.0, wmax=3.0, nw=601, shift=0.0\n/\n",
             1, wd, prog='epsilon.x', nk=False)
    rd = lambda n: np.loadtxt(os.path.join(wd, f'{n}_{prefix}.dat'), comments='#')
    return rd('epsr'), rd('epsi')


def _wipe_wfc(wd, prefix):
    import glob
    for f in glob.glob(os.path.join(wd, f'tmp_{prefix}', f'{prefix}.save', 'wfc*.dat')) + \
             glob.glob(os.path.join(wd, f'tmp_{prefix}', f'{prefix}.wfc*')):
        os.remove(f)


def stage_abs(a, wd, res, model):
    key = f'abs_{model}'
    if key in res:
        return
    if f'stack_{model}' not in res:
        raise SystemExit(f'stack {model} not done')
    cell, sym, frac, tags = build_stack(res, model)
    nel = sum(ZVAL[s] for s in sym)
    t = f'sl{model}_final'
    scf_in = open(os.path.join(wd, f'{t}.in')).read()
    # 1. superlattice: nscf on the 3x3x1 grid without symmetry (time reversal kept), 40 empty bands (~2 eV)
    Q.run_pw(f'sl{model}_nscf', _nscf_from(scf_in, nel // 2 + 40, (3, 3, 1)), a.np, wd)
    nscf_out = open(os.path.join(wd, f'sl{model}_nscf.out')).read()
    ef = float([l for l in nscf_out.splitlines() if 'the Fermi energy is' in l][-1].split()[-2])
    er, ei = _eps(f'sl{model}_eps', t, wd)
    # layer-resolved DOS from the atomic projections (gaussian 0.03 eV)
    Q.run_pw(f'sl{model}_proj', f"&projwfc\n  outdir='./tmp_{t}', prefix='{t}', filpdos='pdos_{model}', degauss={0.03 / 13.6057:.6f}, "
             f"DeltaE=0.01, Emin={ef - 3:.3f}, Emax={ef + 3:.3f}\n/\n", 1, wd, prog='projwfc.x', nk=False)
    import glob, re
    ldos = {}
    for f in glob.glob(os.path.join(wd, f'pdos_{model}.pdos_atm#*')):
        i = int(re.search(r'atm#(\d+)', f).group(1)) - 1
        d = np.loadtxt(f, comments='#')
        ldos[i] = ldos.get(i, 0) + d[:, 1]
        egrid = d[:, 0]
    for f in glob.glob(os.path.join(wd, f'pdos_{model}.pdos_*')):
        os.remove(f)
    pos = np.array([[float(v) for v in l.split()[1:4]] for l in scf_in.split('ATOMIC_POSITIONS crystal\n')[1].splitlines()[:len(sym)]])
    z = (pos[:, 2] % 1.0) * cell[2, 2]
    planes = sorted({round(v / 0.4) for v in z})
    layer = [dict(z=float(np.mean([z[i] for i in range(len(sym)) if round(z[i] / 0.4) == pl])),
                  atoms=''.join(sorted(sym[i][0] for i in range(len(sym)) if round(z[i] / 0.4) == pl)),
                  ldos=np.sum([ldos[i] for i in range(len(sym)) if round(z[i] / 0.4) == pl], axis=0)) for pl in planes]
    _wipe_wfc(wd, t)
    # 2. bulk strained FeSi2 at the same in-plane k density
    fin = open(os.path.join(wd, 'fe_str_ref.in')).read()
    nb = nocc(res['positions_str']['symbols'])
    Q.run_pw('fe_str_nscf', _nscf_from(fin, nb + 40, (3, 3, 3)), a.np, wd)
    br, bi = _eps('fe_str_eps', 'fe_str_ref', wd)
    _wipe_wfc(wd, 'fe_str_ref')
    # 3. interface excess: eps2(SL) - f_F eps2(FeSi2), f_F = FeSi2 volume fraction (Fe count x bulk volume per Fe)
    v_sl = abs(np.linalg.det(cell))
    v_fe = float(np.prod(res['FeSi2_str']['cell_A']))
    fF = sym.count('Fe') / 16 * v_fe / v_sl
    w = ei[:, 0]
    exc = ei[:, 1:4] - fF * bi[:, 1:4]
    n_r = np.sqrt(np.clip(er[:, 1:4], 1, None))
    alpha = w[:, None] / 1.97327e-5 * ei[:, 1:4] / n_r          # alpha = (omega/c) eps2/n, cm^-1 (hbar c = 1.97327e-5 eV cm)
    g_si, g_fe = res['Si_ref']['gap'], res['FeSi2_str']['gap']
    e_int = g_fe + res[f'stack_{model}']['dEv_strained']        # PBE Ec(FeSi2,str) - Ev(Si) from the site-potential lineup
    r = dict(model=model, E_fermi=ef, f_FeSi2=fF, PBE_gap_Si=g_si, PBE_gap_FeSi2_str=g_fe, PBE_E_interface=e_int,
             note='independent-particle eps2, 3x3x1 (SL) / 3x3x3 (bulk) full grids (nosym, noinv), gaussian 0.03 eV; PBE energies '
                  '(real ~ +0.2-0.3 eV: FeSi2 0.59 -> 0.85, interface ~0.3 -> 0.46-0.55)',
             omega=w.tolist(), eps2_SL=ei[:, 1:4].tolist(), eps1_SL=er[:, 1:4].tolist(), eps2_FeSi2_bulk=bi[:, 1:4].tolist(),
             eps2_excess=exc.tolist(), alpha_SL_cm=alpha.tolist(),
             ldos_E=(egrid - ef).tolist(), ldos_layers=[dict(z=l['z'], atoms=l['atoms'], ldos=l['ldos'].round(5).tolist())
                                                        for l in layer])
    # summary numbers: mean in-plane / out-of-plane alpha between the PBE interface energy and FeSi2's PBE gap
    win = (w > e_int) & (w < g_fe)
    if win.any():
        r['alpha_window_mean_cm'] = dict(inplane=float(alpha[win, :2].mean()), perp=float(alpha[win, 2].mean()))
        r['eps2_excess_window_mean'] = dict(inplane=float(exc[win, :2].mean()), perp=float(exc[win, 2].mean()))
    res[key] = r
    log(f"stack {model} absorption: f_FeSi2 {fF:.3f}, PBE interface energy {e_int:.3f} eV (FeSi2 gap {g_fe:.3f}); mean alpha in that "
        f"window {r.get('alpha_window_mean_cm')} cm^-1, eps2 excess {r.get('eps2_excess_window_mean')}")
    save(res)


def save(res):
    json.dump(res, open(os.path.join(WORK, 'state.json'), 'w'), indent=1)
    allr = json.load(open(RESULTS)) if os.path.exists(RESULTS) else {}
    allr[f'ecut{int(ECUT)}'] = res
    json.dump(allr, open(RESULTS, 'w'), indent=1)


def main():
    global WORK, ECUT
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--stage', choices=['bulk', 'sl', 'geom', 'abs'], default='bulk')
    ap.add_argument('--model', choices=['I', 'II'], default='I')
    ap.add_argument('--max-steps', type=int, default=40)
    ap.add_argument('--np', type=int, default=4)
    ap.add_argument('--ecut', type=float, default=60.0)
    ap.add_argument('--nk', type=int, help='pw.x pools (default = --np). The 96-atom stacks need --nk 2 or 1: '
                    'one k-point per process wants 17 GB (OOM on 15 GB, 2026-12-20)')
    ap.add_argument('--work', default=os.path.join(os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'interfaces',
                                                   'fesi2_si'))
    a = ap.parse_args()
    Q.NK = a.nk
    WORK, ECUT = a.work, a.ecut
    os.makedirs(WORK, exist_ok=True)
    st = os.path.join(WORK, 'state.json')
    res = json.load(open(st)) if os.path.exists(st) else dict(ecut_Ry=a.ecut, a_Si=A_SI, L=L)
    if a.stage == 'bulk':
        stage_bulk(a, WORK, res)
    elif a.stage == 'sl':
        stage_sl(a, WORK, res, a.model)
    elif a.stage == 'abs':
        stage_abs(a, WORK, res, a.model)
    else:                                            # geometry check only (no pw.x): bond lengths of the unrelaxed stack
        from ase import Atoms
        from ase.neighborlist import neighbor_list
        cell, sym, frac, _ = build_stack(res, a.model)
        at = Atoms(sym, scaled_positions=frac, cell=cell, pbc=True)
        at.write(os.path.join(WORK, f'stack_{a.model}.xyz'))
        i, j, d = neighbor_list('ijd', at, 2.9)
        print(a.model, at.get_chemical_formula(), 'H %.2f' % cell[2, 2], 'shortest %.3f' % d.min())
        for el in ('Fe', 'Si'):
            cn = [np.sum((i == n) & (d < 2.75)) for n in range(len(at)) if sym[n] == el]
            print(' ', el, 'coordination (< 2.75 A) histogram', np.bincount(cn).tolist())


if __name__ == '__main__':
    main()
