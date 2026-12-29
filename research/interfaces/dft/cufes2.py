"""Does chalcopyrite CuFeS2 (gap 0.5-0.6 eV, 2.6 % smaller than Si) line up with Si? Valence-band offset to GaP, PBE+U, antiferromagnetic.

Why GaP: related Cu sulfides grow in registry on GaP/Si(001), GaP keeps Cu and Fe away from the silicon, and Ev(GaP) - Ev(Si) of the Ga-P contact is
already calculated (qe_mixed001.py), so  Ev(CuFeS2) - Ev(Si) = [CuFeS2 - GaP, here] + [GaP - Si].
Zincblende frame, a = a_Si (PBE). Cations of CuFeS2 at fcc sites, c axis = z, c = 2a in the superlattice; Fe spins antiparallel between neighbours.
The (110) planes hold as many cations as anions, so the CuFeS2/GaP(110) interface carries no sheet charge.
  own : 8 atoms, own lattice (measured cell in the PBE silicon frame), U(Fe 3d) = 2, 3, 4 eV -> gap; U is chosen from the measured 0.5-0.6 eV
  str : 8 atoms strained to a_Si in the (110) plane; three spacings along [110], S and metal positions relaxed -> spacing and band references
  sl  : 4 + 4 planes, 32 atoms, relaxed at 60 Ry, energies and potentials at 90 Ry
        Ev(CuFeS2) - Ev(GaP) from the site potentials of the middle planes, for the strained film and for its own lattice
Limits: PBE+U places Ev(CuFeS2) to perhaps +-0.3 eV; no spin-orbit; GaP needs its own PBE -> HSE06 shift.

  hyb : bulk valence top in HSE06 against PBE+U
  c001: the same line-up through the (001) face, 4 + 4 planes, both contact planes half S, half P (Ga below, metal above). That plane is neutral
        (Ga gives 3/4 and the metals on average 2/4 electron per bond), but it carries a dipole that the (110) face does not have.
  c001_90 : its line-up at 90 Ry
  full: the complete stack along [001]: 4 planes CuFeS2 | S/P plane | 2 planes GaP | P/Si plane | silicon | ... mirrored, 48 atoms. Tests whether the two
        contacts, so far added up from separate runs, still give the same line-up when only 0.8 nm of GaP lies between them.
  states : where the states at the gap edges of the full stack sit (Gamma, share per layer)
  lift : the shift made at the CuFeS2 side, not at the silicon: contact plane all P, last Ga plane half Si (a donor there), 4 + 6 planes, 40 atoms, and its states.
        Electrons per P: 2.75 at the contact, 3.25 one plane deeper (3 needed), so the stack is neutral and holds a dipole of 1 e per a^2 over a/4 on top of the S/P case.
        Meant for the gallium contact on silicon, whose own level is the shallowest (+0.09 eV).
  mass : place of the band edges in the zone and effective masses of holes and electrons, own lattice
  optics : dielectric function (epsilon.x), own lattice: how thin may the film be?

    python cufes2.py --stage own --np 4 ; --stage str ; --stage sl ; --stage hyb ; --stage c001 ; --stage c001_90 ; --stage full
        -> ../results/dft_cufes2.json
"""
import argparse
import json
import glob
import os
import re
import shutil
import sys
import xml.etree.ElementTree as ET

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qe_offset as Q                                          # noqa: E402
from hybrid_edge_shift import hybrid                          # noqa: E402

RES = os.path.join(HERE, '..', 'results', 'dft_cufes2.json')
WORK = os.path.join(os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'interfaces', 'cufes2')
A_SI, SCALE = 5.469, 5.469 / 5.431
A_OWN, C_OWN, X_S = 5.289 * SCALE, 10.423 * SCALE, 0.2574       # measured cell in the PBE silicon frame
ANION = ('S', 'P', 'Se')
ZVAL = {'Ge': 14, 'Sn': 14, 'In': 13, 'Zn': 20, 'Se': 16, 'Si': 4, 'Cu': 19, 'Fe1': 16, 'Fe2': 16, 'S': 6, 'Ga': 13, 'P': 5}
MASS = {'Ge': 72.63, 'Sn': 118.71, 'In': 114.818, 'Zn': 65.38, 'Se': 78.971, 'Si': 28.086, 'Cu': 63.546, 'Fe1': 55.845, 'Fe2': 55.845, 'S': 32.06, 'Ga': 69.723, 'P': 30.974}
HA = 27.211386
T1, T2 = np.array([.5, -.5, 1.]), np.array([.5, -.5, -1.])      # in-plane vectors of the (110) cell, units of a (c = 2a)


def cation(r):
    """Metal at the fcc site r (units of a, z axis = c = 2a) of antiferromagnetic CuFeS2."""
    x, y, z = np.round(2 * np.asarray(r)).astype(int)           # half-integer coordinates -> integers
    k = (x % 2, y % 2, z % 4)
    return {(0, 0, 0): 'Cu', (1, 1, 2): 'Cu', (0, 1, 1): 'Cu', (1, 0, 3): 'Cu', (0, 0, 2): 'Fe1', (1, 1, 0): 'Fe1',
            (0, 1, 3): 'Fe2', (1, 0, 1): 'Fe2'}[k]


def zincblende(t3, film):
    """Cations and anions of the zincblende lattice in the cell (T1, T2, t3); film(plane) -> True: CuFeS2, False: GaP. Plane index = 2(x + y)."""
    C = np.array([T1, T2, t3]); inv = np.linalg.inv(C)
    sym, frac, plane = [], [], []
    R = range(-6, 7)
    for x in R:
        for y in R:
            for z in R:
                if (x + y + z) % 2:
                    continue
                r = np.array([x, y, z]) / 2
                f = r @ inv
                if (f > -1e-6).all() and (f < 1 - 1e-6).all():
                    p = int(round(2 * (r[0] + r[1])))
                    sym.append(cation(r) if film(p) else 'Ga'); frac.append(f); plane.append(p)
    for s, f, p in list(zip(sym, frac, plane)):                 # anion at +(1/4, 1/4, 1/4): next plane
        r = f @ C + .25
        n = int(round(2 * (t3[0] + t3[1])))
        sym.append('S' if film((p + 1) % n) else 'P'); frac.append(r @ inv % 1); plane.append((p + 1) % n)
    return sym, np.array(frac), np.array(plane)


def squeeze(v, s):
    """Scale the [110] component of a vector by s."""
    n = np.array([1, 1, 0]) / 2 ** .5
    return v + (s - 1) * (v @ n) * n


def own_cell(a=A_OWN, c=C_OWN):
    from ase.spacegroup import crystal
    x = crystal(['Cu', 'Fe', 'S'], [(0, 0, 0), (0, 0, .5), (X_S, .25, .125)], spacegroup=122, cellpar=[a, a, c, 90, 90, 90], primitive_cell=True)
    sym, n = x.get_chemical_symbols(), 0
    for i, s in enumerate(sym):
        if s == 'Fe':
            n += 1; sym[i] = 'Fe%d' % n
    return x.cell.array, sym, x.get_scaled_positions()


def text(tag, cell, sym, frac, k, ecut, U, calc='scf', nstep=30, from_file=False, gentle=False):
    els = sorted(set(sym), key=sym.index)
    nel = sum(ZVAL[s] for s in sym)
    fe = [e for e in els if e.startswith('Fe')]
    mag = ''.join(f' starting_magnetization({els.index(e) + 1})={v},' for e, v in (('Fe1', .5), ('Fe2', -.5)) if e in els)
    # equal numbers of up and down Fe: no net moment. Left free, it drifted to 0.2 muB in the stack and the SCF crept for 60 iterations
    spin = f' nspin=2, tot_magnetization=0,{mag}' if fe else ''
    conv = '5d-5' if gentle else '1d-6' if calc == 'relax' else '1d-8'                # gentle: stalls at 4e-5 Ry, at most ~0.06 eV in the potential step
    # gentle: the stack has no gap in PBE; with 3x3x1 k points and local-TF mixing the SCF stalled at 1e-4 Ry and turned back up
    mix = 'mixing_beta=0.15, mixing_ndim=8' if gentle else f"mixing_beta={.2 if from_file else .3}, mixing_ndim=12, mixing_mode='local-TF'"
    hub = 'HUBBARD {ortho-atomic}\n' + ''.join(f' U {e}-3d {U}\n' for e in fe) if fe and U else ''
    return (f"&control\n calculation='{calc}', prefix='{tag}', outdir='./tmp_{tag}', pseudo_dir='{Q.env()[2]}', tprnfor=.true., disk_io='low',\n"
            f" forc_conv_thr=2d-3, etot_conv_thr=1d-4, nstep={nstep}\n/\n&system\n ibrav=0, nat={len(sym)}, ntyp={len(els)}, ecutwfc={ecut},{spin}\n"
            f" nbnd={nel // 2 + 12}, occupations='smearing', smearing='gauss', degauss={0.005 if gentle else 0.002}\n/\n"
            f"&electrons\n conv_thr={conv}, {mix}, electron_maxstep=200{", startingpot='file'" if from_file else ''}\n/\n&ions\n{' upscale=10' if calc == 'relax' else ''}\n/\n"
            'ATOMIC_SPECIES\n' + ''.join(f" {e} {MASS[e]} {e.rstrip('12')}.upf\n" for e in els) +
            'CELL_PARAMETERS angstrom\n' + ''.join(' %.9f %.9f %.9f\n' % tuple(v) for v in cell) +
            'ATOMIC_POSITIONS crystal\n' + ''.join(' %s %.9f %.9f %.9f\n' % (s, *p) for s, p in zip(sym, frac)) +
            'K_POINTS automatic\n %d %d %d 0 0 0\n' % tuple(k) + hub)


def edges(tag, wd):
    """Valence top and conduction bottom (eV) over both spins and all k points: band N/2 of each spin (no net moment)."""
    root = ET.parse(os.path.join(wd, f'tmp_{tag}', f'{tag}.save', 'data-file-schema.xml')).getroot()
    bs = root.find('.//band_structure')
    n = int(round(float(bs.find('nelec').text) / 2)); lsda = bs.find('lsda').text.strip() == 'true'
    up, lo = [], []
    for ks in bs.findall('ks_energies'):
        e = np.array(ks.find('eigenvalues').text.split(), float) * HA
        for b in (np.split(e, 2) if lsda else [e]):
            up.append(b[n - 1]); lo.append(b[n])
    return max(up), min(lo)


def site_potentials(pot, atoms, r=0.5):
    """As qe_offset.site_potentials (average over a sphere of 0.5 A, exact in Fourier space), for any cell shape."""
    n = pot.shape; F = np.fft.fftn(pot) / pot.size
    m = np.stack(np.meshgrid(*[np.fft.fftfreq(k, 1 / k) for k in n], indexing='ij'), -1)
    x = np.maximum(r * np.linalg.norm(m @ (2 * np.pi * atoms.cell.reciprocal()), axis=-1), 1e-8)
    FK = F * np.where(x > 1e-6, 3 * (np.sin(x) - x * np.cos(x)) / x ** 3, 1.0)
    sp = atoms.get_scaled_positions()
    e = [np.exp(2j * np.pi * np.outer(sp[:, j], np.fft.fftfreq(k, 1 / k))) for j, k in enumerate(n)]
    return np.array([float(np.real(np.einsum('abc,a,b,c', FK, e[0][i], e[1][i], e[2][i], optimize=True))) for i in range(len(atoms))])


def moment(out):
    m = re.findall(r'absolute magnetization\s+=\s+([\d.]+)', open(out).read())
    return float(m[-1]) if m else 0.0


def load():
    return json.load(open(RES)) if os.path.exists(RES) else {}


def save(r):
    json.dump(r, open(RES, 'w'), indent=1)


def reference(tag, cell, sym, frac, k, U, np_, wd, ecut=90):
    """SCF: band edges and mean site potential of cations and anions."""
    Q.run_pw(tag, text(tag, cell, sym, frac, k, ecut, U), np_, wd)
    Ev, Ec = edges(tag, wd)
    pot, at = Q.potential_and_atoms(tag, wd)
    v = site_potentials(pot, at); an = np.array([s in ANION for s in sym])
    if not an.any():                                            # silicon: all sites alike
        return dict(Ev=Ev, gap=Ec - Ev, Vcat=float(v.mean()), Van=float(v.mean()), mag=0.0)
    return dict(Ev=Ev, gap=Ec - Ev, Vcat=float(v[~an].mean()), Van=float(v[an].mean()), mag=moment(os.path.join(wd, tag + '.out')))


def resume(tag, wd, nat, start):
    """Last positions of an interrupted relaxation (kept in <tag>.pos across several restarts), else start."""
    keep, out = os.path.join(wd, tag + '.pos'), os.path.join(wd, tag + '.out')
    if os.path.exists(out) and not os.path.exists(os.path.join(wd, tag + '.done')):
        p = Q.last_positions(open(out).read(), nat)
        if p and len(p) == nat:
            json.dump(p, open(keep, 'w'))
    return json.load(open(keep)) if os.path.exists(keep) else start


def stage_own(np_, wd):
    r = load(); cell, sym, frac = own_cell()
    for U in (3.0, 2.0, 4.0):
        key = 'own_U%.0f' % U
        if key not in r:
            r[key] = reference(key, cell, sym, frac, (4, 4, 4), U, np_, wd); save(r); print(key, r[key], flush=True)
    if 'U' not in r:
        r['U'] = min((2.0, 3.0, 4.0), key=lambda u: abs(r['own_U%.0f' % u]['gap'] - .55)); save(r); print('U', r['U'], flush=True)


def minimum(E, lo, hi):
    """Spacing at the minimum of a parabola through {spacing: energy}."""
    c = np.polyfit([float(x) for x in E], list(E.values()), 2)
    if c[0] <= 0:
        raise ValueError(f'no minimum: the energies bend downward {E}')
    return float(np.clip(-c[1] / 2 / c[0], lo, hi))


def stage_str(np_, wd):
    r = load(); U = r['U']; t3 = np.array([.5, .5, 1.])
    sym, frac, _ = zincblende(t3, lambda p: True)
    E = r.setdefault('str_E', {}); start = frac                # each spacing starts from the relaxed atoms of the one before
    for s in (0.94, 0.965, 0.99):
        if str(s) not in E:
            t = 'str_%g' % s
            out = Q.run_pw(t, text(t, A_SI * np.array([T1, T2, squeeze(t3, s)]), sym, resume(t, wd, len(sym), start), (3, 3, 3), 90, U, 'relax'), np_, wd)
            E[str(s)] = [Q.energy(out), np.array(Q.last_positions(out, len(sym))).tolist()]; save(r); print(t, E[str(s)][0], flush=True)
        start = E[str(s)][1]
    s = sorted(E, key=float); r['squeeze'] = minimum({x: E[x][0] for x in s}, .92, 1.01)
    near = min(s, key=lambda x: abs(float(x) - r['squeeze']))
    if 'str' not in r:
        r['str'] = reference('str_ref', A_SI * np.array([T1, T2, squeeze(t3, r['squeeze'])]), sym, E[near][1], (4, 4, 4), U, np_, wd)
        r['str']['frac'] = E[near][1]
    if 'GaP' not in r:
        sg, fg, _ = zincblende(t3, lambda p: False)
        r['GaP'] = reference('gap_ref', A_SI * np.array([T1, T2, t3]), sg, fg, (4, 4, 4), 0, np_, wd)
    save(r); print('squeeze', r['squeeze'], r['str'], r['GaP'], flush=True)


def superlattice(s, nf=4, ng=4):
    """nf planes of CuFeS2 (spacing scaled by s) and ng planes of GaP along [110]; the interface spacings are the mean of the two."""
    N = nf + ng; t3 = np.array([N / 4, N / 4, 0.])
    sym, frac, plane = zincblende(t3, lambda p: p % N < nf)
    h = [s if p < nf - 1 else (1 + s) / 2 if p in (nf - 1, N - 1) else 1. for p in range(N)]         # spacing above plane p
    z = np.concatenate([[0], np.cumsum(h)]); L = z[-1]
    cart = frac @ np.array([T1, T2, t3]); n = np.array([1, 1, 0]) / 2 ** .5
    for i, p in enumerate(plane):
        inpl = cart[i] - (cart[i] @ n) * n
        cart[i] = inpl + z[p] / (2 * 2 ** .5) * n               # plane spacing a / (2 sqrt 2)
    cell = np.array([T1, T2, L / (2 * 2 ** .5) * n])
    return A_SI * cell, sym, cart @ np.linalg.inv(cell) % 1, plane


def stack(tag, sym, pos, plane, wd):
    """Site potentials, gap and moments of a finished run of the stack."""
    Ev, Ec = edges(tag, wd)
    pot, at = Q.potential_and_atoms(tag, wd)
    return dict(plane=plane.tolist(), sym=sym, V=[float(x) for x in site_potentials(pot, at)], frac=pos.tolist(), gap=Ec - Ev, mag=moment(os.path.join(wd, tag + '.out')))


def stage_sl(np_, wd):
    """The line-up twice: from the relaxation itself (60 Ry, 2x2x1, references at 60 Ry) and from a final run (90 Ry, 3x3x1)."""
    r = load(); U = r['U']; nf, ng = 4, 4; t3 = np.array([.5, .5, 1.])
    cell, sym, frac, plane = superlattice(r['squeeze'], nf, ng)
    out = Q.run_pw('sl_rlx', text('sl_rlx', cell, sym, resume('sl_rlx', wd, len(sym), frac), (2, 2, 1), 60, U, 'relax'), np_, wd)
    pos = np.array(Q.last_positions(out, len(sym)))
    lo = r.setdefault('ecut60', {'U': U})
    if 'offset' not in lo:
        lo['sl'] = stack('sl_rlx', sym, pos, plane, wd)
        sf, sg = zincblende(t3, lambda p: True)[0], zincblende(t3, lambda p: False)
        lo['str'] = reference('str_ref60', A_SI * np.array([T1, T2, squeeze(t3, r['squeeze'])]), sf, r['str']['frac'], (4, 4, 4), U, np_, wd, 60)
        lo['GaP'] = reference('gap_ref60', A_SI * np.array([T1, T2, t3]), sg[0], sg[1], (4, 4, 4), 0, np_, wd, 60)
        lo['own_U%.0f' % U] = r['own_U%.0f' % U]                # the strain shift is taken at 90 Ry in offset()
        lo['offset'] = offset(dict(lo, str90=r['str']), nf, ng); save(r); print('60 Ry', lo['offset'], 'gap', lo['sl']['gap'], flush=True)
    if 'sl' not in r:
        a, b = (os.path.join(wd, f'tmp_{t}', f'{t}.save') for t in ('sl_rlx', 'sl_ref'))
        if not os.path.exists(os.path.join(b, 'charge-density.dat')):                       # from atomic densities the 90 Ry run left the right state
            shutil.rmtree(b, ignore_errors=True); shutil.copytree(a, b)
        Q.run_pw('sl_ref', text('sl_ref', cell, sym, pos, (3, 3, 1), 90, U, from_file=True, gentle=True), np_, wd)
        r['sl'] = stack('sl_ref', sym, pos, plane, wd); save(r)
    r['offset'] = offset(r, nf, ng); save(r); print(r['offset'], flush=True)


def stage_hyb(np_, wd):
    """Bulk valence top against the mean potential in PBE, PBE+U and HSE06 (own lattice, 60 Ry, 2x2x2). HSE06 is known to open d-electron gaps too far, so both
    HSE06 itself and the point between PBE and HSE06 that gives the PBE+U gap (a hybrid with less exchange) are kept: their spread is the uncertainty."""
    r = load(); h = r.setdefault('hyb', {}); cell, sym, frac = own_cell(); k = (2, 2, 2)
    for t, U in (('hyb_pbeu', r['U']), ('hyb_pbe', 0), ('hyb_hse', 0)):
        if t in h:
            continue
        inp = text(t, cell, sym, frac, k, 60, U, from_file=t != 'hyb_pbeu')
        if t != 'hyb_pbeu':
            a, b = (os.path.join(wd, f'tmp_{x}', f'{x}.save') for x in ('hyb_pbeu', t))
            shutil.rmtree(b, ignore_errors=True); os.makedirs(b)
            for f in os.listdir(a):
                if f.startswith('charge-density'):
                    shutil.copy(os.path.join(a, f), b)
        if t == 'hyb_hse':
            inp = hybrid(inp.replace(", startingpot='file'", ''), 2, 120.0)
        Q.run_pw(t, inp, np_, wd)
        Ev, Ec = edges(t, wd); pot, _ = Q.potential_and_atoms(t, wd)
        h[t] = dict(Ev=float(Ev - pot.mean()), gap=float(Ec - Ev), mag=moment(os.path.join(wd, t + '.out'))); save(r); print(t, h[t], flush=True)
    h['shift'] = hybrid_shift(h); save(r); print(h['shift'], flush=True)


def hybrid_shift(h, si=-0.382):
    """Change (eV) of Ev(CuFeS2) - Ev(Si) against PBE+U / PBE: with HSE06 on both sides, and with the exchange share that gives the PBE+U gap. si: HSE06 - PBE of Ev(Si)
    (results/dft_hse_edges_sr.json, same definition)."""
    u, p, x = h['hyb_pbeu'], h['hyb_pbe'], h['hyb_hse']
    f = (u['gap'] - p['gap']) / (x['gap'] - p['gap'])            # share of the way from PBE to HSE06
    return dict(hse=x['Ev'] - u['Ev'] - si, tuned=p['Ev'] + f * (x['Ev'] - p['Ev']) - u['Ev'] - si, share=f, gap_hse=x['gap'])


def layers001(seq, h):
    """Zincblende stack along [001], a x a in the plane. seq: one (cation, [anion, anion]) per plane, cation 'M' = Cu + Fe, or a pair of cations; h: spacing above each plane (units a/2).
    Cation planes are numbered 0, 1, ...; the anion plane above plane p has the number p + 0.5. The metal planes must start at plane 0."""
    z = np.concatenate([[0], np.cumsum(h)]) / 2                 # units of a
    sym, cart, plane = [], [], []
    for p, (cat, an) in enumerate(seq):
        for j, (x, y) in enumerate([(0, 0), (.5, .5)] if p % 2 == 0 else [(0, .5), (.5, 0)]):
            sym += [cation((x, y, p / 2)) if cat == 'M' else cat if isinstance(cat, str) else cat[j], an[j]]
            cart += [[x, y, z[p]], [(x + .25) % 1, (y + .25) % 1, (z[p] + z[p + 1]) / 2]]; plane += [p, p + .5]
    cell = np.diag([1, 1, z[-1]])
    return A_SI * cell, sym, np.array(cart) @ np.linalg.inv(cell), np.array(plane)


def superlattice001(s, nf=4, ng=4):
    """nf cation planes of CuFeS2 (spacing scaled by s) and ng of GaP; both contact anion planes hold one S and one P."""
    N = nf + ng; h = [s if p < nf - 1 else (1 + s) / 2 if p in (nf - 1, N - 1) else 1. for p in range(N)]
    return layers001([('M' if p < nf else 'Ga', ['S', 'P'] if p in (nf - 1, N - 1) else ['S', 'S'] if p < nf else ['P', 'P']) for p in range(N)], h)


def lifted001(s, nf=4, ng=6):
    """superlattice001 with the P of the two contact planes complete and the outer Ga planes half Si."""
    N = nf + ng; h = [s if p < nf - 1 else (1 + s) / 2 if p in (nf - 1, N - 1) else 1. for p in range(N)]
    return layers001([('M' if p < nf else ('Si', 'Ga') if p in (nf, N - 1) else 'Ga', ['S', 'S'] if p < nf - 1 else ['P', 'P']) for p in range(N)], h)


def full_stack(s, nf=4, nb=2, ns=4):
    """nf planes CuFeS2 | S/P | nb planes GaP | P/Si | ns planes Si | P/Si | nb planes GaP | S/P: both contacts neutral, the two halves alike."""
    seq = [('M', ['S', 'S'])] * (nf - 1) + [('M', ['S', 'P'])] + [('Ga', ['P', 'P'])] * (nb - 1) + [('Ga', ['P', 'Si'])]
    seq += [('Si', ['Si', 'Si'])] * (ns - 1) + [('Si', ['P', 'Si'])] + [('Ga', ['P', 'P'])] * (nb - 1) + [('Ga', ['S', 'P'])]
    N = len(seq); h = [s if p < nf - 1 else (1 + s) / 2 if p in (nf - 1, N - 1) else 1. for p in range(N)]
    return layers001(seq, h)


def stage_c001(np_, wd, nf=4, ng=4):
    """All at 60 Ry except the spacing; compare with ecut60.offset, the (110) face at the same cut-off (90 Ry moved that one by -0.10 eV)."""
    r = load(); U = r['U']; c = r.setdefault('c001', {'U': U, 'E': {}}); E, start = c['E'], None
    for s in (0.92, 0.94, 0.96):
        if str(s) not in E:
            t = 'c001_%g' % s; cell, sym, frac = own_cell(A_SI, 2 * A_SI * s)
            out = Q.run_pw(t, text(t, cell, sym, resume(t, wd, len(sym), frac if start is None else start), (3, 3, 3), 60, U, 'relax'), np_, wd)
            E[str(s)] = [Q.energy(out), np.array(Q.last_positions(out, len(sym))).tolist()]; save(r); print(t, E[str(s)][0], flush=True)
        start = E[str(s)][1]
    e90 = c.setdefault('E90', {})                               # 60 Ry is too coarse for the spacing: its three energies bend downward (54 and 7 meV steps)
    for k in E:
        if k not in e90:
            t = f'c001_{k}_90'; cell, sym, _ = own_cell(A_SI, 2 * A_SI * float(k))
            e90[k] = Q.energy(Q.run_pw(t, text(t, cell, sym, E[k][1], (3, 3, 3), 90, U), np_, wd)); save(r); print(t, e90[k], flush=True)
    c['squeeze'] = minimum(e90, .90, .99); near = min(E, key=lambda x: abs(float(x) - c['squeeze']))
    if 'str' not in c:
        cell, sym, _ = own_cell(A_SI, 2 * A_SI * c['squeeze'])
        c['str'] = reference('c001_ref', cell, sym, E[near][1], (4, 4, 4), U, np_, wd, 60)
        c['own_U%.0f' % U] = reference('own_ref60', *own_cell(), (4, 4, 4), U, np_, wd, 60)
        c['GaP'] = r['ecut60']['GaP']; save(r); print('squeeze', c['squeeze'], c['str'], c['own_U%.0f' % U], flush=True)
    if 'sl' not in c:
        cell, sym, frac, plane = superlattice001(c['squeeze'], nf, ng); t = 'c001_sl'
        out = Q.run_pw(t, text(t, cell, sym, resume(t, wd, len(sym), frac), (3, 3, 1), 60, U, 'relax'), np_, wd)
        c['sl'] = stack(t, sym, np.array(Q.last_positions(out, len(sym))), plane, wd)
    c['offset'] = offset(c, nf, ng); c['shift_110'] = c['offset']['own_lattice'] - r['ecut60']['offset']['own_lattice']
    save(r); print(dict(c['offset'], shift_110=c['shift_110'], gap=c['sl']['gap']), flush=True)


def stage_c001_90(np_, wd, nf=4, ng=4):
    """The (001) line-up at 90 Ry with the 60 Ry positions, started from the 60 Ry density."""
    r = load(); U = r['U']; c = r['c001']; q = c.setdefault('ecut90', {'U': U, 'own_U%.0f' % U: r['own_U%.0f' % U], 'GaP': r['GaP']})
    cell, sym, _, plane = superlattice001(c['squeeze'], nf, ng); near = min(c['E'], key=lambda x: abs(float(x) - c['squeeze']))
    if 'str' not in q:
        b, sb, _ = own_cell(A_SI, 2 * A_SI * c['squeeze'])
        q['str'] = reference('c001_ref90', b, sb, c['E'][near][1], (4, 4, 4), U, np_, wd); save(r)
    if 'sl' not in q:
        a, b = (os.path.join(wd, f'tmp_{t}', f'{t}.save') for t in ('c001_sl', 'c001_sl90'))
        if not os.path.exists(os.path.join(b, 'charge-density.dat')):
            shutil.rmtree(b, ignore_errors=True); shutil.copytree(a, b)
        pos = np.array(c['sl']['frac']); Q.run_pw('c001_sl90', text('c001_sl90', cell, sym, pos, (3, 3, 1), 90, U, from_file=True).replace('1d-8', '1d-7'), np_, wd)
        q['sl'] = stack('c001_sl90', sym, pos, plane, wd)
    q['offset'] = offset(q, nf, ng); q['shift_110'] = q['offset']['own_lattice'] - r['offset']['own_lattice']
    save(r); print(dict(q['offset'], shift_110=q['shift_110'], gap=q['sl']['gap']), flush=True)


def full_start(c, nf, nb, ns):
    """Start of the full stack: near the CuFeS2 contacts the atoms are moved as in the relaxed c001 stack (both sides counted from their end)."""
    cell, sym, frac, plane = full_stack(c['squeeze'], nf, nb, ns); N = nf + 2 * nb + ns
    c0, _, f0, p0 = superlattice001(c['squeeze'], nf, len(set(c['sl']['plane'])) // 2 - nf); n0 = int(p0.max()) + 1
    d = np.array(c['sl']['frac']) - f0; d = (d - np.round(d)) @ c0
    for p in sorted(set(plane)):
        q = p if p <= nf else p - N + n0 if p >= N - 1 else None
        if q is not None:
            frac[plane == p] += d[p0 == q] @ np.linalg.inv(cell)
    return cell, sym, frac, plane


def stage_full(np_, wd, nf=4, nb=2, ns=4):
    r = load(); U = r['U']; c = r['c001']; g = r.setdefault('full', {'nf': nf, 'nb': nb, 'ns': ns})
    if 'Si' not in g:
        t3 = np.array([.5, .5, 1.]); sy, fr, _ = zincblende(t3, lambda p: False)
        g['Si'] = reference('si_ref60', A_SI * np.array([T1, T2, t3]), ['Si'] * len(sy), fr, (4, 4, 4), 0, np_, wd, 60); save(r)
    cell, sym, frac, plane = full_start(c, nf, nb, ns); t = 'full'
    if 'sl' not in g:
        out = Q.run_pw(t, text(t, cell, sym, resume(t, wd, len(sym), frac), (3, 3, 1), 60, U, 'relax'), np_, wd)
        g['sl'] = stack(t, sym, np.array(Q.last_positions(out, len(sym))), plane, wd)
    g['offset'] = offset_full(g, c, nf, nb, ns); save(r); print(dict(g['offset'], gap=g['sl']['gap']), flush=True)


def stage_lift(np_, wd, nf=4, ng=6):
    r = load(); U = r['U']; c = r['c001']; g = r.setdefault('lift', {'nf': nf, 'ng': ng}); t = 'lift'
    cell, sym, frac, plane = lifted001(c['squeeze'], nf, ng)
    c0, _, f0, p0 = superlattice001(c['squeeze']); d = np.array(c['sl']['frac']) - f0; d = (d - np.round(d)) @ c0
    for p in range(nf):                                         # metal planes start as relaxed in the c001 stack
        frac[plane == p] += d[p0 == p] @ np.linalg.inv(cell)
    if 'sl' not in g:
        out = Q.run_pw(t, text(t, cell, sym, resume(t, wd, len(sym), frac), (3, 3, 1), 60, U, 'relax'), np_, wd)
        g['sl'] = stack(t, sym, np.array(Q.last_positions(out, len(sym))), plane, wd)
    q = dict(c, sl=g['sl']); g['offset'] = offset(q, nf, ng, 2); save(r); print(dict(g['offset'], gap=g['sl']['gap']), flush=True)
    N = nf + ng; V = np.array(g['sl']['V']); at = np.array(sym); m = (plane >= nf + 2) & (plane <= N - 3)
    Ev = np.mean([c['GaP']['Ev'] + V[m & (at == e)].mean() - c['GaP'][k] for e, k in (('Ga', 'Vcat'), ('P', 'Van'))])
    part = {'CuFeS2': lambda q: q <= nf - 1, 'P at the contact': lambda q: (q == nf - .5) | (q == N - .5), 'Si/Ga plane': lambda q: (q == nf) | (q == N - 1), 'GaP': lambda q: (q > nf) & (q < N - 1)}
    g['states'] = gamma_states(t, cell, g['sl'], wd, np_, U, lambda p, z: shares(p, z, plane, part), Ev); save(r)


def shares(p, z, plane, part):
    """Shares of a planar charge profile p (fractional heights z of the atoms, plane numbers); every grid height goes to its nearest atomic plane."""
    pl = np.array(sorted(set(plane))); zp = np.array([np.angle(np.exp(2j * np.pi * z[plane == q]).mean()) / 2 / np.pi % 1 for q in pl])
    g = np.arange(len(p)) / len(p); d = np.abs((g[:, None] - zp[None] + .5) % 1 - .5); q = pl[d.argmin(1)]
    return {k: round(float(p[m(q)].sum() / p.sum()), 3) for k, m in part.items()}


def layer_shares(p, z, plane, nf, nb, ns):
    """Shares by layer of the full stack."""
    N = nf + 2 * nb + ns
    return shares(p, z, plane, {
        'CuFeS2': lambda q: q <= nf - 1, 'S/P plane': lambda q: (q == nf - .5) | (q == N - .5),
        'GaP': lambda q: ((q >= nf) & (q < nf + nb - .5)) | ((q >= nf + nb + ns) & (q < N - .5)),
        'P/Si plane': lambda q: (q == nf + nb - .5) | (q == nf + nb + ns - .5), 'Si at the contact': lambda q: (q == nf + nb) | (q == nf + nb + ns - 1),
        'Si inside': lambda q: (q > nf + nb) & (q < nf + nb + ns - 1)})


def stage_states(np_, wd):
    r = load(); g = r['full']; s = g['sl']; cell = full_start(r['c001'], g['nf'], g['nb'], g['ns'])[0]
    g['states'] = gamma_states('full', cell, s, wd, np_, r['U'], lambda p, z: layer_shares(p, z, np.array(s['plane']), g['nf'], g['nb'], g['ns'])); save(r)


def bands_at(tag, k, wd, np_, U):
    """Highest filled and lowest empty level (eV) at the wave vectors k (1/A, without 2 pi) of CuFeS2 on its own lattice, from the density of own_ref60."""
    cell, sym, frac = own_cell(); dst = os.path.join(wd, f'tmp_{tag}', f'{tag}.save'); shutil.rmtree(dst, ignore_errors=True)
    shutil.copytree(os.path.join(wd, 'tmp_own_ref60', 'own_ref60.save'), dst); Q.run_pw(tag, k_input(tag, cell, sym, frac, k, U), np_, wd)
    bs = ET.parse(os.path.join(dst, 'data-file-schema.xml')).getroot().find('.//band_structure'); n = int(round(float(bs.find('nelec').text) / 2))
    e = np.array([np.array(q.find('eigenvalues').text.split(), float).reshape(2, -1) for q in bs.findall('ks_energies')]) * HA
    assert len(e) == len(k), (len(e), len(k))
    return e[:, :, n - 1].max(1), e[:, :, n].min(1)


def k_input(tag, cell, sym, frac, k, U):
    t = text(tag, cell, sym, frac, (1, 1, 1), 60, U, 'nscf').replace(' tprnfor=.true.,', '').replace('&system\n', '&system\n nosym=.true., noinv=.true.,\n')
    rows = ''.join(' %.8f %.8f %.8f 1\n' % tuple(q) for q in np.round(np.atleast_2d(k) @ np.asarray(cell).T, 8) + 0.)      # crystal coordinates
    head, tail = t.split('K_POINTS automatic\n'); return head + f'K_POINTS crystal\n{len(np.atleast_2d(k))}\n' + rows + tail.split('\n', 1)[1]


def inverse_masses(k, e, k0):
    """Fit e = e0 + g q + H2M (2 pi)^2 sum q_i^2 / m_i around k0; masses along x, y, z in m0 (negative for a valence top)."""
    q = 2 * np.pi * (np.asarray(k) - k0); c = np.linalg.lstsq(np.hstack([np.ones((len(q), 1)), q, q ** 2]), e, rcond=None)[0]
    return 3.80998 / c[4:]


def stage_mass(np_, wd):
    """Where the band edges of CuFeS2 lie in the zone and how heavy the carriers are (own lattice, PBE+U, 60 Ry)."""
    r = load(); cell, _, _ = own_cell(); rec = np.linalg.inv(cell).T; g = np.array(np.meshgrid(*[np.arange(6)] * 3, indexing='ij')).reshape(3, -1).T / 6
    g = np.array([x for x in g if tuple(np.round(x * 6)) <= tuple(np.round(-x * 6) % 6)]); u = np.eye(3)
    lines = np.concatenate([np.linspace(0, b, 9)[1:, None] * d for d, b in ((u[0], .5 / A_OWN), (u[2], 1 / C_OWN), ((u[0] + u[1]) / 2 ** .5, .7 / A_OWN))])
    k = np.concatenate([g @ rec, lines]); up, lo = bands_at('mass_grid', k, wd, np_, r['U']); m = r['mass'] = {}
    for name, e, i in (('hole', up, up.argmax()), ('electron', lo, lo.argmin())):
        q = np.concatenate([[0 * u[0]]] + [[s * d * u[j]] for j in range(3) for d in (.004, .008) for s in (1, -1)]) + k[i]      # up to 0.05 1/A with 2 pi
        a, b = bands_at('mass_' + name, q, wd, np_, r['U']); x = inverse_masses(q, a if name == 'hole' else b, k[i])
        m[name] = dict(k=k[i].tolist(), E=float(e[i]), gamma=float(e[0]), mass=[float(v) for v in x]); save(r); print(name, m[name], flush=True)
    m['gap'] = m['electron']['E'] - m['hole']['E']; save(r); print('gap', m['gap'], flush=True)


def optics_inputs(U, nbnd=90, k=6):
    cell, sym, frac = own_cell(); t = text('optics', cell, sym, frac, (k, k, k), 60, U, 'nscf').replace(' tprnfor=.true.,', '')
    t = re.sub(r'nbnd=\d+', f'nbnd={nbnd}, nosym=.true., noinv=.true.', t)                       # epsilon.x wants the full uniform grid
    return t, ("&inputpp\n  outdir='./tmp_optics', prefix='optics', calculation='eps'\n/\n&energy_grid\n"
               "  smeartype='gauss', intersmear=0.05, intrasmear=0.05, wmin=0.0, wmax=4.0, nw=401, shift=0.0\n/\n")


def stage_optics(np_, wd):
    """Dielectric function of CuFeS2 (own lattice, PBE+U, no local fields, no excitons), mean of the three directions."""
    r = load(); dst = os.path.join(wd, 'tmp_optics', 'optics.save'); shutil.rmtree(dst, ignore_errors=True)
    shutil.copytree(os.path.join(wd, 'tmp_own_ref60', 'own_ref60.save'), dst); a, b = optics_inputs(r['U'])
    Q.run_pw('optics_nscf', a, np_, wd)                              # other name than the prefix: run_pw deletes the wavefunctions of tmp_<name>
    Q.run_pw('optics_eps', b, 1, wd, prog='epsilon.x', nk=False); er, ei = (np.loadtxt(os.path.join(wd, f'{n}_optics.dat'), comments='#') for n in ('epsr', 'epsi'))
    for f in glob.glob(os.path.join(dst, 'wfc*.dat')) + glob.glob(os.path.join(wd, 'tmp_optics', 'optics.wfc*')):
        os.remove(f)
    r['optics'] = dict(E=er[::2, 0].tolist(), e1=er[::2, 1:4].mean(1).round(4).tolist(), e2=ei[::2, 1:4].mean(1).round(4).tolist(), gap=r['c001']['own_U%.0f' % r['U']]['gap'])
    save(r); print('eps1(0) %.1f' % er[1, 1:4].mean(), 'absorption (1/cm) at 0.6 / 0.8 / 1.0 / 1.5 eV:', ['%.1e' % absorption(r['optics'], x) for x in (.6, .8, 1., 1.5)], flush=True)


def absorption(o, E, gap=.55):
    """1/cm at the energy E (eV), with the calculated onset moved to the measured gap."""
    x = E - (gap - o['gap']); e = np.interp(x, o['E'], o['e1']) + 1j * np.interp(x, o['E'], o['e2'])
    return float(2 * E / 1.97327e-5 * np.sqrt(e).imag)


def gamma_states(run, cell, s, wd, np_, U, share, Ev=None):
    """States around the gap at Gamma of a finished run (stack s): energy against the top filled one, and against Ev if given; share per layer."""
    import subprocess
    from ase.io.cube import read_cube_data
    qe, mpi, _ = Q.env(); t = run + '_g'; out = []
    dst = os.path.join(wd, f'tmp_{t}', f'{t}.save'); shutil.rmtree(dst, ignore_errors=True); shutil.copytree(os.path.join(wd, f'tmp_{run}', f'{run}.save'), dst)
    inp = text(t, cell, s['sym'], np.array(s['frac']), (1, 1, 1), 60, U, 'nscf').replace(' tprnfor=.true.,', '')
    open(os.path.join(wd, t + '.in'), 'w').write(inp)
    subprocess.run(f'cd {wd} && {mpi} -np {np_} {qe}/pw.x -nk 2 -in {t}.in > {t}.out 2>&1', shell=True, check=True)
    bs = ET.parse(os.path.join(dst, 'data-file-schema.xml')).getroot().find('.//band_structure'); n = int(round(float(bs.find('nelec').text) / 2))
    e = np.array(bs.find('ks_energies').find('eigenvalues').text.split(), float)[:int(bs.find('nbnd_up').text)] * HA
    for b in range(n - 2, n + 5):
        open(os.path.join(wd, 'psi.in'), 'w').write(f"&inputpp\n prefix='{t}', outdir='./tmp_{t}', filplot='psi', plot_num=7, kpoint(1)=1, kband(1)={b}\n/\n"
                                                    "&plot\n iflag=3, output_format=6, fileout='psi.cube'\n/\n")
        subprocess.run(f'cd {wd} && {qe}/pp.x -in psi.in > psi.out 2>&1', shell=True, check=True)
        rho, _ = read_cube_data(os.path.join(wd, 'psi.cube'))
        out.append(dict(E=round(float(e[b - 1] - e[n - 1]), 3), filled=b <= n, share=share(np.abs(rho).sum(axis=(0, 1)), np.array(s['frac'])[:, 2])))
        if Ev is not None:
            out[-1]['E_GaP'] = round(float(e[b - 1] - Ev), 3)
        print(out[-1], flush=True)
    shutil.rmtree(os.path.join(wd, f'tmp_{t}'))
    return out


def offset_full(g, c, nf, nb, ns):
    """Ev(CuFeS2) - Ev(Si) from the middle planes of both. Compare with c001.offset + the P contact of GaP on silicon (mixed001.json, 0.00 eV)."""
    p, V, an = np.array(g['sl']['plane']), np.array(g['sl']['V']), np.array([s in ('S', 'P') for s in g['sl']['sym']])
    f, si = (p >= 1) & (p <= nf - 2), (p >= nf + nb + 1) & (p <= nf + nb + ns - 2)
    Ev = g['Si']['Ev'] + V[si].mean() - g['Si']['Vcat']
    d = [c['str']['Ev'] + V[f & m].mean() - c['str'][k] - Ev for m, k in ((~an, 'Vcat'), (an, 'Van'))]
    return dict(strained=float(np.mean(d)), by_site=[float(x) for x in d], own_lattice=float(np.mean(d) + c['offset']['own_lattice'] - c['offset']['strained']))


def offset(r, nf, ng, m=1):
    """Ev(CuFeS2) - Ev(GaP): bulk valence tops placed on the site potentials of the middle planes. Metals and anions separately (their spread = error).
    m: first plane of the GaP that counts."""
    p, V, an = np.array(r['sl']['plane']), np.array(r['sl']['V']), np.array([s in ANION for s in r['sl']['sym']])
    f, g = (p >= 1) & (p <= nf - 2), (p >= nf + m) & (p <= nf + ng - 1 - m)      # (001) stack: anion planes have half-integer numbers
    d = [(r['str']['Ev'] + V[f & m].mean() - r['str'][k]) - (r['GaP']['Ev'] + V[g & m].mean() - r['GaP'][k]) for m, k in ((~an, 'Vcat'), (an, 'Van'))]
    o, st = r['own_U%.0f' % r['U']], r.get('str90', r['str'])  # both at 90 Ry
    strain = np.mean([(o['Ev'] - o[k]) - (st['Ev'] - st[k]) for k in ('Vcat', 'Van')])
    return dict(strained=float(np.mean(d)), by_site=[float(x) for x in d], own_lattice=float(np.mean(d) + strain))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--stage', choices=['own', 'str', 'sl', 'hyb', 'c001', 'c001_90', 'full', 'states', 'lift', 'mass', 'optics'], required=True); ap.add_argument('--np', type=int, default=4); ap.add_argument('--nk', type=int)
    a = ap.parse_args()
    Q.NK = a.nk; os.makedirs(WORK, exist_ok=True)
    dict(own=stage_own, str=stage_str, sl=stage_sl, hyb=stage_hyb, c001=stage_c001, c001_90=stage_c001_90, full=stage_full, states=stage_states, lift=stage_lift, mass=stage_mass, optics=stage_optics)[a.stage](a.np, WORK)
