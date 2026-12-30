"""Where do the bands of cubic VFeAs sit on Si(001)? PBE, no spin.

VFeAs (half-Heusler, 18 electrons): Fe and As form a zincblende lattice that continues silicon's, V fills the octahedral holes. +0.6 % against silicon, PBE gap 0.36 eV (top at L, bottom at X).
Counting electrons (Fe keeps a full d shell, i.e. gives -2; V 5, As 5, Si 4; two per bond): a VAs plane carries +6 per surface site pair and a full Fe plane -6, so the film may only touch silicon with half a plane.
Contact used here: half of the last Fe plane is replaced by Si. The whole stack then has closed shells and no field.
    ref    film strained to silicon in the plane, c relaxed (90 Ry); valence top and conduction bottom against the mean potential (60 Ry)
    stack  7 planes Si | Fe + Si | VAs Fe VAs Fe VAs Fe VAs | Fe + Si, a x a, 40 atoms, relaxed at 60 Ry; line-up from the potential
    hyb    gap and valence top against the mean potential in HSE06 instead of PBE, for VFeAs and VCoGe (own lattices, 4x4x4)
    mix    (VFeAs)(VCoGe) 1:1, ordered in planes, 6 atoms: lattice and gap. Both have 18 electrons and fit silicon to +0.6 / +0.8 %; VCoGe has the larger gap (0.68 eV), so the mixture should tune the gap at a fixed lattice
    optics dielectric function of VFeAs (epsilon.x, direct transitions only)
Limits: PBE; a magnetic moment on the contact iron is not allowed for; iron next to silicon would diffuse in a real device (as for CuFeS2, a GaP layer could keep it away).

    python vfeas.py --np 4 [--stage hyb | mix | optics]       -> ../results/dft_vfeas.json"""
import argparse
import glob
import json
import os
import re
import shutil

import numpy as np

import qe_dipole001 as D
import si_lattice_screen as S

Q, C = S.Q, S.C
RES = os.path.join(C.HERE, '..', 'results', 'dft_vfeas.json')
WD = os.path.join(os.path.dirname(C.WORK), 'vfeas')
A = D.A_SI
NSI, NF = 7, 7                                                    # planes of silicon; planes of the film between the two contacts


def film_cell(c):
    """Tetragonal cell of the strained film, 2 formula units."""
    u = A / 2 ** .5; return np.diag([u, u, c]), ['V', 'V', 'Fe', 'Fe', 'As', 'As'], np.array([(0, 0, 0), (.5, .5, .5), (.5, 0, .25), (0, .5, .75), (0, 0, .5), (.5, .5, 0)])


def stack(c):
    """cell, symbols, fractional positions, plane number of each atom."""
    n = NSI + NF + 2; assert n % 4 == 0; gap = [A / 4] * NSI + [c / 4] * (NF + 1) + [A / 4]; z = np.concatenate([[0], np.cumsum(gap)[:-1]]); H = float(np.sum(gap)); sym, frac, plane = [], [], []
    for i in range(n):
        xy = D.SITES[i % 4]; k = i - NSI                            # k = 0 and NF + 1: contacts; odd k: VAs
        q = [('Si', xy[0]), ('Si', xy[1])] if k < 0 else [('Fe', xy[0]), ('Si', xy[1])] if k in (0, NF + 1) else [('Fe', p) for p in xy] if k % 2 == 0 else [('As', p) for p in xy] + [('V', p) for p in D.SITES[(i + 2) % 4]]
        for s, p in q:
            sym.append(s); frac.append((*p, z[i] / H)); plane.append(i)
    return np.diag([A, A, H]), sym, np.array(frac), plane


def flat(v, H, zc, w=1.2):
    z = np.arange(len(v)) * H / len(v); m = np.abs((z - zc + H / 2) % H - H / 2) < w; return float(v[m].mean()), float(np.ptp(v[m]))


def pot(tag, wd):
    V, L = Q.potential_cube(tag, wd); return V.mean(axis=(0, 1)), float(L[2]), float(V.mean())


def main(np_):
    os.makedirs(WD, exist_ok=True); r = json.load(open(RES)) if os.path.exists(RES) else {}
    save = lambda: json.dump(r, open(RES, 'w'), indent=1)                                            # noqa: E731
    if 'ref' not in r:
        cell, sym, frac = film_cell(5.52); Q.NK = 4
        t = S.text('film_vc', cell, sym, frac, 1, 'vc-relax').replace(' 1 1 1 0 0 0', ' 8 8 6 0 0 0').replace('press_conv_thr=0.3', "press_conv_thr=0.3, cell_dofree='z'")
        out = Q.run_pw('film_vc', t, np_, WD); cell = S.final_cell(out); frac = Q.last_positions(out, len(sym))
        Q.run_pw('film', S.text('film', cell, sym, frac, 1, 'scf', ecut=60).replace(' 1 1 1 0 0 0', ' 8 8 6 0 0 0'), np_, WD); Ev, Ec = C.edges('film', WD); V = pot('film', WD)[2]
        si = D.reference('Si', 60, np_); r['ref'] = dict(c=float(cell[2, 2]), Ev=float(Ev - V), Ec=float(Ec - V), Si=si); save(); print('ref', r['ref'], flush=True)
    if 'stack' not in r:
        Q.NK = 2; cell, sym, frac, plane = stack(r['ref']['c']); o = os.path.join(WD, 'stack.out')
        if os.path.exists(o) and not os.path.exists(os.path.join(WD, 'stack.done')):
            frac = Q.last_positions(open(o).read(), len(sym)) or frac
        t = S.text('stack', cell, sym, frac, 1, 'relax', ecut=60).replace(' 1 1 1 0 0 0', ' 2 2 1 1 1 0').replace('conv_thr=1d-9, mixing_beta=0.3', "conv_thr=1d-7, mixing_beta=0.2, mixing_mode='local-TF'").replace('forc_conv_thr=1d-3', 'forc_conv_thr=2d-3')
        out = Q.run_pw('stack', t, np_, WD); f = np.array(Q.last_positions(out, len(sym))); v, H, _ = pot('stack', WD); m = Q.macro_average(v, H, [A / 4, r['ref']['c'] / 2])
        pl = np.array(plane); mid = lambda i: float(f[pl == i, 2].mean() % 1 * H)                    # noqa: E731
        (a, fa), (b, fb) = flat(m, H, mid(NSI // 2)), flat(m, H, mid(NSI + (NF + 1) // 2)); Ev, Ec = C.edges('stack', WD); s = r['ref']
        r['stack'] = dict(step=b - a, flat_Si=fa, flat_film=fb, gap=float(Ec - Ev), Ev=b - a + s['Ev'] - s['Si']['top'], Ec=b - a + s['Ec'] - s['Si']['top'], z=(f[:, 2] * H).round(3).tolist(), plane=plane, settled='bfgs converged' in out); save()
        print(f'VFeAs on Si(001), PBE: valence top {r["stack"]["Ev"]:+.3f} eV, conduction bottom {r["stack"]["Ec"]:+.3f} eV against the valence top of silicon; gap of the stack {r["stack"]["gap"]:+.2f} eV; flat within {1e3 * max(fa, fb):.0f} meV', flush=True)


def load():
    return json.load(open(RES))


def save(r):
    json.dump(r, open(RES, 'w'), indent=1)


def primitive(n):
    a = json.load(open(S.RES))[n]['a']; return a * S.FCC, list(S.LIST[n][1]), np.array([(0, 0, 0), (.25,) * 3, (.5,) * 3])


def direct(tag, wd):
    """Smallest direct gap (eV) on the grid of a finished run without spin."""
    b = C.ET.parse(os.path.join(wd, f'tmp_{tag}', f'{tag}.save', 'data-file-schema.xml')).getroot().find('.//band_structure'); n = int(round(float(b.find('nelec').text) / 2))
    e = np.array([k.find('eigenvalues').text.split() for k in b.findall('ks_energies')], float) * C.HA; return float((e[:, n] - e[:, n - 1]).min())


def grid(t, k):
    assert t.count(' 1 1 1 0 0 0') == 1; return t.replace(' 1 1 1 0 0 0', ' %d %d %d 0 0 0' % k)


def density(a, b):
    x, y = (os.path.join(WD, f'tmp_{q}', f'{q}.save') for q in (a, b)); shutil.rmtree(y, ignore_errors=True); os.makedirs(y); shutil.copy(os.path.join(x, 'charge-density.dat'), y)


def stage_hyb(np_):
    r = load(); h = r.setdefault('hyb', {}); Q.NK = 4
    for n in ('VFeAs', 'VCoGe'):
        cell, sym, frac = primitive(n)
        for f in ('pbe', 'hse'):
            t = f'{n}_{f}'
            if t in h:
                continue
            x = grid(S.text(t, cell, sym, frac, 1, 'scf', ecut=60), (4, 4, 4)).replace(' tprnfor=.true., tstress=.true.,', '')
            if f == 'hse' and not os.path.exists(os.path.join(WD, t + '.done')):
                density(f'{n}_pbe', t)
            Q.run_pw(t, C.hybrid(x, 2, 120.) if f == 'hse' else x, np_, WD); Ev, Ec = C.edges(t, WD); h[t] = dict(Ev=float(Ev - pot(t, WD)[2]), gap=float(Ec - Ev), direct=direct(t, WD)); save(r); print(t, h[t], flush=True)
        h[n] = h[f'{n}_hse']['Ev'] - h[f'{n}_pbe']['Ev'] + .382; save(r)
        print(f'{n}: HSE06 on both sides moves the valence top by {h[n]:+.3f} eV against silicon; gap {h[f"{n}_pbe"]["gap"]:.2f} -> {h[f"{n}_hse"]["gap"]:.2f} eV', flush=True)


def stage_mix(np_):
    r = load(); Q.NK = 4
    if 'mix' not in r:
        cell, _, frac = film_cell(5.52); sym = ['V', 'V', 'Fe', 'Co', 'As', 'Ge']
        out = Q.run_pw('mix_vc', grid(S.text('mix_vc', cell, sym, frac, 1, 'vc-relax'), (6, 6, 4)), np_, WD); cell, frac = S.final_cell(out), Q.last_positions(out, 6)
        Q.run_pw('mix', grid(S.text('mix', cell, sym, frac, 1, 'scf'), (10, 10, 8)), np_, WD); Ev, Ec = C.edges('mix', WD); a = float(2 * abs(np.linalg.det(cell))) ** (1 / 3)
        r['mix'] = dict(a=a, mismatch=a / A - 1, gap=float(Ec - Ev), direct=direct('mix', WD)); save(r)
    print('mix', r['mix'], flush=True)


def stage_optics(np_):
    r = load(); Q.NK = 4; dst = os.path.join(WD, 'tmp_optics', 'optics.save'); cell, sym, frac = primitive('VFeAs')
    if not os.path.exists(os.path.join(WD, 'optics_nscf.done')):
        shutil.rmtree(dst, ignore_errors=True); shutil.copytree(os.path.join(WD, 'tmp_VFeAs_pbe', 'VFeAs_pbe.save'), dst)
    x = grid(S.text('optics', cell, sym, frac, 1, 'nscf', ecut=60), (10, 10, 10)).replace(' tprnfor=.true., tstress=.true.,', ''); x = re.sub(r'nbnd=\d+', 'nbnd=40, nosym=.true., noinv=.true.', x)
    Q.run_pw('optics_nscf', x, np_, WD); Q.run_pw('optics_eps', C.optics_inputs(0)[1], 1, WD, prog='epsilon.x', nk=False); er, ei = (np.loadtxt(os.path.join(WD, f'{q}_optics.dat'), comments='#') for q in ('epsr', 'epsi'))
    for f in glob.glob(os.path.join(dst, 'wfc*.dat')) + glob.glob(os.path.join(WD, 'tmp_optics', 'optics.wfc*')):
        os.remove(f)
    o = r['optics'] = dict(E=er[::2, 0].tolist(), e1=er[::2, 1:4].mean(1).round(4).tolist(), e2=ei[::2, 1:4].mean(1).round(4).tolist(), gap=r['hyb']['VFeAs_pbe']['gap']); save(r)
    print('eps1(0) %.1f' % er[1, 1:4].mean(), 'absorption (1/cm) at 0.8 / 1.0 / 1.2 / 1.5 eV:', ['%.1e' % C.absorption(o, e, o['gap']) for e in (.8, 1., 1.2, 1.5)], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('--np', type=int, default=4); p.add_argument('--stage', choices=['stack', 'hyb', 'mix', 'optics'], default='stack'); a = p.parse_args()
    dict(stack=main, hyb=stage_hyb, mix=stage_mix, optics=stage_optics)[a.stage](a.np)
