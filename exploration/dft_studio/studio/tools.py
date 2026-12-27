"""Instant tools: everything that needs no DFT run. Structure editing, X-ray pattern, Brillouin zone, empirical bands, pores, carriers, junctions.

Each function states its model in one line; tests/test_tools.py compares with textbook numbers or an independent code."""

import math

import numpy as np
from ase import Atoms
from ase.data import atomic_numbers, covalent_radii

from . import structures as S
from .files import data

KB, EPS0 = 8.617333262e-5, 55.26349406e-4  # eV/K; e/(V Angstrom)
# van der Waals radii (A): Bondi, J. Phys. Chem. 68, 441 (1964); Alvarez, Dalton Trans. 42, 8617 (2013) for the rest (rounded)
VDW = {
    'H': 1.20,
    'C': 1.70,
    'N': 1.55,
    'O': 1.52,
    'F': 1.47,
    'Si': 2.10,
    'P': 1.80,
    'S': 1.80,
    'Cl': 1.75,
    'Br': 1.85,
    'I': 1.98,
    'B': 1.91,
    'Al': 2.25,
    'Zn': 2.39,
    'Mg': 2.51,
    'Cu': 2.38,
    'Ni': 2.40,
    'Co': 2.40,
    'Fe': 2.44,
    'Cr': 2.45,
    'V': 2.42,
    'Zr': 2.52,
    'Cd': 2.49,
    'Li': 2.12,
    'Na': 2.50,
    'K': 2.73,
    'Se': 1.82,
    'Te': 1.99,
    'Ti': 2.46,
    'Mn': 2.45,
}


def vdw(z):
    return np.array([VDW.get(s, covalent_radii[atomic_numbers[s]] + 0.9) for s in z])


# ---------------------------------------------------------------- editing
def sites(at):
    """Symmetry-distinct sites: [{index, element, count, indices}]."""
    n = len(at)
    if S.spglib is None:
        eq = np.arange(n)
    else:
        d = S.spglib.get_symmetry_dataset((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-2)
        eq = d.equivalent_atoms if d is not None else np.arange(n)
    return [
        {
            'index': int(i),
            'element': at.symbols[i],
            'count': int((eq == i).sum()),
            'indices': np.where(eq == i)[0].tolist(),
        }
        for i in np.unique(eq)
    ]


def voids(at, n=6, probe=0.6):
    """Largest empty places (candidate interstitial sites): vertices of the Voronoi tessellation, merged. [{pos (fractional), radius (A), neighbours}]."""
    from scipy.spatial import Voronoi

    T = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
    f = at.get_scaled_positions()
    P = (f[None] + T[:, None]).reshape(-1, 3) @ at.cell[:]
    Z = np.tile(at.numbers, 27)
    v = Voronoi(P).vertices
    q = np.linalg.solve(at.cell[:].T, v.T).T
    v = v[np.all((q > -1e-6) & (q < 1 - 1e-6), axis=1)]
    out = []
    if not len(v):
        return out
    D = np.linalg.norm(v[:, None] - P[None], axis=-1)
    r = (D - covalent_radii[Z]).min(1)
    for i in np.argsort(-r, kind='stable'):
        if r[i] < probe or len(out) >= n:
            break
        x = np.linalg.solve(at.cell[:].T, v[i]) % 1.0
        nb = sorted(zip(D[i], Z))
        d0 = nb[0][0]
        sig = (round(float(r[i]), 2), tuple(sorted(int(z) for d, z in nb if d < d0 + 0.15)))
        if any(o['_s'] == sig for o in out):  # the same kind of hole
            continue
        out.append(
            {
                'pos': np.round(x, 5).tolist(),
                'radius': float(r[i]),
                'neighbours': f'{len(sig[1])} atoms at {d0:.2f} A',
                '_s': sig,
            }
        )
    for o in out:
        o.pop('_s')
    return out


def edit(at, op, a):
    """One editing step; op is the name below, a its arguments."""
    at = at.copy()
    if op == 'supercell':
        return S.supercell(at, a['n'])
    if op == 'primitive':
        return S.primitive(at)
    if op == 'conventional':
        return S.conventional(at)
    if op == 'symmetrise':
        more = S.nearly(at)
        if more is None:
            raise S.StructureError(f'no higher symmetry within {S.NEARLY} A')
        return more['atoms']
    if op == 'niggli':
        from ase.build import niggli_reduce

        niggli_reduce(at)
        return at
    if op == 'substitute':
        for i in a['indices']:
            at.symbols[int(i)] = S._symbols([a['element']])[0]
        return at
    if op == 'swap':  # every atom of one element
        at.symbols[[i for i, s in enumerate(at.get_chemical_symbols()) if s == a['from']]] = S._symbols(
            [a['element']]
        )[0]
        return at
    if op == 'vacancy':
        keep = [i for i in range(len(at)) if i not in {int(x) for x in a['indices']}]
        if not keep:
            raise S.StructureError('this would remove every atom')
        return at[keep]
    if op == 'add':
        n = at + Atoms(S._symbols([a['element']]), positions=[np.array(a['pos'], float) @ at.cell[:]])
        n.cell, n.pbc = at.cell, True
        return n
    if op == 'move':
        f = at.get_scaled_positions(wrap=False)
        f[int(a['index'])] = [float(x) for x in a['pos']]
        at.set_scaled_positions(f)
        return at
    if op == 'strain':  # percent along a, b, c
        e = 1 + np.array([float(x) for x in a['percent']]) / 100
        at.set_cell(at.cell[:] * e[:, None], scale_atoms=True)
        return at
    if op == 'scale':
        at.set_cell(at.cell[:] * float(a['factor']), scale_atoms=True)
        return at
    if op == 'rattle':
        at.rattle(float(a.get('amplitude', 0.03)), seed=int(a.get('seed', 1)))
        return at
    if op == 'monolayer':
        return monolayer(at, float(a.get('vacuum', 15)))
    if op == 'molecule':
        m = molecules(at)
        fin = [x for x in m if x['finite']]
        if not fin:
            raise S.StructureError('no separate molecules were found in this crystal')
        x = fin[int(a.get('which', 0)) % len(fin)]
        M = Atoms([at.symbols[i] for i in x['indices']], positions=x['positions'])
        M.center(vacuum=float(a.get('vacuum', 5)))
        M.pbc = True
        return M
    if op == 'alloy':
        return alloy(at, a['from'], a['element'], float(a['x']), int(a.get('seed', 1)))
    raise S.StructureError(f'unknown edit {op}')


def monolayer(at, vacuum=15.0):
    """One layer of a layered crystal with empty space on both sides, layers perpendicular to z."""
    C = S.conventional(at)
    h = np.array(
        [
            abs(np.linalg.det(C.cell[:])) / np.linalg.norm(np.cross(C.cell[(i + 1) % 3], C.cell[(i + 2) % 3]))
            for i in range(3)
        ]
    )
    best = None
    for ax in range(3):
        z = np.sort(C.get_scaled_positions()[:, ax] % 1) * h[ax]
        g = np.diff(np.append(z, z[0] + h[ax]))
        if g.max() > 2.0 and (best is None or g.max() > best[0]):
            best = (float(g.max()), ax)
    if best is None:
        raise S.StructureError('this crystal is not layered: no empty gap wider than 2 A was found')
    ax = best[1]
    f = C.get_scaled_positions() % 1
    z = f[:, ax]
    o = np.argsort(z)
    zs = z[o]
    g = np.diff(np.append(zs, zs[0] + 1)) * h[ax]
    k = int(np.argmax(g))
    o = np.roll(o, -(k + 1))
    zz = z[o].copy()
    zz[zz < z[o[0]] - 1e-9] += 1
    cut = np.where(np.diff(zz) * h[ax] > 0.9 * g.max())[0]
    m = o[: cut[0] + 1] if len(cut) else o
    zm = zz[: len(m)]
    u, v = C.cell[(ax + 1) % 3], C.cell[(ax + 2) % 3]
    n = np.cross(u, v)
    n /= np.linalg.norm(n)
    a = np.linalg.norm(u)
    e1 = u / a
    e2 = np.cross(n, e1)
    R = np.array([e1, e2, n])
    f2 = f[m].copy()
    f2[:, ax] = zm
    p = (f2 @ C.cell[:]) @ R.T
    t = np.ptp(p[:, 2])
    p[:, 2] += -p[:, 2].min() + vacuum / 2
    cell = np.array([R @ u, R @ v, [0, 0, t + vacuum]])
    M = Atoms(numbers=C.numbers[m], positions=p, cell=cell, pbc=True)
    M.wrap(pbc=[1, 1, 0])
    r = S._reduce_slab(M)
    r.cell[2] = [0, 0, t + vacuum]
    return r


def alloy(at, old, new, x, seed=1, tries=400):
    """Random alloy in the given cell: a fraction x of the `old` atoms becomes `new`, picking from many random choices the one whose
    neighbour pairs are closest to a perfectly random mixture (first three shells). A small-cell stand-in for a quasi-random structure."""
    i = np.array([k for k, s in enumerate(at.get_chemical_symbols()) if s == old])
    if not len(i):
        raise S.StructureError(f'there is no {old} in this structure')
    n = int(round(x * len(i)))
    if n in (0, len(i)):
        raise S.StructureError(
            f'with {len(i)} {old} atoms, x = {x:g} means {n} replaced atoms. Make a larger supercell first'
        )
    D = at.get_all_distances(mic=True)[np.ix_(i, i)]
    sh = np.unique(np.round(D[D > 0.1], 1))[:3]
    rng = np.random.default_rng(seed)
    best = None
    c = n / len(i)
    for _ in range(tries):
        s = np.zeros(len(i))
        s[rng.choice(len(i), n, replace=False)] = 1
        e = 0
        for k, d in enumerate(sh):
            m = np.abs(np.round(D, 1) - d) < 1e-6
            e += abs((s[:, None] * s[None])[m].mean() - c * c) / (k + 1)
        if best is None or e < best[0]:
            best = (e, s)
    at = at.copy()
    for k in i[best[1] > 0]:
        at.symbols[k] = S._symbols([new])[0]
    return at


def molecules(at):
    """Bonded units of a crystal: [{formula, count?, finite, indices, positions (unwrapped)}]. A unit that connects to its own periodic image is a
    framework (or chain, or layer), not a molecule."""
    i, j, D = S.neighbours(at)
    n = len(at)
    adj = [[] for _ in range(n)]
    for a, b, d in zip(i, j, D):
        adj[a].append((b, d))
    seen, out = {}, []
    for s in range(n):
        if s in seen:
            continue
        pos = {s: at.positions[s].copy()}
        st = [s]
        fin = True
        dirs = []
        while st:
            a = st.pop()
            for b, d in adj[a]:
                p = pos[a] + d
                if b not in pos:
                    pos[b] = p
                    st.append(b)
                elif np.linalg.norm(pos[b] - p) > 0.5:
                    fin = False
                    dirs.append(pos[b] - p)
        seen.update(dict.fromkeys(pos, len(out)))
        idx = sorted(pos)
        dim = 0 if fin else int(np.linalg.matrix_rank(np.array(dirs), tol=0.3))
        out.append(
            {
                'formula': S.write_formula(at.symbols[idx]),
                'finite': fin,
                'dim': dim,
                'indices': idx,
                'positions': [pos[k].tolist() for k in idx],
                'natoms': len(idx),
            }
        )
    return out


# ---------------------------------------------------------------- X-ray powder pattern
_SF = None


def xrd(at, wavelength=1.5406, tmax=90.0):
    """Kinematic powder pattern (no temperature factor): I = |F|^2 (1 + cos^2 2t) / (sin^2 t cos t), scaled to 100."""
    global _SF
    if _SF is None:
        _SF = data('scattering_factors')
    at = S.conventional(at)
    B = np.linalg.inv(at.cell[:]).T
    gm = 2 * math.sin(math.radians(tmax / 2)) / wavelength
    N = [int(gm * np.linalg.norm(a)) + 1 for a in at.cell[:]]
    if np.prod([2 * n + 1 for n in N]) > 3e6:
        N = [min(n, 40) for n in N]
    H = np.stack(np.meshgrid(*[np.arange(-n, n + 1) for n in N], indexing='ij'), -1).reshape(-1, 3)
    g = np.linalg.norm(H @ B, axis=1)
    m = (g > 1e-6) & (g <= gm)
    H, g = H[m], g[m]
    s2 = (g / 2) ** 2
    f = at.get_scaled_positions()
    F = np.zeros(len(H), complex)
    for e in set(at.get_chemical_symbols()):
        c = np.array(_SF[e])
        ff = atomic_numbers[e] - 41.78214 * s2 * (c[:, 0][None] * np.exp(-c[:, 1][None] * s2[:, None])).sum(1)
        ix = [i for i, s in enumerate(at.get_chemical_symbols()) if s == e]
        for k in range(0, len(ix), 16):
            F += ff * np.exp(2j * math.pi * (H @ f[ix[k : k + 16]].T)).sum(1)
    t = np.arcsin(wavelength * g / 2)
    I = np.abs(F) ** 2 * (1 + np.cos(2 * t) ** 2) / (np.sin(t) ** 2 * np.cos(t))
    T2 = np.degrees(2 * t)
    o = np.argsort(T2)
    out = []
    for i in o:
        if out and abs(T2[i] - out[-1]['tt']) < 1e-3:
            out[-1]['I'] += I[i]
            out[-1]['hkl'].append(H[i])
        else:
            out.append({'tt': float(T2[i]), 'I': float(I[i]), 'hkl': [H[i]], 'd': float(1 / g[i])})
    mx = max((p['I'] for p in out), default=1) or 1
    return [
        {
            'tt': p['tt'],
            'd': p['d'],
            'I': 100 * p['I'] / mx,
            'hkl': ''.join(
                ('-' if v < 0 else '')
                + str(abs(int(v)))
                + (' ' if max(map(abs, max(p['hkl'], key=tuple))) > 9 else '')
                for v in max(p['hkl'], key=tuple)
            ),
            'mult': len(p['hkl']),
        }
        for p in out
        if p['I'] > 1e-3 * mx
    ]


# ---------------------------------------------------------------- Brillouin zone
def bz(at, npoints=120, path=None):
    """Wigner-Seitz cell of the reciprocal lattice (faces as Cartesian polygons, 1/A), special points and the standard path."""
    from scipy.spatial import Voronoi

    B = 2 * np.pi * np.linalg.inv(at.cell[:]).T
    T = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
    P = T @ B
    V = Voronoi(P)
    c = 13
    F = []
    for (a, b), r in zip(V.ridge_points, V.ridge_vertices):
        if c in (a, b) and -1 not in r:
            F.append(V.vertices[r].tolist())
    out = {'faces': F, 'b': B.tolist()}
    try:
        p = at.cell.bandpath(**S.path_options(at, path), npoints=npoints)
        out.update(
            points={k: (np.array(v) @ B).tolist() for k, v in p.special_points.items()},
            path=p.path,
            frac={k: np.round(v, 5).tolist() for k, v in p.special_points.items()},
            lattice=p.cell.get_bravais_lattice().longname,
        )
    except Exception as e:  # noqa: BLE001
        out.update(points={'G': [0, 0, 0]}, path='G', error=str(e))
    return out


def epm(name, npts=140):
    """Empirical pseudopotential bands (Cohen and Bergstresser 1966) for 14 textbook semiconductors: instant, fitted to optical data."""
    from dmtargets import epm as E

    if name not in E.FORM_FACTORS:
        raise ValueError('available: ' + ', '.join(E.FORM_FACTORS))
    m = E.EPM(name)
    r = m.path(npts=npts)
    return m, r


# ---------------------------------------------------------------- pores
def pores(at, spacing=0.3, probe=0.0):
    """Geometric pore analysis with hard van der Waals spheres on a grid.

    lcd   largest cavity diameter: the biggest sphere that fits somewhere
    pld   pore limiting diameter: the biggest sphere that can travel through the crystal (percolates in at least one direction)
    void  fraction of the volume outside all atoms (probe 0) and accessible to the centre of a probe of radius `probe`
    area  accessible surface area (m^2/g) for a nitrogen-sized probe, by sampling points on the spheres"""
    from scipy.ndimage import label

    C = at.cell[:]
    L = np.linalg.norm(C, axis=1)
    vol = at.get_volume()
    spacing = max(spacing, (vol / 6e5) ** (1 / 3))
    N = np.maximum(8, np.ceil(L / spacing)).astype(int)
    f = at.get_scaled_positions()
    r = vdw(at.get_chemical_symbols())
    inv = np.linalg.inv(C)
    hts = 1 / np.linalg.norm(inv, axis=0)
    G = np.stack(np.meshgrid(*[np.arange(n) / n for n in N], indexing='ij'), -1).reshape(-1, 3)
    d = np.full(len(G), np.inf)
    R = 14.0
    rng = [range(-int(math.ceil(R / h)) - 1, int(math.ceil(R / h)) + 2) for h in hts]
    from scipy.spatial import cKDTree

    T = np.array([[i, j, k] for i in rng[0] for j in rng[1] for k in rng[2]])
    P = (f[None] + T[:, None]).reshape(-1, 3)
    rr = np.tile(r, len(T))
    pad = R / hts
    m = np.all((-pad < P) & (1 + pad > P), axis=1)
    P, rr = P[m] @ C, rr[m]
    X = G @ C
    for q in np.unique(rr):
        t = cKDTree(P[rr == q])
        d = np.minimum(d, t.query(X)[0] - q)
    D = d.reshape(N)
    i = int(np.argmax(d))
    # refine the largest cavity
    x = X[i]
    best = d[i]
    h = spacing
    trees = [(q, cKDTree(P[rr == q])) for q in np.unique(rr)]

    def dist(Y):
        return np.min([t.query(Y)[0] - q for q, t in trees], axis=0)

    for _ in range(12):
        Y = x + h * np.array(
            [
                [a, b, c]
                for a in (-1, -0.5, 0, 0.5, 1)
                for b in (-1, -0.5, 0, 0.5, 1)
                for c in (-1, -0.5, 0, 0.5, 1)
            ]
        )
        y = dist(Y)
        k = int(np.argmax(y))
        x, best = Y[k], float(y[k])
        h /= 1.8

    def percolates(rad):
        """Along which axes a sphere can travel without end. The free pieces of the cell are joined across its faces, and each remembers by
        how many cells it is shifted against the piece it hangs on. A piece that meets itself with a shift goes on for ever."""
        lab, n = label(rad < D)
        above, shift, out = list(range(n + 1)), np.zeros((n + 1, 3), int), [False] * 3

        def root(a):
            moved = np.zeros(3, int)
            while above[a] != a:
                moved, a = moved + shift[a], above[a]
            return a, moved

        for ax in range(3):
            # The second lies in the next cell
            a, b = (
                np.take(lab, -1, ax).ravel(),
                np.take(lab, 0, ax).ravel(),
            )
            m = (a > 0) & (b > 0)
            for u, v in set(zip(a[m].tolist(), b[m].tolist())):
                (ru, su), (rv, sv) = root(u), root(v)
                way = su - sv - np.eye(3, dtype=int)[ax]
                if ru == rv:
                    out = [x or bool(w) for x, w in zip(out, way)]
                else:
                    above[rv], shift[rv] = ru, way
        return out

    lo, hi = 0.0, float(best)
    if best <= 0 or not any(percolates(1e-3)):
        pld, dirs = 0.0, [False] * 3
    else:
        for _ in range(9):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if any(percolates(mid)) else (lo, mid)
        pld, dirs = 2 * lo, percolates(max(1e-3, lo * 0.98))
    # accessible surface area, probe radius 1.86 A (N2)
    pr = 1.86
    k = np.arange(200) + 0.5
    ph, th = np.arccos(1 - 2 * k / 200), math.pi * (1 + 5**0.5) * k
    sph = np.stack([np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)], 1)
    A = 0.0
    for a in range(len(at)):
        Y = at.positions[a] + (r[a] + pr) * sph
        A += 4 * math.pi * (r[a] + pr) ** 2 * float((dist(Y) > pr - 1e-6).mean())
    mass = at.get_masses().sum()
    return {
        'lcd': 2 * float(best),
        'pld': pld,
        'channels': [bool(x) for x in dirs],
        'void': float((d > 0).mean()),
        'void_N2': float((d > pr).mean()),
        'area_m2_g': A * 1e-20 / (mass * 1.66053907e-24),
        'area_m2_cm3': A * 1e4 / vol,
        'pore_volume_cm3_g': float((d > 0).mean()) * vol * 1e-24 / (mass * 1.66053907e-24),
        'density': mass * 1.66053907 / vol,
        'center': (x @ inv % 1).tolist(),
        'spacing': float(spacing),
    }


# ---------------------------------------------------------------- carriers in a doped semiconductor
def _fermi_half(eta):
    """Fermi-Dirac integral of order 1/2, normalised so that it tends to exp(eta) far below the band edge.

    Numerical quadrature up to eta = 100; deeper in the band the zero-temperature limit is exact to 0.02 %."""
    x = np.linspace(0, 1, 401)[1:]
    u = x * 12.0
    e = u * u
    eta = np.atleast_1d(eta)
    occupation = 1 / (1 + np.exp(np.clip(e[None] - eta[:, None], -700, 700)))
    full = np.trapezoid(2 * u**2 * occupation, u, axis=1) * 2 / math.sqrt(math.pi)
    return np.where(eta >= 100, 4 / (3 * math.sqrt(math.pi)) * np.maximum(eta, 0) ** 1.5, full)


def carriers(gap, me, mh, eps, *, Nd=0.0, Ed=None, Na=0.0, Ea=None, T=None, varshni=None, valleys=1):
    """Fermi level, electrons, holes and ionised dopants against temperature (parabolic bands, Fermi-Dirac statistics, g = 2 donors, 4 acceptors).

    Energies from the valence band maximum. Ed, Ea: depths; None uses the hydrogen formula 13.6 eV m*/eps^2. Densities in cm^-3.
    me is the density-of-states mass of one conduction valley, valleys their number (Si 6, Ge 4, GaAs 1)."""
    Ed = 13.605693 * me / eps**2 if Ed is None else Ed
    Ea = 13.605693 * mh / eps**2 if Ea is None else Ea
    T = np.array(T if T is not None else np.geomspace(4, 1200, 80), float)
    out = {'T': T.tolist(), 'Ef': [], 'n': [], 'p': [], 'Nd_ion': [], 'Na_ion': [], 'ni': []}
    for t in T:
        k = KB * t
        Eg = gap - (varshni[0] * t * t / (varshni[1] + t) if varshni else 0)
        Nc, Nv = 4.82938e15 * valleys * (me * t) ** 1.5, 4.82938e15 * (mh * t) ** 1.5

        def net(E, k=k, Eg=Eg, Nc=Nc, Nv=Nv):
            n, p = Nc * _fermi_half((E - Eg) / k)[0], Nv * _fermi_half(-E / k)[0]
            nd = Nd / (1 + 2 * math.exp(min(700, (E - (Eg - Ed)) / k)))
            na = Na / (1 + 4 * math.exp(min(700, (Ea - E) / k)))
            return p + nd - n - na, n, p, nd, na

        lo, hi = -1.5, Eg + 1.5
        for _ in range(80):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if net(mid)[0] > 0 else (lo, mid)
        _, n, p, nd, na = net((lo + hi) / 2)
        out['Ef'].append((lo + hi) / 2)
        out['n'].append(n)
        out['p'].append(p)
        out['Nd_ion'].append(nd / Nd if Nd else None)
        out['Na_ion'].append(na / Na if Na else None)
        out['ni'].append(math.sqrt(Nc * Nv) * math.exp(max(-700, -Eg / 2 / k)))

    def aB(m):
        return 0.529177 * eps / m

    out.update(
        Ed=Ed,
        Ea=Ea,
        bohr_n=aB(me),
        bohr_p=aB(mh),
        mott_n=(0.26 / (aB(me) * 1e-8)) ** 3,
        mott_p=(0.26 / (aB(mh) * 1e-8)) ** 3,
        gap=gap,
    )
    return out


def junction(A, B, T=300.0, width=None, n=1200):
    """Band diagram of a junction A|B in equilibrium: one-dimensional Poisson equation with Fermi-Dirac carriers and fully ionised dopants.

    A, B: {gap, chi (electron affinity, eV) , me, mh, eps, doping (cm^-3, positive donors, negative acceptors)}. Offsets follow the electron
    affinities given (use a computed interface offset to set them). No interface charge. Returns z in nm, energies in eV from the Fermi level."""
    k = KB * T

    def side(m):
        Nc, Nv = 4.82938e15 * (m['me'] * T) ** 1.5, 4.82938e15 * (m['mh'] * T) ** 1.5
        D = m['doping']
        lo, hi = -m['gap'] - 1.0, 1.0  # Fermi level from the conduction edge

        def rho(f):
            return Nv * _fermi_half((-m['gap'] - f) / k)[0] - Nc * _fermi_half(f / k)[0] + D

        for _ in range(70):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if rho(mid) > 0 else (lo, mid)
        f = (lo + hi) / 2
        n0 = max(abs(D), Nc * _fermi_half(f / k)[0], Nv * _fermi_half((-m['gap'] - f) / k)[0])
        return dict(m, Nc=Nc, Nv=Nv, f=f, LD=math.sqrt(m['eps'] * EPS0 * k / (n0 * 1e-24)))

    A, B = side(A), side(B)
    Ea, Eb = -A['f'], -B['f']
    pa, pb = Ea + A['chi'], Eb + B['chi']
    V = pb - pa  # bulk Ec from E_F; vacuum-like level phi = Ec + chi; total bending

    def dep(m):
        return math.sqrt(2 * m['eps'] * EPS0 * max(abs(V), 4 * k) / (max(abs(m['doping']), 1e12) * 1e-24))

    wa, wb = (
        (width, width) if width else (min(3 * dep(A) + 8 * A['LD'], 3e5), min(3 * dep(B) + 8 * B['LD'], 3e5))
    )
    u = np.linspace(0, 1, n // 2)
    g = (np.expm1(5 * u)) / np.expm1(5.0)
    z = np.concatenate([-wa * g[::-1], wb * g[1:]])
    ia = z < 0
    h = np.diff(z)
    chi, Eg, Nc, Nv, D, eps = [np.where(ia, A[q], B[q]) for q in ('chi', 'gap', 'Nc', 'Nv', 'doping', 'eps')]
    e2 = np.where((z[1:] + z[:-1]) / 2 < 0, A['eps'], B['eps']) * EPS0
    phi = np.where(z < 0, pa, pb).astype(float)
    vol = np.zeros(len(z))
    vol[1:-1] = (h[1:] + h[:-1]) / 2
    j0 = int(np.argmin(np.abs(z)))
    wA = np.where(ia, 1.0, 0.0)
    wA[j0] = 0.5 * h[j0 - 1] / vol[j0]  # the node at the junction belongs half to each side

    def charge(p):
        c = np.zeros(len(z))
        d = np.zeros(len(z))
        for m, w in ((A, wA), (B, 1 - wA)):
            f = -(p - m['chi']) / k
            n_, p_ = m['Nc'] * _fermi_half(f), m['Nv'] * _fermi_half(-f - m['gap'] / k)
            c += w * (p_ - n_ + m['doping']) * 1e-24
            n2, p2 = m['Nc'] * _fermi_half(f - 1e-3), m['Nv'] * _fermi_half(-f - m['gap'] / k + 1e-3)
            d += w * ((p2 - n2) - (p_ - n_)) * 1e-24 / (1e-3 * k)
        return c, d  # charge density (e/A^3) and its derivative with respect to phi

    from scipy.linalg import solve_banded

    steps = 0
    mx = math.inf
    while mx >= 1e-7 and steps < 400:
        steps += 1
        c, d = charge(phi)
        r = np.zeros(len(z))
        fl = e2 * np.diff(phi) / h
        r[1:-1] = fl[1:] - fl[:-1] - c[1:-1] * vol[1:-1]  # phi is an electron energy: eps phi'' = + rho
        ab = np.zeros((3, len(z)))
        ab[1, 1:-1] = -(e2[1:] / h[1:] + e2[:-1] / h[:-1]) - d[1:-1] * vol[1:-1]
        ab[0, 2:] = e2[1:] / h[1:]
        ab[2, :-2] = e2[:-1] / h[:-1]
        ab[1, 0] = ab[1, -1] = 1
        dx = solve_banded((1, 1), ab, -r)
        mx = np.abs(dx).max()
        phi += dx * min(1.0, 0.1 / max(mx, 1e-12) if mx > 0.1 else 1.0)
    L = np.flatnonzero(z <= 0)
    R = np.flatnonzero(z >= 0)

    def band(ix, m):
        return {
            'z': (z[ix] / 10).tolist(),
            'Ec': (phi[ix] - m['chi']).tolist(),
            'Ev': (phi[ix] - m['chi'] - m['gap']).tolist(),
            'n': (m['Nc'] * _fermi_half(-(phi[ix] - m['chi']) / k)).tolist(),
            'p': (m['Nv'] * _fermi_half((phi[ix] - m['chi'] - m['gap']) / k)).tolist(),
        }

    def ext(ix, end):
        return float(
            abs(
                z[ix][
                    np.argmax(np.abs(phi[ix] - end) > 0.05 * max(abs(V), 1e-9))
                    if ix[0] == 0
                    else len(ix) - 1 - np.argmax(np.abs(phi[ix] - end)[::-1] > 0.05 * max(abs(V), 1e-9))
                ]
            )
            / 10
        )

    return {
        'A': band(L, A),
        'B': band(R, B),
        'bending_eV': V,
        'dEc': A['chi'] - B['chi'],
        'dEv': (A['chi'] + A['gap']) - (B['chi'] + B['gap']),
        'width_A_nm': ext(L, pa),
        'width_B_nm': ext(R, pb),
        'converged': bool(mx < 1e-6),
        'iterations': steps,
        'T': T,
    }


def shockley_queisser(gap, Ts=5778.0, Tc=298.15):
    """Detailed-balance efficiency limit of a single-junction solar cell under a black-body sun (Shockley and Queisser 1961), one sun."""
    k = KB * Tc
    c = 2 * math.pi / (4.135667696e-15**3 * 2.99792458e10**2)
    f = 2.1646e-5
    e = np.linspace(gap, gap + 40 * KB * Ts, 6000)
    Fs = f * c * np.trapezoid(e**2 / np.expm1(e / (KB * Ts)), e)
    u = np.linspace(gap, gap + 40 * k, 3000)
    F0 = c * np.trapezoid(u**2 / np.expm1(u / k), u)
    E = np.linspace(1e-4, 40 * KB * Ts, 20000)
    P = f * c * np.trapezoid(E**3 / np.expm1(E / (KB * Ts)), E)
    V = np.linspace(0, gap, 4000)
    J = Fs + F0 * (1 - np.exp(np.minimum(V / k, 700)))
    return {
        'efficiency': float(max((J * V).max() / P, 0)),
        'Voc': float(k * math.log(Fs / F0 + 1)),
        'Jsc_mA_cm2': float(Fs * 1.602176634e-19 * 1e3),
    }


# ---------------------------------------------------------------- how long and how much memory
def ibz(at, k, spin=False):
    """Number of symmetry-distinct k-points."""
    k = [int(x) for x in k]
    if S.spglib is None:
        return max(1, int(np.prod(k)) // 2)
    m, _ = S.spglib.get_ir_reciprocal_mesh(
        k, (at.cell[:], at.get_scaled_positions(), at.numbers), is_shift=[0, 0, 0], symprec=1e-3
    )
    return len(np.unique(m))


def ibz_pairs(at, k):
    """Number of symmetry-distinct pairs of k-points, whose order does not matter: the average number of pairs that a symmetry maps onto themselves
    (lemma of Burnside)."""
    size = np.array([int(x) for x in k])
    count = int(np.prod(size))
    if S.spglib is None:
        return max(1, count**2 // 4)
    found = S.spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)
    turns = {tuple((s * R).ravel()) for R in found['rotations'] for s in (1, -1)}
    q = np.stack(np.meshgrid(*[np.arange(n) / n for n in size], indexing='ij'), -1).reshape(-1, 3)

    def still(R):
        move = q @ R - q
        return int((np.abs(move - np.rint(move)) < 1e-6).all(axis=1).sum())

    turns = [np.reshape(x, (3, 3)) for x in turns]
    return round(sum(still(R) ** 2 + still(R @ R) for R in turns) / (2 * len(turns)))
