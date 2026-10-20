"""Shared helpers for the Technical Report T3 figures (SrSn2As2 electronic structure).

Only parses stored outputs in dft/SrSn2As2/runs (no DFT is run). Units: eV, Angstrom, 1/Angstrom.
Crystal k-coordinates refer to the primitive rhombohedral reciprocal basis b_i of the R-3m cell written by
dft/SrSn2As2/qeio.py (a = 4.204, c = 26.728 Angstrom; Cartesian z along the hexagonal c axis).
"""
import os, sys, json, gzip
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src'))
sys.path.insert(0, os.path.join(ROOT, 'src', 'analysis'))
sys.path.insert(0, os.path.join(ROOT, 'dft', 'SrSn2As2'))
RUNS = os.path.join(ROOT, 'dft', 'SrSn2As2', 'runs')
DFTDIR = os.path.join(ROOT, 'dft', 'SrSn2As2')
RESULTS = os.path.join(ROOT, 'latex', 'figures', 'T3_results.json')
DIGI = os.path.join(ROOT, 'data', 'calculations', 'T3_digitized_reference_bands.json')
NOCC_QE = 68            # QE PBE+SOC: 68 valence electrons -> 68 occupied spinor bands (band index 67 = VB, 68 = CB)
NOCC_W = 26             # Wannier model: 42 semicore spinor bands excluded -> 26 occupied of 32
EF_QE_SOC = 10.3225     # scf_soc.out Fermi level (PBE+SOC, relaxed z, 8^3, MV smearing 0.002 Ry)
HBARC = 1973.269804     # eV Angstrom
A_HEX, C_HEX = 4.204, 26.728

from dmtargets import qe_tools as Q          # noqa: E402


def cell(zSn=0.2086143654, zAs=0.4065057105, scale=1.0):
    import qeio
    return qeio.structure(zSn, zAs, a=A_HEX * scale, c=C_HEX * scale)


def recip(at=None):
    at = cell() if at is None else at
    return 2 * np.pi * np.linalg.inv(at.get_cell()[:]).T        # rows b_i (1/Angstrom)


def cart_to_crys(kc, at=None):
    return np.asarray(kc) @ np.linalg.inv(recip(at))


# seekpath hR1 points (same as dft/SrSn2As2/kpaths.py; Inzani 2021 and the JHU plot use this path)
PTS = {'G': [0, 0, 0], 'T': [0.5, 0.5, 0.5], 'H2': [0.821, 0.179, 0.5], 'H0': [0.5, -0.179, 0.179],
       'L': [0.5, 0, 0], 'S0': [0.3395, -0.3395, 0.0], 'S2': [0.6605, 0, 0.3395], 'F': [0.5, 0, 0.5],
       # Gibson 2015 path (Gamma-F-L-Gamma-Z): F' = (b1+b2)/2, L' = -b3/2 (F'L' runs along k_z on the zone face), Z = T
       'Fg': [0.5, 0.5, 0.0], 'Lg': [0.0, 0.0, -0.5]}
SEEK = [('G', 'T'), ('T', 'H2'), ('H0', 'L'), ('L', 'G'), ('G', 'S0'), ('S2', 'F'), ('F', 'G')]
GIBSON = [('G', 'Fg'), ('Fg', 'Lg'), ('Lg', 'G'), ('G', 'T')]
LABEL = {'G': r'$\Gamma$', 'T': 'T', 'H2': r'H$_2$', 'H0': r'H$_0$', 'L': 'L', 'S0': r'S$_0$', 'S2': r'S$_2$', 'F': 'F',
         'Fg': 'F', 'Lg': 'L'}


def kpath(segments, n_per_invA=150, at=None):
    """Straight segments in crystal coords; returns k (crystal), x (1/A, cumulative), list of (x_label, label)."""
    B = recip(at); ks, xs, ticks, x0 = [], [], [], 0.0
    for a, b in segments:
        ka, kb = np.array(PTS[a], float), np.array(PTS[b], float)
        L = np.linalg.norm((kb - ka) @ B); n = max(int(L * n_per_invA), 10)
        for i in range(n + 1):
            ks.append(ka + (kb - ka) * i / n); xs.append(x0 + L * i / n)
        if ticks and abs(ticks[-1][0] - x0) < 1e-9 and ticks[-1][1] != a:
            ticks[-1] = (x0, ticks[-1][1] + '|' + a)
        elif not ticks or abs(ticks[-1][0] - x0) > 1e-9:
            ticks.append((x0, a))
        ticks.append((x0 + L, b)); x0 += L
    return np.array(ks), np.array(xs), ticks


def tick_labels(ticks):
    return [p for p, _ in ticks], ['|'.join(LABEL[s] for s in n.split('|')) for _, n in ticks]


class WannierTB:
    """H(k) = sum_R exp(2 pi i k.R) H(R) / N_R  (N_R = Wigner-Seitz degeneracy from the hr.dat header). numpy only."""

    def __init__(self, path=os.path.join(RUNS, 'wannier', 'srsn2as2_k6_hr.dat.gz')):
        op = gzip.open if path.endswith('.gz') else open
        with op(path, 'rt') as f:
            f.readline(); nw = int(f.readline()); nR = int(f.readline()); deg = []
            while len(deg) < nR:
                deg += [int(x) for x in f.readline().split()]
            data = np.loadtxt(f)
        self.nw, self.nR = nw, nR
        self.R = data[:, :3].astype(int).reshape(nR, nw * nw, 3)[:, 0, :].astype(float)
        m, n = data[:, 3].astype(int) - 1, data[:, 4].astype(int) - 1
        self.H = np.zeros((nR, nw, nw), complex)
        self.H[np.repeat(np.arange(nR), nw * nw), m, n] = data[:, 5] + 1j * data[:, 6]
        self.deg = np.array(deg, float)

    def eig(self, k):
        k = np.atleast_2d(k)
        out = []
        for i in range(0, len(k), 400):
            ph = np.exp(2j * np.pi * k[i:i + 400] @ self.R.T) / self.deg
            out.append(np.linalg.eigvalsh(np.einsum('kr,rmn->kmn', ph, self.H)))
        return np.vstack(out)


def fine_lines():
    """Direct QE PBE+SOC bands on Cartesian lines through Gamma (fine_soc.out): dict d -> (t [1/A], eig[n, nbnd])."""
    k, e = Q.read_pw_bands(os.path.join(RUNS, 'fine_soc.out'))
    t = np.load(os.path.join(RUNS, 'fine_soc_t.npy')); n = len(t)
    return {d: (t, e[i * n:(i + 1) * n]) for i, d in enumerate('xyz')}


def gpaw(name):
    d = json.load(open(os.path.join(RUNS, 'gpaw', name + '.json')))
    d['vb'] = np.array(d['vb']); d['cb'] = np.array(d['cb'])
    return d


def gpaw_lines(d):
    """Split a GPAW key-k json into symmetric kx and kz lines through Gamma (mirrored: bands are even in k)."""
    lab = d['labels']; vb, cb = d['vb'], d['cb']; out = {}
    ix = [i for i, l in enumerate(lab) if l.startswith('kx')]
    iz = [0] + [i for i, l in enumerate(lab) if l.startswith('kz')]
    for nm, ii in (('x', ix), ('z', iz)):
        kk = np.array([float(lab[i].split('=')[1]) for i in ii])
        K = np.concatenate([-kk[::-1][:-1], kk])
        out[nm] = (K, np.concatenate([vb[ii][::-1][:-1], vb[ii]]), np.concatenate([cb[ii][::-1][:-1], cb[ii]]))
    out['points'] = {l: (vb[i], cb[i]) for i, l in enumerate(lab) if not l.startswith('k')}
    return out


def gpaw_fermi(txt):
    import re
    m = re.findall(r'Fermi level:\s+(-?\d+\.\d+)', open(os.path.join(RUNS, 'gpaw', txt)).read())
    return float(m[-1]) if m else None


def bhz_fit(k, ev, ec, kfit=0.08):
    f = Q.fit_bhz(k, ev, ec, kfit=kfit)
    return {a: (float(b) if not isinstance(b, bool) else b) for a, b in f.items()}


def update_results(key, val):
    try:
        d = json.load(open(RESULTS))
    except Exception:
        d = {}
    d[key] = val
    json.dump(d, open(RESULTS, 'w'), indent=1, default=float)


def grid_on_path(segments, fname, at=None, tol=1e-6):
    """SOC eigenvalues (eV, relative to that run's VBM) at the SCF grid points that lie exactly on the given path segments, for
    functionals that cannot be evaluated off the SCF grid (TB09: runs/tb09/tb09_grid_bands.json, 8^3; HSE06:
    runs/hse/hse_grid_bands_k4.json, 4^3). Returns list of (x [1/A on the kpath() axis], eigenvalue window [24 spinor bands],
    nocc-lo index of the first empty band)."""
    d = json.load(open(os.path.join(RUNS, fname)))
    kg = np.array(d['k_crystal']); E = np.array(d['eig']); n_empty = d['nocc'] - d['lo']
    B = recip(at); out, x0 = [], 0.0
    for a, b in segments:
        ka, kb = np.array(PTS[a], float), np.array(PTS[b], float); L = np.linalg.norm((kb - ka) @ B)
        for t in np.linspace(0, 1, 97):                               # 1/96 steps contain every n/8 (and n/4) crossing of these segments
            p = ka + (kb - ka) * t
            dist = np.abs(((kg - p) + 0.5) % 1.0 - 0.5).max(axis=1)
            j = int(np.argmin(dist))
            if dist[j] < tol:
                out.append((x0 + L * t, E[j], n_empty))
        x0 += L
    return out


def tb09_on_path(segments, at=None, tol=1e-6):
    """TB09+SOC at the 8^3 grid points on the path (see grid_on_path)."""
    return grid_on_path(segments, os.path.join('tb09', 'tb09_grid_bands.json'), at, tol)


def hse_on_path(segments, at=None, tol=1e-6):
    """HSE06+SOC at the 4^3 grid points on the path (see grid_on_path)."""
    return grid_on_path(segments, os.path.join('hse', 'hse_grid_bands_k4.json'), at, tol)
