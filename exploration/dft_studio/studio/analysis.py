"""Turns the raw numbers of a run into the quantities people ask for.

Every function takes plain lists/dicts (results.json) and returns plain lists/dicts. Units: eV, Angstrom, GPa, K unless the key says otherwise.
Formulas are written out next to the code; tests/test_analysis.py checks them against closed-form cases and textbook values."""

import contextlib
import math
import os
import threading

import numpy as np
from ase import Atoms

from . import structures as S
from .files import fingerprint, stored
from .grids import reciprocal_lengths

H2M = 3.80998212  # hbar^2 / 2 m_e, eV A^2
HC = 1.973269804e-5  # hbar c, eV cm
COULOMB = 14.3996448  # e^2 / (4 pi eps0), eV A
KB, AMU, HBAR, NA = 8.617333262e-5, 1.66053906660e-27, 1.054571817e-34, 6.02214076e23


# ---------------------------------------------------------------- effective masses
def masses(st):
    """Effective masses from the finite-difference stencil written by the GPAW script. Units of the electron mass; hole masses positive.

    m = 2 (hbar^2/2m_e) / |E''|. For a non-degenerate edge the full 3x3 curvature tensor gives principal masses. At a degenerate edge (heavy and
    light holes) a tensor does not exist; the curvature along x, y, z and the diagonals is listed per band instead."""
    h = st['h']
    out = {}
    for edge, sg in (('vbm', -1), ('cbm', 1)):
        E = np.array(st.get(edge) or [])
        if E.size == 0:
            continue
        if edge == 'vbm':
            E = E[:, ::-1]  # band 0 is the edge itself
        E0 = E[0]
        deg = int((np.abs(E0 - E0[0]) < 2e-3).sum())
        c = [
            (E[1 + 2 * i] + E[2 + 2 * i] - 2 * E0) / h**2 for i in range(6)
        ]  # second derivative along each (unnormalised) direction
        rows = []
        for b in range(deg):
            r = {'band': b + 1}
            for i, n in enumerate(('x', 'y', 'z', 'xy', 'xz', 'yz')):
                q = c[i][b] / (1 if i < 3 else 2)
                r[n] = float(sg * 2 * H2M / q) if abs(q) > 1e-6 else None
            rows.append(r)
        res = {
            'degeneracy': deg,
            'bands': rows,
            'slope_warning': bool(
                np.abs(E[1::2, 0] - E[2::2, 0]).max() > 0.6 * np.abs(E[1:, 0] - E0[0]).max()
                and np.abs(E[1:, 0] - E0[0]).max() > 2e-4
            ),
        }
        T = np.diag([c[0][0], c[1][0], c[2][0]]).astype(float)
        for (i, j), k in (((0, 1), 3), ((0, 2), 4), ((1, 2), 5)):
            T[i, j] = T[j, i] = (c[k][0] - c[i][0] - c[j][0]) / 2
        if deg == 1 or (deg == 2 and np.abs(E[:, 0] - E[:, 1]).max() < 2e-3):
            w, v = np.linalg.eigh(T)
            ok = np.all(w * sg > 0)
            m = 2 * H2M / np.abs(w)
            res.update(
                principal=sorted(float(x) for x in m) if ok else None,
                axes=v.T.tolist(),
                m_dos=float(np.prod(m) ** (1 / 3)) if ok else None,
                m_cond=float(3 / np.sum(1 / m)) if ok else None,
            )
        out[edge] = res
    return out


def path_masses(b, gap):
    """Rough masses along the band path, from a parabola through the points next to each edge."""
    e = np.array(b['e'])
    x = np.array(b['x'])
    K = np.array(b['kpts'])
    out = {}
    if gap.get('metal') or gap.get('vbm') is None or gap.get('cbm') is None:
        return out
    for edge, sg in (('vbm', -1), ('cbm', 1)):
        s, i, n = np.unravel_index(np.argmin(np.abs(e - gap[edge])), e.shape)
        r = []
        for d, side in ((-1, 'left'), (1, 'right')):
            j = [i + d * k for k in (1, 2, 3) if 0 <= i + d * k < len(x)]
            if len(j) < 2 or any(abs(x[a] - x[a - d]) < 1e-9 for a in j):
                continue
            u = K[j[1]] - K[j[0]]
            q = np.abs(x[j] - x[i])
            y = e[s, j, n] - e[s, i, n]
            c = float((y * q**2).sum() / (q**4).sum())
            if c * sg > 1e-6:
                r.append(
                    {
                        'side': side,
                        'direction': np.round(u / max(1e-12, np.abs(u).max()), 2).tolist(),
                        'mass': float(H2M / abs(c)),
                    }
                )
        out[edge] = r
    return out


# ---------------------------------------------------------------- optics
def optics(o, volume=None, nval=None):
    """Refractive index, absorption, reflectivity, loss peak and sum rules from eps(w) per direction."""
    w = np.array(o['w'])
    out = {'w': o['w'], 'dirs': {}}
    for a, d in o['directions'].items():
        e = np.array(d['eps1']) + 1j * np.array(d['eps2'])
        r = np.sqrt(e)
        n, k = r.real, np.abs(r.imag)
        R = ((n - 1) ** 2 + k**2) / ((n + 1) ** 2 + k**2)
        al = 2 * k * w / HC
        elf = np.array(d['elf'])
        i = int(np.argmax(np.where(w > 1, elf, 0)))
        q = {
            'eps1': d['eps1'],
            'eps2': d['eps2'],
            'elf': d['elf'],
            'n': n.tolist(),
            'k': k.tolist(),
            'R': R.tolist(),
            'alpha_cm': al.tolist(),
            'eps_inf': float(e[0].real),
            'n0': float(n[0]),
            'plasmon_eV': float(w[i]),
            'plasmon_peak': float(elf[i]),
        }
        # sum rules: int dw w Im(-1/eps) = pi/2 wp^2;  int dw Im(-1/eps)/w = pi/2 (1 - 1/eps(0))
        wp2 = 2 / math.pi * np.trapezoid(w * elf, w)
        kk = 2 / math.pi * np.trapezoid(np.where(w > 0, elf / np.maximum(w, 1e-6), 0), w)
        q['kk'] = float(kk)
        q['kk_expected'] = float(1 - (1 / e[0]).real)
        if volume and nval:
            wpf = (
                4 * math.pi * COULOMB * 7.61996424 * nval / volume
            )  # (hbar wp)^2 = 4 pi e^2 hbar^2 n / m, eV^2
            q['wp_free_eV'] = math.sqrt(wpf)
            q['f_sum_fraction'] = float(wp2 / wpf)
            q['f_sum_curve'] = (
                2
                / math.pi
                * np.concatenate([[0], np.cumsum((w[1:] * elf[1:] + w[:-1] * elf[:-1]) / 2 * np.diff(w))])
                / wpf
                * nval
            ).tolist()
        out['dirs'][a] = q
    return out


# ---------------------------------------------------------------- elastic constants
def layer_elastic(C, at, height, pressure):
    """The same for a single layer, for each length of its edge instead of each area (N/m), so that the empty space in the cell drops out:
    C for the strains xx, yy, xy. C: the 6 x 6 matrix of the cell, GPa; height: of the cell, A."""
    plane = np.ix_([0, 1, 5], [0, 1, 5])
    c = C[plane] * height / 10  # 1 GPa A = 0.1 N/m
    out = {
        'layer': True,
        'C': np.round((c + c.T) / 2, 3).tolist(),
        'asymmetry': float(np.abs(c - c.T).max()),
        'stable': bool(np.linalg.eigvalsh(c + c.T).min() > 0),
        'pressure_GPa': pressure,
    }
    if not out['stable']:
        return out
    q = np.linalg.inv((c + c.T) / 2)
    rho = at.get_masses().sum() * 1660.53906660 / at.get_volume()
    inside = np.zeros((6, 6))
    inside[plane] = (C[plane] + C[plane].T) / 2
    speeds = {'x': [1, 0, 0], 'y': [0, 1, 0], 'x+y': [1, 1, 0]}
    return {
        **out,
        'area': float(1 / (q[0, 0] + q[1, 1] + 2 * q[0, 1])),
        'young': [float(1 / q[0, 0]), float(1 / q[1, 1])],
        'nu': [float(-q[0, 1] / q[0, 0]), float(-q[0, 1] / q[1, 1])],
        'shear': float(1 / q[2, 2]),
        # the empty space thins out the mass and the stiffness alike. The third speed is zero: nothing here resists bending
        'directions': {k: _christoffel(inside, np.array(v, float), rho)[1:] for k, v in speeds.items()},
        'longitudinal_GPa': float(
            (C[0, 0] + C[1, 1]) / 2
        ),  # of the cell with its empty space, as the density of states counts
    }


def elastic(raw, at):
    """Stiffness tensor C (GPa, Voigt order xx yy zz yz xz xy) and what follows from it."""
    st, d = raw['stress'], raw['delta']
    P = raw['patterns']
    if any(f'{j}{s}' not in st for j in P for s in '+-'):
        return None
    C = np.zeros((6, 6))
    for j in P:
        C[:, j] = (np.array(st[f'{j}+']) - np.array(st[f'{j}-'])) / (2 * d)
    if raw.get('cubic'):
        a, b, c = C[0, 0], (C[1, 0] + C[2, 0]) / 2, C[3, 3]
        C = np.zeros((6, 6))
        C[:3, :3] = b
        C[[0, 1, 2], [0, 1, 2]] = a
        C[[3, 4, 5], [3, 4, 5]] = c
    s0 = [np.mean([st[f'{j}+'][i] + st[f'{j}-'][i] for j in P]) / 2 for i in range(3)]
    if height := S.layer_height(at):
        return layer_elastic(C, at, height, float(-np.mean(s0[:2])))
    asym = float(np.abs(C - C.T).max())
    C = (C + C.T) / 2
    ev = np.linalg.eigvalsh(C)
    out = {
        'C': np.round(C, 3).tolist(),
        'asymmetry': asym,
        'stable': bool(ev.min() > 0),
        'pressure_GPa': float(-np.mean(s0)),
    }
    if ev.min() <= 0:
        return out
    Q = np.linalg.inv(C)
    A = (C[0, 0] + C[1, 1] + C[2, 2]) / 3
    B = (C[0, 1] + C[0, 2] + C[1, 2]) / 3
    D = (C[3, 3] + C[4, 4] + C[5, 5]) / 3
    a = (Q[0, 0] + Q[1, 1] + Q[2, 2]) / 3
    b = (Q[0, 1] + Q[0, 2] + Q[1, 2]) / 3
    c = (Q[3, 3] + Q[4, 4] + Q[5, 5]) / 3
    KV, GV, KR, GR = (A + 2 * B) / 3, (A - B + 3 * D) / 5, 1 / (3 * a + 6 * b), 5 / (4 * a - 4 * b + 3 * c)
    K, G = (KV + KR) / 2, (GV + GR) / 2
    rho = at.get_masses().sum() * 1660.53906660 / at.get_volume()
    vl, vt = math.sqrt((K + 4 / 3 * G) * 1e9 / rho), math.sqrt(G * 1e9 / rho)
    vm = ((2 / vt**3 + 1 / vl**3) / 3) ** (-1 / 3)
    n = len(at) / (at.get_volume() * 1e-30)
    td = HBAR / 1.380649e-23 * vm * (6 * math.pi**2 * n) ** (1 / 3)
    out.update(
        K=K,
        KV=KV,
        KR=KR,
        G=G,
        GV=GV,
        GR=GR,
        E=9 * K * G / (3 * K + G),
        nu=(3 * K - 2 * G) / (2 * (3 * K + G)),
        pugh=K / G,
        AU=5 * GV / GR + KV / KR - 6,
        vl=vl,
        vt=vt,
        vm=vm,
        debye_K=td,
        density=rho,
    )
    out['directions'] = {
        k: _christoffel(C, np.array(v, float), rho)
        for k, v in {'x': [1, 0, 0], 'z': [0, 0, 1], 'x+y': [1, 1, 0], 'x+y+z': [1, 1, 1]}.items()
    }
    return out


def _christoffel(C, n, rho):
    """Sound speeds (m/s) along n: eigenvalues of C_ijkl n_j n_l / rho."""
    n = n / np.linalg.norm(n)
    V = {**{p: i for i, p in enumerate(S.VOIGT)}, **{(b, a): i for i, (a, b) in enumerate(S.VOIGT)}}
    G = np.array(
        [
            [sum(C[V[i, j], V[k, l]] * n[j] * n[l] for j in range(3) for l in range(3)) for k in range(3)]
            for i in range(3)
        ]
    )
    return np.sqrt(np.maximum(np.linalg.eigvalsh(G), 0) * 1e9 / rho).tolist()


# ---------------------------------------------------------------- phonons (phonopy)
_PH, _PH_LOCK = {}, threading.RLock()
PHONONS = 3  # to be raised when phonons() computes something new, so that no older answer is shown


@contextlib.contextmanager
def vibrations(folder):
    """The phonopy object of a run, for one request at a time: it keeps its settings and its last answer inside, and two requests at the same
    moment would read the answers of each other."""
    import phonopy

    p = os.path.join(folder, 'phonopy.yaml')
    k = (p, os.path.getmtime(p))
    with _PH_LOCK:
        if k not in _PH:
            _PH.clear()
            _PH[k] = phonopy.load(p, log_level=0, primitive_matrix='P', symmetrize_fc=False)
        yield _PH[k]


def phonons(folder, npoints=140):
    """Dispersion, density of states and thermal functions; kept in phonons.json."""
    version = [PHONONS, fingerprint(os.path.join(folder, 'phonopy.yaml'))]

    def make():
        with vibrations(folder) as ph:
            return _phonons(ph, npoints)

    return stored(folder, 'phonons.json', version, make)


def frequencies(ph, q, **k):
    """All frequencies at one momentum (fractions), THz."""
    ph.run_qpoints([q], **k)
    return np.array(ph.qpoints.frequencies)[0]


def _phonons(ph, npoints):
    u = ph.unitcell
    T2E = 4.135667696  # THz -> meV
    at = Atoms(u.symbols, scaled_positions=u.scaled_positions, cell=u.cell, pbc=True)
    bp = at.cell.bandpath(**S.path_options(at), npoints=npoints)
    x, marks, names = bp.get_linear_kpoint_axis()
    F = []
    for i, q in enumerate(bp.kpts):
        if ph.nac_params and np.allclose(
            q, np.round(q)
        ):  # at Gamma a polar crystal depends on the direction one comes from
            d = bp.kpts[i + 1] - q if i + 1 < len(bp.kpts) else bp.kpts[i - 1] - q
            F.append((frequencies(ph, q - np.round(q), nac_q_direction=d) * T2E).tolist())
        else:
            F.append((frequencies(ph, q) * T2E).tolist())
    n = [
        max(4, int(math.ceil(2 * math.pi * np.linalg.norm(b) / 0.10)))
        for b in np.linalg.inv(np.array(u.cell)).T
    ]
    n = [min(24, m + m % 2) for m in n]
    ph.run_mesh(n, with_eigenvectors=False, is_mesh_symmetry=True, is_gamma_center=True)
    # tetrahedra join the momenta of the mesh, so that its spacing does not show up as spikes
    low, high = ph.mesh.frequencies.min(), ph.mesh.frequencies.max()
    ph.run_total_dos(
        use_tetrahedron_method=True,
        freq_min=0 if low > -0.01 else 1.02 * low,
        freq_max=1.02 * high,
        freq_pitch=max(high, -low) / 400,  # high alone would be negative where every mode is unstable
    )
    # modes below 0.01 THz are the three rigid shifts at Gamma: no thermal weight
    ph.run_thermal_properties(t_min=0, t_max=1000, t_step=10, cutoff_frequency=0.01)
    dos, warmth = ph.total_dos, ph.thermal_properties
    g = frequencies(ph, [0, 0, 0]) * T2E
    na = len(u.symbols)
    fr = np.array(F)
    K = np.array(bp.kpts)
    rec = 2 * math.pi * np.linalg.inv(np.array(u.cell)).T
    v = []
    for d in ([1, 0, 0], [0, 1, 0], [0, 0, 1]):  # sound speeds from the slope near Gamma, along x, y, z
        q = 0.02 * np.array(d, float)
        f = np.sort(frequencies(ph, q @ np.linalg.inv(rec)))[:3]
        v.append((2 * math.pi * f * 1e12 / (0.02 * 1e10)).tolist())
    mn = float(fr.min())
    near = np.array([np.linalg.norm((k - np.round(k)) @ rec) < 0.15 for k in K])
    hard = float(fr[~near].min()) if (~near).any() else 0.0
    return {
        'x': x.tolist(),
        'ticks': [[float(a), str(b)] for a, b in zip(marks, names)],
        'kpts': K.tolist(),
        'freq_meV': F,
        'mesh': n,
        'dos': {
            'e_meV': (np.array(dos.frequency_points) * T2E).tolist(),
            'dos': (np.array(dos.dos) / T2E).tolist(),
        },
        'thermal': {
            'T': np.array(warmth.temperatures).tolist(),
            'Cv': np.array(warmth.heat_capacity).tolist(),
            'S': np.array(warmth.entropy).tolist(),
            'F': np.array(warmth.free_energy).tolist(),
        },
        'gamma_meV': g.tolist(),
        'natoms': na,
        'min_meV': mn,
        'min_away_meV': hard,
        'stable': bool(hard > -0.3 and mn > -0.6),
        'max_meV': float(fr.max()),
        'sound_m_s': v,
        'symbols': list(u.symbols),
        'swing': swing(ph, warmth.temperatures),
    }


def swing(ph, T):
    """Mean square displacement of the atoms along one direction (A^2) at the temperatures T: {element: [...]}, with zero-point motion.

    8 pi^2 times it is the B factor that diffraction measures. None where it has no value: with unstable modes, and in a single layer, whose slow
    waves out of the plane swing farther the larger the layer is."""
    at = Atoms(
        ph.unitcell.symbols, scaled_positions=ph.unitcell.scaled_positions, cell=ph.unitcell.cell, pbc=True
    )
    if S.empty_axes(at):
        return None
    b, step = reciprocal_lengths(at.cell[:]), 0.08
    while True:
        n = [max(2, math.ceil(x / step)) for x in b]
        if math.prod(n) * (3 * len(at)) ** 3 < 1e9:
            break
        step *= 1.1
    # half a step away from zero momentum, where the energies vanish
    q = np.stack(np.meshgrid(*[(np.arange(k) + 0.5) / k for k in n], indexing='ij'), -1).reshape(-1, 3)
    ph.run_qpoints(q, with_eigenvectors=True)
    w = np.array(ph.qpoints.frequencies) * 4.135667696e-3  # eV [momentum, band]
    if w.min() <= 0:
        return None
    part = (np.abs(np.array(ph.qpoints.eigenvectors)) ** 2).reshape(len(w), len(at), 3, -1).mean(axis=2)
    kT = np.maximum(np.asarray(T, float), 1e-3)[:, None, None] * 8.617333262e-5
    height = 0.5 / np.tanh(w / (2 * kT)) / w  # (n + 1/2) / energy
    u2 = (
        np.einsum('tqb,qab->ta', height, part) / len(w) * 0.0041801592 / at.get_masses()
    )  # hbar^2 / u in eV A^2
    names = np.array(at.get_chemical_symbols())
    return {e: u2[:, names == e].mean(axis=1).tolist() for e in dict.fromkeys(names.tolist())}


def mode(folder, q, band):
    """One vibration for the 3D viewer: complex displacement of each atom (largest = 1), frequency in meV."""
    with vibrations(folder) as ph:
        ph.run_qpoints([np.array(q, float)], with_eigenvectors=True)
        f, e = np.array(ph.qpoints.frequencies)[0], np.array(ph.qpoints.eigenvectors)[0]
    u = e[:, int(band)].reshape(-1, 3) / np.sqrt(np.array(ph.unitcell.masses))[:, None]
    u /= np.abs(u).max()
    return {
        'freq_meV': float(f[int(band)] * 4.135667696),
        're': u.real.tolist(),
        'im': u.imag.tolist(),
        'q': list(map(float, q)),
        'structure': {
            'cell': np.array(ph.unitcell.cell).tolist(),
            'atoms': [[s, *p] for s, p in zip(ph.unitcell.symbols, ph.unitcell.scaled_positions.tolist())],
        },
    }


# ---------------------------------------------------------------- slabs and interfaces
def macro(z, v, *L):
    """Macroscopic average of a periodic profile: convolution with a box of each length in L (exact in Fourier space)."""
    z, v = np.asarray(z), np.asarray(v)
    H = z[1] * len(z)
    g = np.fft.rfftfreq(len(z), d=z[1])
    f = np.fft.rfft(v)
    for a in L:
        f = f * np.sinc(g * a)
    assert H > 0
    return np.fft.irfft(f, len(v))


def _at(z, v, z0, half):
    """Mean and spread of v within +/- half of z0 (periodic)."""
    H = z[1] * len(z)
    d = (z - z0 + H / 2) % H - H / 2
    m = np.abs(d) <= max(half, z[1])
    return float(v[m].mean()), float(np.ptp(v[m]))


def interface(r, info, bulk=(None, None)):
    """Band offsets by the method of Van de Walle and Martin, Phys. Rev. B 35, 8154 (1987). bulk: as in slab(), for both sides."""
    p = r['profile']
    z, v = np.array(p['z']), np.array(p['v'])
    periods = [S.plane_repeat(S.from_dict(b)) if b else q for b, q in zip(bulk, (p['periodA'], p['periodB']))]
    mv = macro(z, v, *periods)
    a, sa = _at(z, mv, p['zA'], max(0.5, info['tA'] / 8))
    b, sb = _at(z, mv, p['zB'], max(0.5, info['tB'] / 8))
    A, B = r['bulk_a'], r['bulk_b']
    eva, evb = a + A['vbm_rel'], b + B['vbm_rel']
    ga, gb = A.get('gap') or 0.0, B.get('gap') or 0.0
    out = {
        'dV': b - a,
        'dEv': evb - eva,
        'flatA': sa,
        'flatB': sb,
        'macro': mv.tolist(),
        'Ev': [eva, evb],
        'gap': [ga, gb],
        'metal': [bool(A.get('metal')), bool(B.get('metal'))],
    }
    if not (A.get('metal') or B.get('metal')):
        out['Ec'] = [eva + ga, evb + gb]
        out['dEc'] = evb + gb - eva - ga
        out['type'] = kind(eva, eva + ga, evb, evb + gb)
    return out


def kind(va, ca, vb, cb):
    if va > cb or vb > ca:
        return 'III (broken gap)'
    return 'I (straddling)' if (va >= vb and ca <= cb) or (vb >= va and cb <= ca) else 'II (staggered)'


def slab(r, bulk=None):
    """Ionisation potential, electron affinity and work function of a slab with vacuum, with the bulk edges placed through the interior potential.
    A slab with two different sides has two vacuum levels, kept apart by a dipole layer at the border of the cell; the upper side counts.
    bulk: the cell of the crystal (a dictionary), whose planes tell over which length to average."""
    p = r['profile']
    period = S.plane_repeat(S.from_dict(bulk)) if bulk else p['period']
    z, v = np.array(p['z']), np.array(p['v'])
    mv = macro(z, v, period)
    H = z[1] * len(z)
    az = np.array(p['atoms_z'])
    mid = (az.min() + az.max()) / 2
    inn, fl = _at(z, mv, mid, period / 2)
    even = p.get('even', True)
    if even:
        places = [(az.max() + (H - az.max() + az.min()) * f) % H for f in (0.45, 0.55)]
    else:  # above and below the slab, clear of the dipole layer
        places = [az.max() + 0.8 * (H - az.max()), 0.2 * az.min()]
    vac = [float(v[np.argmin(np.abs(z - x))]) for x in places]
    V = float(np.mean(vac)) if even else vac[0]
    b = r['bulk']
    ev = inn + b['vbm_rel']
    out = {
        'vacuum': V,
        'even': even,
        'vacuum_flat': abs(vac[0] - vac[1]),
        'interior': inn,
        'interior_flat': fl,
        'macro': mv.tolist(),
        'work_function': V - r['gap']['fermi'],
        'below': None if even else vac[1] - r['gap']['fermi'],
    }
    if not b.get('metal'):
        out.update(
            IP=V - ev,
            EA=V - ev - (b.get('gap') or 0),
            Ev=ev - V,
            Ec=ev - V + (b.get('gap') or 0),
            gap_slab=None if r['gap'].get('metal') else r['gap'].get('gap'),
            gap_bulk=b.get('gap'),
        )
    return out


# ---------------------------------------------------------------- charged defects
SHALLOW = 0.15  # eV: a transition this close to a band edge exchanges a carrier with the band itself


def defect(r, eps=None, L=None, refs=None):
    """Transition levels e(q/q') above the valence band maximum from total energies of charged supercells.

    E_f(q) = E_def(q) + E_corr - E_host + sum(mu) + q (E_VBM + E_F + dV). Between two charge states the chemical
    potentials cancel: e(q/q') = [E(q) - E(q')] / (q' - q) - E_VBM. E_corr is the Lany-Zunger form of the
    Makov-Payne term, 2/3 of the point-charge energy Z^2 alpha / (2 eps L) (Phys. Rev. B 78, 235104 (2008)).

    Z is the charge that stays at the defect. It equals q for a deep level. At a level close to a band edge the
    carrier sits in a band-like state that fills the cell like the compensating background, so Z does not change
    in the transition and the two corrections cancel. Applying the correction to the charged state only would
    push a shallow donor or acceptor into the gap by E_corr: for P and B in a 64-atom Si cell, 0.17 and 0.15 eV
    instead of 0.07 and 0.04 eV (measured: 0.045 eV both)."""
    vbm, gap = r['host']['vbm'], r['host'].get('gap')
    charges = {int(q): v for q, v in r['charges'].items()}
    order = sorted(charges, reverse=True)
    raw = {q: v['energy'] + q * (v.get('dV') or 0.0) for q, v in charges.items()}

    def level(energy, a, b):
        return float((energy[a] - energy[b]) / (b - a) - vbm)

    def correction(z):
        return 2 / 3 * z * z * 2.837297 * COULOMB / (2 * eps * L) if eps and L else 0.0

    pairs = list(zip(order, order[1:]))
    core = {q: q for q in order}
    carrier = {}
    for a, b in pairs:  # an extra electron in the conduction band
        if gap is not None and level(raw, a, b) > gap - SHALLOW:
            core[b] = core[a]
            carrier[a, b] = 'electron'
    for a, b in reversed(pairs):  # an extra hole in the valence band
        if (a, b) not in carrier and level(raw, a, b) < SHALLOW:
            core[a] = core[b]
            carrier[a, b] = 'hole'
    energy = {q: raw[q] + correction(core[q]) for q in order}
    known = bool(refs) and all(e in (r.get('mu') or {}) for e in refs)
    shift = sum(v['change'] * r['mu'][e] for e, v in refs.items()) if known else 0.0
    return {
        'levels': [
            {
                'from': a,
                'to': b,
                'above_vbm': level(energy, a, b),
                'below_cbm': None if gap is None else gap - level(energy, a, b),
                'shallow': carrier.get((a, b)),
            }
            for a, b in pairs
        ],
        'corr': {str(q): correction(core[q]) for q in order},
        'lines': {str(q): float(energy[q] - r['host']['energy'] + q * vbm + shift) for q in order},
        'formation': known,
        'gap': gap,
    }


# ---------------------------------------------------------------- what a run gives, in sections
def best_gap(r):
    """The gap to quote: along the band path, unless the grid holds band edges that the path misses. A gap can only shrink with more k-points."""
    path, grid = r.get('gap_path'), r.get('gap')
    if not path or path.get('gap') is None:
        return path or grid
    return grid if (grid or {}).get('gap') is not None and grid['gap'] < path['gap'] - 0.002 else path


def usual_constants(at):
    """Lattice constants of the usual cell of a crystal, [(name, Angstrom)], each different length once and none across empty space."""
    out, usual = [], S.conventional(at)
    empty = S.empty_axes(usual)
    for i, (n, x) in enumerate(zip('abc', usual.cell.lengths(), strict=False)):
        if i not in empty and not any(abs(x - y) < 2e-3 for _, y in out):
            out.append((n, float(x)))
    return out


def equation_of_state(e, at):
    """What the energies at several volumes say: the fitted curve (third-order Birch-Murnaghan), the pressure derivative of the bulk modulus,
    how far the points lie from the curve (meV per atom), and the lattice constants at the minimum."""
    from ase.eos import EquationOfState, birchmurnaghan

    fit = EquationOfState(e['V'], e['E'], eos='birchmurnaghan')
    fit.fit()
    E0, B, B1, V0 = fit.eos_parameters
    V = np.linspace(min(e['V']), max(e['V']), 121)
    miss = np.array(e['E']) - birchmurnaghan(np.array(e['V']), E0, B, B1, V0)
    best = at.copy()
    best.set_cell(at.cell * e['scale'], scale_atoms=True)
    return {
        'V': V.tolist(),
        'E': birchmurnaghan(V, E0, B, B1, V0).tolist(),
        'B1': float(B1),
        'miss': float(1000 * np.sqrt(np.mean(miss**2)) / e['natoms']),
        'usual': usual_constants(best),
    }


def relaxation(relax):
    """What a relaxation changed: lengths of the lattice vectors before and after (Angstrom), the lattice constants of the usual cell,
    the volume (per cent) and the largest movement of an atom (Angstrom)."""
    a, b = relax['frames'][0], relax['frames'][-1]
    p, q = np.array(a['cell']), np.array(b['cell'])
    moved = None
    if a.get('pos') and b.get('pos'):
        d = np.array(b['pos']) - np.array(a['pos'])
        moved = float(np.linalg.norm((d - np.round(d)) @ q, axis=1).max())
    usual, size = [], 'volume'
    if relax.get('cell') and b.get('pos'):
        end = Atoms(relax['symbols'], cell=q, scaled_positions=b['pos'], pbc=True)
        usual = usual_constants(end)
        size = {0: 'volume', 1: 'area'}.get(len(S.empty_axes(end)), 'length')
    return {
        'before': np.linalg.norm(p, axis=1).tolist(),
        'after': np.linalg.norm(q, axis=1).tolist(),
        'usual': usual,
        'volume': float(100 * (abs(np.linalg.det(q)) / abs(np.linalg.det(p)) - 1)),
        'moved': moved,
        'size': size,  # what 'volume' measures: the height of empty space does not change
    }


def recommend(c, de=1e-3, dg=0.01):
    """Cheapest settings whose energy per atom and gap agree with the best point of each series to de (eV/atom) and dg (eV)."""
    out = {}
    for k in ('ecut', 'kpts'):
        P = c.get(k) or []
        if len(P) < 2:
            continue
        ref = P[-1]
        ok = None
        for i in range(len(P)):
            if all(abs(q[1] - ref[1]) < de and abs((q[2] or 0) - (ref[2] or 0)) < dg for q in P[i:]):
                ok = i
                break
        out[k] = {'value': P[ok][0], 'converged': ok < len(P) - 1, 'reference': ref[0]}
    return out
