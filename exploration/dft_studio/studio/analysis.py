"""Turns the raw numbers of a run into the quantities people ask for, and says how far each can be trusted.

Every function takes plain lists/dicts (results.json) and returns plain lists/dicts. Units: eV, Angstrom, GPa, K unless the key says otherwise.
Formulas are written out next to the code; tests/test_analysis.py checks them against closed-form cases and textbook values."""

import contextlib
import math
import os
import threading

import numpy as np
from ase import Atoms

from . import (
    adsorption,
    advisor,
    barrier,
    berry,
    conduct,
    dot_levels,
    dynamics,
    edges,
    facets,
    fermi_surface,
    heat,
    magnetic_order,
    manybody,
    migdal,
    own_calculations,
    own_hamiltonians,
    plasmons,
    ribbons,
    squeeze,
    stability,
    stm,
    transport,
    valleys,
)
from . import methods as M
from . import response as X
from . import structures as S
from . import superconductivity as SC
from .engines import gpaw_inner
from .files import fingerprint, stored

H2M = 3.80998212  # hbar^2 / 2 m_e, eV A^2
HC = 1.973269804e-5  # hbar c, eV cm
COULOMB = 14.3996448  # e^2 / (4 pi eps0), eV A
KB, AMU, HBAR, NA = 8.617333262e-5, 1.66053906660e-27, 1.054571817e-34, 6.02214076e23


def item(label, value, unit='', note='', key='', error=None):
    """One number of the page. error: its uncertainty, in the same unit, shown behind it."""
    return {
        'label': label,
        'value': None if value is None else (value if isinstance(value, (str, bool)) else float(value)),
        'unit': unit,
        'note': note,
        'key': key,
        **({'error': float(error)} if error else {}),
    }


STRICT = False  # raise the errors of one part of the evaluation instead of reporting them (for the tests)


def part(extra, f, *a):
    """f(*a), one part of the evaluation. If it fails, the page says so and keeps everything else."""
    try:
        return f(*a)
    except Exception as e:  # noqa: BLE001  (partial results of a running job may be incomplete)
        if STRICT:
            raise
        text = f'{f.__module__.rsplit(".", 1)[-1]}: {type(e).__name__}: {e}'
        if text not in extra.setdefault('failed', []):
            extra['failed'].append(text)
        return []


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
    b, step = advisor.reciprocal_lengths(at.cell[:]), 0.08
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


def _small(x, noise=1e-6):
    """Rounding noise shown as zero."""
    return 0.0 if x is not None and abs(x) < noise else x


def _point(k):
    """A k-point as text: 0.417 0 0.417"""
    return ' '.join(f'{_small(x, 5e-4):.3g}' for x in k)


def _level_note(v):
    """One line on where a transition level lies and what that means."""
    place = 'Above the valence band'
    if v['below_cbm'] is not None:
        place += f'; {v["below_cbm"]:.3f} eV below the conduction band'
    kind = {
        'electron': '. Shallow donor: the electron is spread over the whole cell',
        'hole': '. Shallow acceptor: the hole is spread over the whole cell',
    }
    return place + kind.get(v['shallow'], '. Deep level')


def _refs(job):
    """Reference crystals of the added and removed atoms, or None when one is missing from the shelf."""
    x = job.get('extra') or {}
    R = x.get('references') or {}
    need = {e for e in (x.get('element'), x.get('removed')) if e}
    return R if need and need <= set(R) else None


# ---------------------------------------------------------------- what a run gives, in sections
def best_gap(r):
    """The gap to quote: along the band path, unless the grid holds band edges that the path misses. A gap can only shrink with more k-points."""
    path, grid = r.get('gap_path'), r.get('gap')
    if not path or path.get('gap') is None:
        return path or grid
    return grid if (grid or {}).get('gap') is not None and grid['gap'] < path['gap'] - 0.002 else path


def layer_items(E):
    """What layer_elastic() found, for the page."""
    a, b = E['young']
    alike = abs(a - b) < 0.01 * max(a, b)
    side = (('', a, E['nu'][0]),) if alike else ((' along x', a, E['nu'][0]), (' along y', b, E['nu'][1]))
    out = [item('Area modulus', E['area'], 'N/m', 'Resistance against being stretched in both directions')]
    for name, y, nu in side:
        out += [
            item(
                "Young's modulus" + name, y, 'N/m', 'Force on each length of edge, for each part of stretch'
            ),
            item("Poisson's ratio" + name, nu, '', 'How much narrower the layer gets when it is pulled'),
        ]
    out.append(item('Shear modulus', E['shear'], 'N/m'))
    for name, v in E['directions'].items():
        out.append(
            item(f'Sound speeds along {name}', ' / '.join(f'{x:.0f}' for x in v), 'm/s', 'Within the plane')
        )
    return out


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


def sections(job, r, folder):
    """[{id, title, items, ...}]: the readable output of one run. Charts are drawn by the interface from the same dictionary."""
    g = job['goal']
    if g == own_hamiltonians.GOAL:
        return own_hamiltonians.page(job, r, folder)
    at = S.from_dict(job['structure'])
    out = []
    extra = {}
    gp = best_gap(r)
    f = M.functional_of(job['params'])
    if (
        gp
        and gp.get('gap') is not None
        and g in ('scf', 'bands', 'dos', 'relax', 'optics', 'tddft', 'plasmon', *M.WANNIER, 'gw')
    ):
        I = []
        alone = advisor.character(at)[0] == 'molecule'
        if gp.get('metal'):
            I.append(
                item(
                    'Band gap',
                    'none (the highest level is partly filled)'
                    if alone
                    else 'none (metal or overlapping bands)',
                    '',
                    f'Overlap {-gp["gap"]:.3f} eV' if gp['gap'] < -1e-3 else '',
                    'gap',
                )
            )
        else:
            I += [
                item(
                    'Band gap',
                    gp['gap'],
                    'eV',
                    ('Direct' if gp.get('direct') else 'Indirect')
                    + (
                        ', along the path'
                        if gp is r.get('gap_path')
                        else ', the smallest in the whole zone'
                        if gp.get('whole_zone')
                        else ', on the k-point grid; the true band edges may lie between grid points'
                    ),
                    'gap',
                )
            ]
            if not gp.get('direct') and gp.get('direct_gap') is not None:
                I.append(
                    item('Smallest direct gap', gp['direct_gap'], 'eV', 'What light sees first', 'direct_gap')
                )
            I += [
                item(
                    'Valence band maximum at k',
                    _point(gp['k_vbm']),
                    '',
                    'Fractions of the reciprocal vectors',
                ),
                item('Conduction band minimum at k', _point(gp['k_cbm'])),
            ]
        s0 = r.get('gap_path_scalar') or r.get('gap_scalar')
        if s0 and s0.get('gap') is not None and gp.get('gap') is not None and job['params'].get('soc'):
            I.append(
                item(
                    'Change from spin-orbit coupling',
                    gp['gap'] - s0['gap'],
                    'eV',
                    f'Without it: {s0["gap"]:.3f} eV',
                )
            )
        if r.get('discontinuity_eV'):
            I.append(item('Potential jump added', r['discontinuity_eV'], 'eV', 'Part of the GLLB-SC gap'))
        out.append({'id': 'gap', 'title': 'Band gap', 'items': I})
        ph = None if gp.get('metal') else dm_numbers(gp['gap'])
        if ph:
            out.append(
                {
                    'id': 'dm',
                    'title': 'As a dark-matter target',
                    'items': ph,
                    'note': 'Uses the GW gap.'
                    if r.get('gw')
                    else f'Uses the {f["name"]} gap as computed. {f["name"]} gaps: {f["gap"]}.',
                }
            )
    if r.get('mass_stencil'):
        extra['masses'] = masses(r['mass_stencil'])
    elif r.get('bands') or r.get('bands_soc'):
        extra['path_masses'] = path_masses(
            r.get('bands_soc')
            and {**r['bands_soc'], 'kpts': (r.get('bands') or r['bands_soc']).get('kpts')}
            or r['bands'],
            gp or {},
        )
    if r.get('energy_eV') is not None and not f.get('no_energy'):
        I = [
            item(
                'Total energy',
                r['energy_eV'],
                'eV',
                'Only differences between runs with the same settings and engine have meaning',
            ),
            item('Per atom', r['energy_eV'] / ((r.get('md') or {}).get('atoms') or len(at)), 'eV/atom'),
        ]
        if r.get('forces'):
            I.append(
                item(
                    'Largest force',
                    np.linalg.norm(np.array(r['forces']), axis=1).max(),
                    'eV/A',
                    'Near zero when the atoms are at rest',
                )
            )
        out.append({'id': 'energy', 'title': 'Energy and forces', 'items': I})
    if r.get('total_moment') is not None and not r.get('magnetic'):
        sy = at.get_chemical_symbols()
        mm = r.get('magnetic_moments') or []
        out.append(
            {
                'id': 'magnetism',
                'title': 'Magnetism',
                'items': [item('Total moment', r['total_moment'], 'Bohr magnetons per cell')]
                + [
                    item(f'{sy[i]} {i + 1}', m, 'Bohr magnetons', 'Inside the atomic sphere')
                    for i, m in enumerate(mm)
                    if abs(m) > 0.02
                ][:24],
            }
        )
    if r.get('relax', {}).get('frames'):
        F, c = r['relax']['frames'], relaxation(r['relax'])
        a, b = F[0], F[-1]
        I = []
        if r['relax'].get('cell'):
            I += [
                item(f'Lattice constant {n}', x, 'A', 'Of the usual cell of this crystal')
                for n, x in c['usual']
            ] + [item(f'{c["size"].capitalize()} change', round(c['volume'], 2), '%', 'From the start')]
        elif c['moved'] is not None:
            I.append(item('Largest atom movement', _small(c['moved']), 'A'))
        I += [
            item('Energy gained', (a['e'] - b['e']) * 1000 / len(at), 'meV/atom'),
            item(
                'Largest force now',
                _small(b.get('fmax')),
                'eV/A',
                f'Target {r["relax"]["target"]:.2g} eV/A' if r['relax'].get('target') else '',
            ),
            item('Steps', len(F)),
        ]
        if r['relax'].get('cell'):
            I += [
                item(f'Lattice vector {n}', q, 'A', f'{100 * (q / p - 1):+.2f} % from the start')
                for n, p, q in zip('abc', c['before'], c['after'])
            ]
            if c['moved'] is not None:
                I.append(item('Largest atom movement', _small(c['moved']), 'A', 'Relative to the cell'))
        if r.get('basis_stress_GPa'):
            push = [-x for x in r['basis_stress_GPa'][:3]]
            I.append(
                item(
                    'Pressure added for the cutoff',
                    round(sum(push) / 3, 2),
                    'GPa',
                    'A larger cell holds more plane waves; the stress of the program leaves that out. Taken from '
                    + (
                        'the waves just beyond the cutoff'
                        if job['engine'] == 'builtin'
                        else 'one calculation with a much higher cutoff'
                    )
                    + (
                        f': {push[0]:.1f}, {push[1]:.1f} and {push[2]:.1f} GPa along x, y and z.'
                        if max(push) - min(push) > 0.1
                        else '.'
                    ),
                )
            )
        out.append({'id': 'relax', 'title': 'Relaxation', 'items': I})
    if (r.get('eos') or {}).get('V0'):
        e = r['eos']
        x = extra['eos'] = equation_of_state(e, at)
        height = S.layer_height(at)
        note = f'Of the usual cell. {100 * (e["scale"] - 1):+.2f} % from the starting structure'
        out.append(
            {
                'id': 'eos',
                'title': 'Equation of state',
                'items': [
                    item(f'Lattice constant {n}', v, 'A', '' if i else note)
                    for i, (n, v) in enumerate(x['usual'])
                ]
                + (
                    [
                        # B counts volumes, which here are mostly empty: area = volume^(2/3) in this scan
                        item(
                            'Area modulus',
                            9 / 4 * e['B_GPa'] * height * e['scale'] / 10,
                            'N/m',
                            'Resistance of the layer against being stretched in both directions',
                        ),
                    ]
                    if height
                    else [
                        item('Bulk modulus', e['B_GPa'], 'GPa', 'Resistance against compression'),
                        item('Volume', e['V0'] / e['natoms'], 'A^3/atom'),
                        item(
                            'Pressure derivative of the bulk modulus',
                            round(x['B1'], 2),
                            '',
                            'Between 3 and 6 for most crystals',
                        ),
                    ]
                )
                + [
                    item('Points off the fitted curve', _small(x['miss']), 'meV/atom', 'Typical distance'),
                ],
            }
        )
    if r.get('converge'):
        extra['recommend'] = recommend(r['converge'])
    for topic in (
        stability,
        facets,
        stm,
        adsorption,
        manybody,
        magnetic_order,
        SC,
        fermi_surface,
        migdal,
        transport,
        barrier,
        squeeze,
        own_calculations,
        ribbons,
        dot_levels,
    ):
        out += part(extra, topic.sections, job, r, extra)
    out += part(extra, valleys.sections, job, r, extra)
    out += part(extra, heat.sections, job, r, folder, extra)
    out += part(extra, conduct.sections, job, r, extra)
    out += part(extra, X.sections, job, r, folder, extra)
    out += part(extra, dynamics.sections, job, r, folder, extra)
    out += part(extra, edges.sections, job, r, folder, extra)
    out += part(extra, berry.sections, job, r, folder, extra)
    o = X.optics_of(r)
    if o:
        nv = r.get('nelectrons')
        O = extra['optics'] = optics(o, at.get_volume(), nv)
        O['kernel'] = o.get('kernel')
        for a, d in O['dirs'].items():
            I = [
                # the free electrons of a metal screen a steady field completely: a finite number would only tell the damping that was put in
                *(
                    []
                    if (gp or {}).get('metal')
                    else [
                        item('Dielectric constant (electronic)', d['eps_inf'], '', 'Atoms held still'),
                        item('Refractive index', d['n0'], '', 'At low photon energy'),
                    ]
                ),
                item('Highest loss peak', d['plasmon_eV'], 'eV', 'Where energy loss is largest'),
                item('Reflectivity at low energy', d['R'][0] * 100, '%'),
            ]
            I.append(
                item(
                    'Kramers-Kronig sum',
                    d['kk'],
                    '',
                    f'Should be {d["kk_expected"]:.3f} (1 - 1/eps). A shortfall means the frequency range is too short',
                )
            )
            if d.get('f_sum_fraction') is not None:
                I.append(
                    item(
                        'f-sum rule',
                        d['f_sum_fraction'] * 100,
                        '%',
                        'Share of all electrons in the calculation that respond below the highest frequency; 100 % at infinite range. Meta-GGAs and a scissor shift can exceed 100 %',
                    )
                )
            out.append(
                {
                    'id': 'optics-' + a,
                    'title': 'Optical response' + (f' along {a}' if len(O['dirs']) > 1 else ''),
                    'items': I,
                }
            )
        out += part(extra, plasmons.sections, job, r, folder, o, extra)
    if r.get('elastic_raw'):
        E = extra['elastic'] = elastic(r['elastic_raw'], at)
        if E:
            I = [
                item(
                    'Mechanically stable',
                    'yes' if E['stable'] else 'no: at least one strain lowers the energy',
                )
            ]
            if E.get('young'):
                I += layer_items(E)
            if E.get('K'):
                I += [
                    item('Bulk modulus', E['K'], 'GPa', f'Voigt {E["KV"]:.1f}, Reuss {E["KR"]:.1f}'),
                    item('Shear modulus', E['G'], 'GPa', f'Voigt {E["GV"]:.1f}, Reuss {E["GR"]:.1f}'),
                    item("Young's modulus", E['E'], 'GPa', 'Average over all directions'),
                    item("Poisson's ratio", E['nu']),
                    item(
                        'Bulk / shear (Pugh)', E['pugh'], '', 'Above about 1.75 materials tend to be ductile'
                    ),
                    item('Elastic anisotropy', E['AU'], '', '0 = same in every direction'),
                    item('Sound speed, longitudinal', E['vl'], 'm/s'),
                    item('Sound speed, transverse', E['vt'], 'm/s'),
                    item('Debye temperature', E['debye_K'], 'K', 'From the average sound speed'),
                ]
            out.append({'id': 'elastic', 'title': 'Elastic properties', 'items': I})
    if r.get('phonons_ready') and os.path.exists(os.path.join(folder, 'phonopy.yaml')):
        try:
            P = extra['phonons'] = phonons(folder)
            T = np.array(P['thermal']['T'])
            i = int(np.argmin(np.abs(T - 300)))
            n = P['natoms']
            D = np.array(P['dos']['dos'])
            e = np.array(P['dos']['e_meV'])
            pos = e > 0
            I = [
                item(
                    'Dynamically stable',
                    'yes' if P['stable'] else f'no: imaginary modes down to {P["min_meV"]:.1f} meV',
                ),
                item('Highest frequency', P['max_meV'], 'meV', f'{P["max_meV"] * 8.06554:.0f} cm^-1'),
                item('Zero-point energy', float(0.5 * np.trapezoid(e[pos] * D[pos], e[pos])) / n, 'meV/atom'),
                item(
                    'Heat capacity at 300 K',
                    P['thermal']['Cv'][i] / n,
                    'J/(K mol atoms)',
                    'Classical limit 24.94',
                ),
                item('Entropy at 300 K', P['thermal']['S'][i] / n, 'J/(K mol atoms)'),
            ] + [
                item(f'Sound speeds along {a}', ' / '.join(f'{x:.0f}' for x in P['sound_m_s'][j]), 'm/s')
                for j, a in enumerate('xyz')
            ]
            for e, u2 in (P.get('swing') or {}).items():
                I.append(
                    item(
                        f'B factor of {e} at 300 K',
                        round(8 * math.pi**2 * u2[i], 3),
                        'A^2',
                        f'As diffraction measures it, zero-point motion included. The atoms swing by {math.sqrt(u2[i]):.3f} Å along each direction',
                    )
                )
            learned = r.get('phonons_from') == 'learned'
            out.append(
                {
                    'id': 'phonons',
                    'title': 'Vibrations' + (', estimated' if learned else ''),
                    'items': I,
                    'note': 'From the learned forces of this run, not from DFT directly. Frequencies are good to a few percent; the goal "Phonons" confirms them.'
                    if learned
                    else None,
                }
            )
        except ImportError:
            out.append(
                {
                    'id': 'phonons',
                    'title': 'Vibrations',
                    'items': [],
                    'note': 'The forces are ready. Install phonopy in the Python that runs Studio to see the phonons.',
                }
            )
    if g == 'slab' and r.get('profile') and r.get('bulk'):
        s = extra['slab'] = slab(r, (job.get('extra') or {}).get('bulk_reference'))
        I = [item('Work function', s['work_function'], 'eV', 'Vacuum level minus Fermi level')]
        if not s['even']:
            I[0]['note'] += '. Upper side of the slab, as all levels here'
            I.append(
                item('Work function of the lower side', s['below'], 'eV', 'The slab has two different sides')
            )
        if 'IP' in s:
            I = [
                item(
                    'Ionisation potential',
                    s['IP'],
                    'eV',
                    'Energy to lift an electron from the top of the valence band into vacuum',
                ),
                item('Electron affinity', s['EA'], 'eV', 'Uses the bulk gap of this functional'),
                item(
                    'Gap of the slab itself',
                    s['gap_slab'],
                    'eV',
                    f'Bulk {s["gap_bulk"]:.3f} eV. Thin slabs have wider gaps, and surface states can close them',
                ),
            ] + I
        cost = extra['slab']['price'] = facets.price(job, r)
        if cost is not None:
            rest = (job['params'].get('options') or {}).get('relax')
            I.append(
                item(
                    'Surface energy',
                    cost * facets.JOULE,
                    'J/m^2',
                    f'{1000 * cost:.0f} meV/Å². What it costs to cut the crystal open here, '
                    + ('after the atoms found their rest' if rest else 'before the atoms move')
                    + ('' if s['even'] else '; mean of the two sides'),
                )
            )
        out.append({'id': 'slab', 'title': 'Levels against vacuum', 'items': I})
    if g == 'interface' and r.get('profile') and r.get('bulk_a') and r.get('bulk_b'):
        i = job['extra']['info']
        x = job.get('extra') or {}
        s = extra['interface'] = interface(r, i, (x.get('refA'), x.get('refB')))
        a, b = job['extra']['nameA'], job['extra']['nameB']
        I = [
            item(
                'Valence band offset',
                s['dEv'],
                'eV',
                f'Positive: the valence band of {b} lies higher, so holes collect in {b}',
                'dEv',
            )
        ]
        if 'dEc' in s:
            I += [
                item(
                    'Conduction band offset',
                    s['dEc'],
                    'eV',
                    f'Positive: the conduction band of {b} lies higher, so electrons collect in {a}. Uses the gaps of this functional',
                    'dEc',
                ),
                item('Type', s['type']),
            ]
        I += [
            item('Potential step', s['dV'], 'eV', 'Electrostatic part'),
            item('Strain in ' + b, 100 * i['strain'], '%'),
        ]
        out.append({'id': 'interface', 'title': 'Band alignment', 'items': I})
    if g == 'defect' and r.get('charges') and r.get('host'):
        o = job['params'].get('options') or {}
        s = extra['defect'] = defect(
            r, float(o['eps_static']) if o.get('eps_static') else None, at.get_volume() ** (1 / 3), _refs(job)
        )
        I = [
            item(
                f'Level ({v["from"]:+d}/{v["to"]:+d})'.replace('+0', '0'),
                v['above_vbm'],
                'eV',
                _level_note(v),
            )
            for v in s['levels']
        ]
        if s['formation']:
            I.append(
                item(
                    'Formation energy, neutral',
                    s['lines'].get('0'),
                    'eV',
                    'Atoms exchanged with their elemental crystals. In a compound the true value depends on growth conditions',
                )
            )
        out.append(
            {
                'id': 'defect',
                'title': 'Defect levels',
                'items': I + [item('Concentration in this cell', 1e24 / at.get_volume(), 'cm^-3')],
                'note': None
                if o.get('eps_static')
                else 'No dielectric constant was given, so the image-charge correction is missing. Enter the static dielectric constant in the options.',
            }
        )
    return {'sections': out, 'extra': extra}


def dm_numbers(gap):
    from .advisor import physics

    p = physics(gap)
    if not p:
        return None
    return [
        item(
            'Lightest dark matter that can scatter an electron across the gap',
            p['m_min_scatter_keV'],
            'keV',
            'All kinetic energy of the fastest halo particle: 2 Eg / v^2 with v = 776 km/s',
        ),
        item(
            'Lightest dark matter that can be absorbed', p['m_min_absorb_eV'], 'eV', 'Mass equal to the gap'
        ),
        item(
            'Suggested operating temperature',
            p['T_floor_K'],
            'K',
            'Eg / (125 k): thermal carriers across the gap are then negligible. A rule of thumb',
        ),
    ]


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


# ---------------------------------------------------------------- trust
def is_metal(job, r):
    """Whether the crystal of a run is a metal: as computed or, where a run does not say, as known. An interface counts when one side is."""
    if job['goal'] == 'interface':
        return any((r.get(side) or {}).get('metal') for side in ('bulk_a', 'bulk_b'))
    for found in (r.get('gap'), r.get('host'), r):
        if found and found.get('metal') is not None:
            return bool(found['metal'])
    return bool(r.get('coupling')) or job.get('gap_exp') == 0


def through_corner(at, kpts):
    """The grid of a hexagonal crystal that holds the corner K of the zone, where the bands of graphite touch: its first two numbers can be divided
    by 3. None for other crystals, and if the grid holds K already."""
    a, b, _, _, _, angle = at.cell.cellpar()
    if abs(a - b) > 1e-3 * a or min(abs(angle - 60), abs(angle - 120)) > 0.1 or kpts[0] != kpts[1]:
        return None
    n = 3 * math.ceil(kpts[0] / 3)
    return None if n == kpts[0] else [n, n, kpts[2]]


def trust(job, r, st, extra):
    """Checks that a careful referee would make: [{level: ok|warn|bad|info, title, text, fix}].

    fix, where one clear step answers the point: {label, params to change, goal if it is another calculation}.
    """

    g, p = job['goal'], job['params']
    if g == own_hamiltonians.GOAL:
        return own_hamiltonians.trust(job, r, st, extra)
    if job['engine'] == own_calculations.ENGINE:
        return own_calculations.trust(job)
    at = S.from_dict(job['structure'])
    out = []

    def add(level, title, text, fix=None):
        out.append({'level': level, 'title': title, 'text': text, **({'fix': fix} if fix else {})})

    def relax(cell):
        return {'label': 'Relax it first', 'goal': 'relax', 'params': {'relax_cell': cell}}

    f = M.functional_of(p)
    els = set(at.get_chemical_symbols())
    fin = st.get('status') == 'done'
    away = job.get('imported')
    if fin and away and away.get('finished', True) is None:
        add(
            'info', 'Computed elsewhere', 'This kind of file does not say whether the program ended normally.'
        )
    else:
        add(
            'ok' if fin else 'warn',
            'Run finished' if fin else 'Not finished',
            'Every step ended normally.' if fin else 'Numbers shown so far are partial.',
        )
    model = r.get('wannier') or {}
    weakest = (model.get('window') or {}).get('weakest')
    if weakest is not None and weakest < 0.3:
        add(
            'warn',
            'Too few empty bands',
            'At some momenta the computed bands do not hold all of the atomic orbitals that the model is made of; the missing ones lie higher. The model is '
            'wrong there. Repeat with less empty space around the atoms: it holds fewer free waves, which take the places of these bands.',
        )
    off = model.get('symmetry_meV') or 0
    if off > 5:
        add(
            'warn',
            'The orbitals broke a symmetry',
            f'At momenta that the symmetry of the crystal makes alike, the energies of the model differ by up to {off:.0f} meV. Speeds, curvature and spins are off '
            'there as well. Repeat with a finer grid for the orbitals.',
        )
    out += (away or {}).get('notes') or []
    mol = job.get('molecule')
    if not mol and not p['kpts']:
        add(
            'info',
            'k-points not known',
            'The file does not say which grid was used. Look it up before you quote numbers.',
        )
    elif not mol and g != 'converge':
        b = 2 * np.pi * np.linalg.norm(np.linalg.inv(at.cell[:]), axis=0)
        used = ((r.get('barrier') or {}).get('dense') or p)['kpts']
        if job['engine'] == 'builtin' and (r.get('optics') or {}).get('mesh'):
            used = r['optics']['mesh']  # the spectrum; the grid is for the ground state only
        dk = [x / k for x, k in zip(b, used)]
        flat = advisor.flat_axes(at, g)
        dk = max(x for i, x in enumerate(dk) if i not in flat)
        metal = is_metal(job, r)
        kind = advisor.character(at, g in (*M.SLABS, 'ribbon', 'dots'))[0]
        lim = round(1.1 * advisor.spacing('standard', kind, metal, g), 2)
        fine = dk <= 1.05 * lim
        k = [max(x) for x in zip(p['kpts'], advisor.kgrid(at, lim, flat))]
        if g == 'topology':
            k = [n + n % 2 if n > 1 else n for n in k]
        better = {'kpts': k}
        if g == 'tc':  # the momentum grid grows with it, so that the two still fit together
            q = advisor.kgrid(at, 2 * lim, flat)
            better = {
                'kpts': [2 * n if n > 1 else 1 for n in q],
                'options': {**(p.get('options') or {}), 'qgrid': q},
            }
        add(
            'ok' if fine else 'warn',
            'k-point spacing',
            f'{dk:.2f} per Angstrom; {lim:g} or less is usual here.'
            + ('' if fine else ' Repeat with a denser grid before quoting numbers.'),
            None
            if fine
            else {'label': f'Repeat with {" × ".join(map(str, better["kpts"]))}', 'params': better},
        )
    frozen = sorted(els & set(gpaw_inner.INNER))
    if (
        job['engine'] == 'gpaw'
        and frozen
        and not away
        and not r.get('datasets')
        and f.get('gpaw') != 'GLLBSC'
        and fin
    ):
        add(
            'warn',
            f'Too few electrons for {" and ".join(frozen)}',
            f'This run is from before Studio kept the outermost inner shell of {" and ".join(frozen)} in GPAW. Its lattice constants come out up to 1.6 % too '
            'large, and pressures and gaps shift with them. New runs keep the shell: repeat it before you quote numbers.',
            {'label': 'Repeat with the shell', 'params': {}},
        )
    if r.get('exchange_grid') and p.get('kpts'):
        q, all_ = r['exchange_grid'], list(p['kpts'])
        add(
            'ok' if q == all_ else 'warn',
            'Exact exchange',
            'Every k-point exchanges with every other one, as it should.'
            if q == all_
            else f'It was sampled at {" × ".join(map(str, q))} momenta, for {" × ".join(map(str, all_))} k-points. Gaps are then too large, often by more than 1 eV, '
            'and pressures wrong. Do not use these numbers.',
            None
            if q == all_
            else {
                'label': 'Repeat with all momenta',
                'params': {'options': {**(p.get('options') or {}), 'nq': None}},
            },
        )
    if r.get('reduced_basis'):
        b = r['reduced_basis']
        error = float(f'{b["error_meV"]:.1g}')
        add(
            'ok' if b['error_meV'] < 5 else 'warn',
            'Bands between the exact momenta',
            f'Solved exactly at {b["momenta"]} momenta; everywhere else the error is below about {error:g} meV.',
        )
    for k, v in (extra.get('recommend') or {}).items():
        name = {'ecut': 'cutoff', 'kpts': 'k-points'}[k]
        found = ' × '.join(map(str, v['value'])) if k == 'kpts' else f'{v["value"]:g} eV'
        add(
            'ok' if v['converged'] else 'warn',
            f'The {name} settled' if v['converged'] else f'The {name} did not settle',
            f'From {found} on, energy and gap stay within 1 meV per atom and 10 meV.'
            if v['converged']
            else 'Energy or gap still changed at the last point. Extend the range.',
        )
    pw = job['engine'] == 'gpaw'
    if p['ecut'] and g != 'converge':
        if job['engine'] in advisor.PAW:
            lo, usual = 400, advisor.QUALITY['standard']['paw']
        else:  # norm-conserving pseudopotentials need more
            els = {a[0] for a in job['structure']['atoms']}
            stress = g in advisor.STRESS and (g != 'relax' or p.get('relax_cell'))
            files = ((job.get('meta') or {}).get('pseudos') or {}).values()
            soft = files and g not in advisor.RESPONSE and not advisor.rough(p['functional'])
            quick, usual = (
                advisor.cutoff_nc(els, q, stress, soft and advisor.from_dojo(files))[0]
                for q in ('quick', 'standard')
            )
            lo = max(quick, min(800, 0.85 * usual))
        add(
            'ok' if p['ecut'] >= lo else 'warn',
            'Plane-wave cutoff',
            f'{p["ecut"]:g} eV ({p["ecut"] / 13.6057:.0f} Ry). '
            + (
                'Typical for this engine.'
                if p['ecut'] >= lo
                else 'Low: fine for a first look, not for final numbers.'
            ),
            None if p['ecut'] >= lo else {'label': f'Repeat with {usual} eV', 'params': {'ecut': usual}},
        )
    gap = (r.get('gap') or {}).get('gap') or 0
    if job.get('gap_exp') == 0 and gap > 0.05:
        k = through_corner(at, p['kpts'])
        add(
            'warn',
            'Measured: no gap',
            f'This run found {gap:.2f} eV. Either the bands touch between the points of the grid'
            + (', as those of graphite do at the corner K' if k else '')
            + ', or the functional or the atoms of this run open a gap that the real crystal does not have. The bands along lines show which.',
            {'label': f'Repeat with {" × ".join(map(str, k))}', 'params': {'kpts': k}} if k else None,
        )
    if (
        g in ('scf', 'bands', 'optics', 'dos', 'interface')
        and not f.get('hybrid')
        and f['id'] != 'unknown'
        and (r.get('gap') or r.get('gap_path'))
    ):
        t = [(m, v[f['id']] - v['expt']) for m, v in M.accuracy_table().items() if f['id'] in v]
        add(
            'info',
            'Size of the gap',
            f'{f["name"]} gaps: {f["gap"]}.'
            + (
                f" In this project's {len(t)} benchmark crystals the error ranges from {min(x[1] for x in t):+.2f} to {max(x[1] for x in t):+.2f} eV."
                if t
                else ''
            ),
        )
    from ase.data import atomic_numbers

    hv = sorted(e for e in els if atomic_numbers[e] >= 49)
    if hv and g in ('scf', 'bands', 'gw') and not p.get('soc'):
        add(
            'warn',
            'Spin-orbit coupling is off',
            f'{", ".join(hv)}: it can move the gap by 0.1 to 1 eV.',
            {'label': 'Repeat with spin-orbit', 'params': {'soc': True}},
        )
    may = sorted(els & set(advisor.MAGNETIC))
    if may and not p.get('spin') and g not in ('magnetic', 'stability'):
        add(
            'warn',
            'Magnetic moments were left out',
            f'{" and ".join(may)} can carry one. The numbers only hold if the moments vanish in a run that allows them.',
            {'label': 'Check it', 'goal': 'scf', 'params': {'spin': True, 'soc': False}},
        )
    if p.get('soc') and pw and els & {'Pb', 'Bi', 'Tl', 'Hg'}:
        add(
            'info',
            'Spin-orbit for very heavy elements',
            'Added after the self-consistent run in the ZORA form. For PbTe and SnTe this agrees with fully relativistic Quantum ESPRESSO to about 0.05 eV (exploration/physics).',
        )
    if r.get('path_vs_scf_eV') is not None:
        x = r['path_vs_scf_eV']
        add(
            'ok' if x < 0.005 else 'bad',
            'Band path agrees with the main run',
            f'Same k-point, both runs: {1000 * x:.2f} meV apart.'
            + ('' if x < 0.005 else ' The path run lost part of the potential: do not use these bands.'),
        )
    a, b = r.get('gap') or {}, r.get('gap_path') or {}
    if b.get('gap') is not None and best_gap(r) is r.get('gap'):
        add(
            'warn',
            'The path misses the band edges',
            f'The gap is {b["gap"]:.3f} eV along the path but {a["gap"]:.3f} eV on the grid: '
            'the highest filled or lowest empty state lies away from the lines drawn. The smaller number is quoted.',
        )
    if r.get('relaxed') is not None:
        add(
            'ok' if r['relaxed'] else 'warn',
            'Atoms are at rest' if r['relaxed'] else 'Atoms were still moving',
            'The forces on the atoms reached the target.'
            if r['relaxed']
            else 'The relaxation stopped before the forces reached the target. Relax the crystal first, or repeat the run with a higher cutoff.'
            if g == 'elastic'
            else 'The relaxation ran out of steps before the forces reached the target. Relax the result once more.',
        )
    if r.get('converged') is not None:
        x = r.get('relax') or {}
        end = (x.get('frames') or [{}])[-1]
        L = []
        if end.get('fmax') is not None:
            L.append(
                f'Largest force {end["fmax"]:.3f} eV/A'
                + (f', target {x["target"]:.2g} eV/A.' if x.get('target') else '.')
            )
        if x.get('cell') and end.get('pressure_GPa') is not None:
            L.append(f'Pressure left in the cell: {end["pressure_GPa"]:.2f} GPa.')
        add(
            'ok' if r['converged'] else 'warn',
            'Relaxation target reached' if r['converged'] else 'Relaxation stopped early',
            ' '.join(L),
            None if r['converged'] else {'label': 'Go on from here', 'params': {}},
        )
    elif r.get('forces') and g in ('scf', 'bands', 'dos') and len(at) > 1 and not f.get('no_energy'):
        x = float(np.linalg.norm(np.array(r['forces']), axis=1).max())
        add(
            'ok' if x < 0.05 else 'warn' if x < 0.3 else 'bad',
            'Forces on the atoms',
            f'Largest {x:.3f} eV/A.'
            + (
                ''
                if x < 0.05
                else ' The structure is not at rest for this functional: relax it, or keep it if it is the measured one.'
            ),
            None if x < 0.05 else relax(False),
        )
    e = r.get('eos') or {}
    if e.get('V0'):
        add(
            'ok' if e['inside'] else 'bad',
            'Minimum inside the scanned range',
            'The energy curve brackets its lowest point.'
            if e['inside']
            else 'The lowest energy lies outside the volumes computed. Restart from the fitted lattice constant.',
        )
    x = extra.get('elastic')
    if x:
        hard = sorted(advisor.HARD & {a[0] for a in job['structure']['atoms']})
        if hard and job['engine'] in advisor.PAW and p['ecut'] < 0.9 * advisor.STIFF:
            add(
                'warn',
                'Cutoff for stresses',
                f'{" and ".join(hard)} need about {advisor.STIFF} eV here. Below that the stress misses many GPa, and C11 and C12 with it.',
                {'label': f'Repeat with {advisor.STIFF} eV', 'params': {'ecut': advisor.STIFF}},
            )
        q = abs(x['pressure_GPa'])
        add(
            'ok' if q < 1 else 'warn',
            'Starting pressure',
            f'{x["pressure_GPa"]:.2f} GPa.'
            + (
                ''
                if q < 1
                else ' The cell is not relaxed for this functional, which changes the constants by a few times this pressure. Relax the cell first.'
            ),
            None if q < 1 else relax(True),
        )
        if x['asymmetry'] > 3:
            add(
                'warn',
                'Asymmetry of the stiffness matrix',
                f'{x["asymmetry"]:.1f} {"N/m" if x.get("layer") else "GPa"} between C_ij and C_ji: the size of the numerical noise.',
            )
    x = extra.get('phonons')
    if x:
        add(
            'ok' if x['stable'] else 'bad',
            'No imaginary modes' if x['stable'] else 'Imaginary modes',
            'The crystal is at a minimum with respect to small displacements.'
            if x['stable']
            else f'Down to {x["min_meV"]:.1f} meV. Either the atoms or cell are not relaxed for this functional, the supercell is too small, or the crystal really distorts.',
        )
        flat = S.empty_axes(at)
        L = S.apart(at.cell[:] * np.array(r.get('supercell') or [1, 1, 1])[:, None], flat)
        direct = bool(r.get('dfpt') or r.get('coupling'))
        text = f'Forces are followed out to {L:.1f} A.' if direct else f'Shortest repeat {L:.1f} A.'
        if L < 9.5:
            text += (
                ' Below about 10 A the forces can reach around the cell. Frequencies suffer little, sound speeds a lot '
                f'(up to a factor of 2); try the next larger {"grid" if direct else "supercell"}.'
            )
        add(
            'ok' if L >= 9.5 else 'warn',
            'Momentum grid of the vibrations' if direct else 'Supercell size',
            text,
        )
        if len(els) > 1 and not is_metal(job, r) and not (r.get('dfpt') or {}).get('born'):
            add(
                'info',
                'Polar crystal',
                'The splitting between longitudinal and transverse optical modes at long wavelength is not included (it needs Born charges). The DFPT goal includes it.',
            )
    if g == 'interface':
        i = extra.get('interface')
        if i:
            m = max(i['flatA'], i['flatB'])
            add(
                'ok' if m < 0.03 else 'warn',
                'Flat potential inside both layers',
                f'Varies by {1000 * m:.0f} meV in the middle of the layers.'
                + (
                    ''
                    if m < 0.03
                    else ' The layers are too thin, or the interface carries a charge (polar surface). Use thicker layers.'
                ),
            )
            s = job['extra']['info']['strain']
            add(
                'ok' if s < 0.01 else 'warn' if s < 0.03 else 'bad',
                'Strain',
                f'{100 * s:.2f} % to force the lattices together.'
                + ('' if s < 0.01 else ' The offset belongs to the strained film, not to the free crystal.'),
            )
            if not (p.get('options') or {}).get('relax') and not job['extra']['info'].get('coherent'):
                add(
                    'warn',
                    'Atoms at the junction were not relaxed',
                    'The spacing at the junction is a guess from atomic radii. Switch on relaxation for the final number.',
                )
    if r.get('no_charges'):
        add(
            'info',
            'No bonds and charges',
            'GPAW computes this functional with its older code, from which Studio cannot read the density. A run with PBE shows where the electrons sit; that hardly depends on the functional.',
        )
    if g == 'slab' and extra.get('slab'):
        i = extra['slab']
        if not i['even']:
            add(
                'info',
                'Two different sides',
                f'The vacuum level differs by {i["vacuum_flat"]:.2f} eV between them. A dipole layer in the empty space keeps them from feeling each other.',
            )
        else:
            add(
                'ok' if i['vacuum_flat'] < 0.02 else 'warn',
                'Flat vacuum level',
                f'{1000 * i["vacuum_flat"]:.0f} meV across the vacuum.'
                + (
                    ''
                    if i['vacuum_flat'] < 0.02
                    else ' The two faces differ (dipole). Use a symmetric slab or more vacuum.'
                ),
            )
        add(
            'ok' if i['interior_flat'] < 0.05 else 'warn',
            'Bulk-like interior',
            f'The potential in the middle varies by {1000 * i["interior_flat"]:.0f} meV over one period.'
            + ('' if i['interior_flat'] < 0.05 else ' Use a thicker slab.'),
        )
    for topic in (
        manybody,
        magnetic_order,
        SC,
        migdal,
        transport,
        barrier,
        dynamics,
        plasmons,
        edges,
        berry,
        ribbons,
        dot_levels,
        heat,
        conduct,
    ):
        part(extra, topic.trust, job, r, extra, add)
    for topic in (fermi_surface, stability, facets, stm, adsorption):
        part(extra, topic.trust, extra, add)
    part(extra, X.trust, job, r, st, extra, add)
    if extra.get('failed') and st.get('status') not in ('running', 'queued'):
        add(
            'warn',
            'Part of the evaluation failed',
            '; '.join(extra['failed']) + '. The numbers are in results.json, under Files.',
        )
    for d in (extra.get('optics') or {}).get('dirs', {}).values():
        if not d['kk_expected']:
            continue
        q = abs(d['kk'] / d['kk_expected'] - 1)
        add(
            'ok' if q < 0.03 else 'warn',
            'Kramers-Kronig sum rule',
            f'{100 * (d["kk"] / d["kk_expected"] - 1):+.1f} % off.'
            + ('' if q < 0.03 else ' Extend the frequency range or add empty bands.'),
        )
        break
    if g == 'defect' and extra.get('defect'):
        L = at.get_volume() ** (1 / 3)
        add(
            'ok' if L > 14 else 'warn',
            'Supercell size',
            f'{L:.1f} A between the defect and its copies.'
            + (
                ''
                if L > 14
                else ' Shallow donors and acceptors spread over 20 to 100 A: this cell shows that they are shallow, not their depth.'
            ),
        )
    return out


# ---------------------------------------------------------------- tables for download
def tables(job, r, extra):
    """{name: csv text} of everything a run produced."""
    T = {}

    def row(*a):
        return ','.join(
            '' if x is None else (f'{x:.8g}' if isinstance(x, (float, np.floating)) else str(x)) for x in a
        )

    for k in ('bands', 'bands_soc', 'bands_dft'):
        if r.get(k):
            b = r[k]
            K = b.get('kpts') or (r.get('bands') or {}).get('kpts') or [[None] * 3] * len(b['x'])
            for s, e in enumerate(b['e']):
                T[k + (f'_spin{s + 1}' if len(b['e']) > 1 else '')] = '\n'.join(
                    [row('distance_per_A', 'k1', 'k2', 'k3', *[f'band{i + 1}_eV' for i in range(len(e[0]))])]
                    + [row(x, *q, *v) for x, q, v in zip(b['x'], K, e)]
                )
    if r.get('dos'):
        d = r['dos']
        P = d['parts']
        T['dos'] = '\n'.join(
            [
                row(
                    'energy_from_band_top_or_fermi_eV',
                    *[f'total{i + 1}' if len(d['total']) > 1 else 'total' for i in range(len(d['total']))],
                    *P,
                )
            ]
            + [row(*v) for v in zip(d['e'], *d['total'], *P.values())]
        )
    for a, d in (extra.get('optics') or {}).get('dirs', {}).items():
        T['optics_' + a] = '\n'.join(
            [row('energy_eV', 'eps1', 'eps2', 'loss_function', 'n', 'k', 'reflectivity', 'absorption_per_cm')]
            + [
                row(*v)
                for v in zip(
                    extra['optics']['w'],
                    d['eps1'],
                    d['eps2'],
                    d['elf'],
                    d['n'],
                    d['k'],
                    d['R'],
                    d['alpha_cm'],
                )
            ]
        )
    x = extra.get('phonons')
    if x:
        T['phonon_bands'] = '\n'.join(
            [row('distance_per_A', *[f'mode{i + 1}_meV' for i in range(len(x['freq_meV'][0]))])]
            + [row(a, *b) for a, b in zip(x['x'], x['freq_meV'])]
        )
        T['phonon_dos'] = '\n'.join(
            ['energy_meV,states_per_meV'] + [row(*v) for v in zip(x['dos']['e_meV'], x['dos']['dos'])]
        )
        t = x['thermal']
        T['thermal'] = '\n'.join(
            ['T_K,Cv_J_per_K_mol_cell,S_J_per_K_mol_cell,F_kJ_per_mol_cell']
            + [row(*v) for v in zip(t['T'], t['Cv'], t['S'], t['F'])]
        )
    if (extra.get('elastic') or {}).get('C'):
        name, head = (
            ('elastic_N_per_m', 'xx,yy,xy')
            if extra['elastic'].get('layer')
            else ('elastic_GPa', 'xx,yy,zz,yz,xz,xy')
        )
        T[name] = '\n'.join([head] + [row(*v) for v in extra['elastic']['C']])
    if r.get('eos'):
        T['eos'] = '\n'.join(['volume_A3,energy_eV'] + [row(*v) for v in zip(r['eos']['V'], r['eos']['E'])])
    if r.get('relax'):
        T['relaxation'] = '\n'.join(
            ['step,energy_eV,largest_force_eV_per_A,pressure_GPa']
            + [
                row(i + 1, f['e'], f.get('fmax'), f.get('pressure_GPa'))
                for i, f in enumerate(r['relax']['frames'])
            ]
        )
    if r.get('profile'):
        m = (extra.get('interface') or extra.get('slab') or {}).get('macro') or [None] * len(
            r['profile']['z']
        )
        T['potential'] = '\n'.join(
            ['z_A,planar_average_eV,macroscopic_average_eV']
            + [row(*v) for v in zip(r['profile']['z'], r['profile']['v'], m)]
        )
    if extra.get('defect'):
        d = extra['defect']
        q = list(d['lines'])
        T['defect_energies'] = '\n'.join(
            [row('fermi_level_eV', *[f'charge_{c}_eV' for c in q])]
            + [row(x, *[d['lines'][c] + int(c) * x for c in q]) for x in np.linspace(0, d['gap'] or 1.0, 41)]
        )
    for k in ('ecut', 'kpts'):
        if (r.get('converge') or {}).get(k):
            T['convergence_' + k] = '\n'.join(
                [row(k, 'energy_eV_per_atom', 'gap_eV', 'irreducible_k')]
                + [
                    row('x'.join(map(str, v[0])) if isinstance(v[0], list) else v[0], *v[1:])
                    for v in r['converge'][k]
                ]
            )
    manybody.tables(r, row, T)
    magnetic_order.tables(r, row, T, extra)
    SC.tables(r, extra, row, T)
    fermi_surface.tables(row, T, extra)
    stability.tables(row, T, extra)
    facets.tables(row, T, extra)
    stm.tables(row, T, extra)
    adsorption.tables(row, T, extra)
    migdal.tables(row, T, extra)
    transport.tables(r, row, T, extra)
    barrier.tables(r, row, T, extra)
    dynamics.tables(r, row, T, extra)
    plasmons.tables(row, T, extra)
    edges.tables(row, T, extra)
    berry.tables(row, T, extra)
    ribbons.tables(row, T, extra)
    dot_levels.tables(row, T, extra)
    heat.tables(row, T, extra)
    conduct.tables(row, T, extra)
    own_calculations.tables(r, row, T)
    own_hamiltonians.tables(r, row, T)
    X.tables(job, r, extra, row, T)
    return T
