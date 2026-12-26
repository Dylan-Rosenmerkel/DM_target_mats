"""Results of the runs that compute how a material answers a field, a push or a passing particle: TDDFT and BSE spectra, molecular excitations,
DFPT (Born charges, infrared response, static dielectric constant), Wannier functions, and the loss function at every momentum with its direction.

analysis.py calls sections(), trust() and tables(); dm.py calls momentum() and polar(). Units: eV and Angstrom unless a key says otherwise."""

import math
import os

import numpy as np

from . import excitons
from . import structures as S
from .files import read_json

COULOMB = 14.3996448  # e^2 / (4 pi eps0), eV A
H2_M = 7.61996424  # hbar^2 / m_e, eV A^2
H2_AMU = 4.18015929e-3  # hbar^2 / (1 amu), eV^2 A^2 / eV: turns e^2/(amu A^3) into (hbar w)^2
HBARC = 1973.269804  # eV A
BOHR, HARTREE = 0.529177210903, 27.211386246
F_SUM = 2 / (math.pi * COULOMB * H2_M)  # oscillator strength per eV = F_SUM w alpha2(w), alpha2 in A^3
# Which kernel stands for the material: the most complete one. The Bethe-Salpeter equation comes last although it is the best at the absorption
# edge: it holds a few bands around the gap only, so its dielectric constant and its energy loss are far too small.
RANK = {'LR': 3, 'Bootstrap': 2, 'ALDA': 1, 'RPA': 0, 'BSE': -1}
KERNEL = {
    'RPA': 'RPA (no exchange-correlation kernel)',
    'ALDA': 'TDDFT, adiabatic local kernel (ALDA)',
    'LR': 'TDDFT, long-range kernel -a/q^2',
    'Bootstrap': 'TDDFT, bootstrap kernel',
    'BSE': 'Bethe-Salpeter equation (electron-hole attraction)',
}


# ---------------------------------------------------------------- spectra
def optics_of(r, kernel=None):
    """The optical response of a run in one format, whatever goal produced it: {w, directions, scissor}, or None. TDDFT runs hold several kernels."""
    if r.get('optics'):
        return r['optics']
    t = r.get('tddft') or {}
    K = {k: v for k, v in (t.get('kernels') or {}).items() if v and any(a in v for a in 'xyz')}
    if t.get('molecule') or not K:
        return None
    k = kernel if kernel in K else main_kernel(K)
    return {
        'w': K[k].get('w') or t['w'],
        'directions': {a: K[k][a] for a in 'xyz' if a in K[k]},
        'scissor': t.get('scissor') or 0.0,
        'kernel': k,
    }


def main_kernel(K):
    """ALDA for finite momentum and collective peaks, unless a long-range kernel was computed."""
    return max(K, key=lambda k: RANK.get(k, 0))


def _peaks(w, y, least=0.03):
    """Local maxima that rise at least `least` of the highest one above the neighbouring minima: [(index, left, right)]."""
    top, out, lo = float(np.max(y)), [], 0
    for i in range(1, len(y) - 1):
        if y[i] < y[i - 1] or y[i] <= y[i + 1]:
            if y[i] < y[lo]:
                lo = i
            continue
        if out and y[i] - y[lo] < least * top:  # a shoulder: keep the higher of the two
            if y[i] > y[out[-1][0]]:
                out[-1] = (i, out[-1][1])
            continue
        if y[i] - y[lo] >= least * top:
            out.append((i, lo))
            lo = i
    cut = [b for _, b in out[1:]] + [len(y) - 1]
    return [(i, a, b) for (i, a), b in zip(out, cut)]


def molecule(t, electrons=None):
    """Polarisability, photoabsorption cross section, excitation peaks and dispersion coefficient from the response of one molecule."""
    w = np.array(t['w'])
    out = {'w': t['w'], 'kernels': {}}
    for k, v in t['kernels'].items():
        ax = [a for a in 'xyz' if a in v]
        if len(ax) < 3:
            continue
        a1 = np.array([v[a]['alpha1'] for a in ax])
        a2 = np.array([v[a]['alpha2'] for a in ax])
        m = a2.mean(0)
        s = F_SUM * w * m  # oscillator strength per eV
        P = []
        for i, a, b in _peaks(w, s):
            share = [float(np.trapezoid((w * q)[a : b + 1], w[a : b + 1])) for q in a2]
            P.append(
                {
                    'E': float(w[i]),
                    'f': float(np.trapezoid(s[a : b + 1], w[a : b + 1])),
                    'axis': ax[int(np.argmax(share))],
                    'polarised': max(share) / max(sum(share), 1e-12),
                }
            )
        st = a1[:, 0]
        u = np.geomspace(1e-2, 1e3, 400)  # imaginary energies for the Casimir-Polder integral
        iso = np.array([2 / math.pi * np.trapezoid(w * m / (w**2 + x**2), w) for x in u])
        out['kernels'][k] = {
            'sigma_Mb': (4 * math.pi * w / HBARC * m * 100).tolist(),  # 1 A^2 = 100 Mb
            'strength': s.tolist(),
            'axes': {a: (F_SUM * w * q).tolist() for a, q in zip(ax, a2)},
            'peaks': P[:24],
            'alpha': st.tolist(),
            'alpha_mean': float(st.mean()),
            'f_total': float(np.mean([v[a]['f_sum'] for a in ax])),
            'C6_au': float(3 / math.pi * np.trapezoid(iso**2, u) / (BOHR**6 * HARTREE)),
        }
    out['electrons'] = electrons
    return out


# ---------------------------------------------------------------- DFPT: infrared response
def infrared(folder, d, gamma=None, n=1600):
    """Dielectric function of the lattice from the vibrations at Gamma and the Born charges:

        eps(w) = eps_inf + (4 pi e^2 / V) sum_m S_m / (w_m^2 - w^2 - i w g_m),   S_m = |sum_j Z*_j e_jm / sqrt(M_j)|^2

    gamma: line width as a fraction of the frequency (default 1 %). Longitudinal frequencies come from phonopy with the direction-dependent term."""
    from .analysis import vibrations

    with vibrations(folder) as ph:
        return _infrared(ph, d, gamma, n)


def _infrared(ph, d, gamma, n):
    u = ph.unitcell
    mass = np.array(u.masses)
    Z, e8 = np.array(d['born']), np.array(d['eps_inf'])
    V = abs(np.linalg.det(np.array(u.cell)))
    nac, ph.nac_params = ph.nac_params, None  # transverse modes: without the long-range field
    try:
        D = ph.dynamical_matrix
        D.run([0, 0, 0])
        lam, e = np.linalg.eigh(np.array(D.dynamical_matrix))
    finally:
        ph.nac_params = nac
    unit = 15.633302 * 4.135667696e-3  # phonopy's THz conversion -> eV
    w = np.sign(lam) * np.sqrt(np.abs(lam)) * unit
    e = e.T.reshape(len(w), len(mass), 3)
    p = np.einsum(
        'jab,mjb->ma', Z, e / np.sqrt(mass)[:, None]
    )  # dipole per normal coordinate; Z[j][field][displacement]
    S_ = np.einsum('ma,mb->mab', p, p.conj()).real
    pre = 4 * math.pi * COULOMB * H2_AMU / V
    keep = w > 1e-3  # the three acoustic modes carry no dipole
    g = gamma or 0.01
    top = 1.3 * max(w.max(), 0.01)
    x = np.unique(
        np.concatenate(
            [np.linspace(top / n, top, n), *[v * (1 + g * np.linspace(-4, 4, 41)) for v in w[keep]]]
        )
    )
    x = x[x > 0]
    eps = e8[None] + sum(
        pre * S_[m][None] / (w[m] ** 2 - x**2 - 1j * g * w[m] * x)[:, None, None]
        for m in np.flatnonzero(keep)
    )
    e0 = e8 + sum(pre * S_[m] / w[m] ** 2 for m in np.flatnonzero(keep))
    LO = []
    if nac is not None:
        for a in np.eye(3):
            ph.run_qpoints([[0, 0, 0]], nac_q_direction=a @ np.array(u.cell).T)
            LO.append((np.array(ph.qpoints.frequencies)[0] * 4.135667696e-3).tolist())
    return {
        'w': x.tolist(),
        'modes': [
            {
                'meV': float(1000 * w[m]),
                'cm': float(8065.544 * w[m]),
                'strength': float(np.trace(S_[m])),
                'active': bool(np.trace(S_[m]) > 1e-3 * max(1e-9, max(np.trace(q) for q in S_))),
            }
            for m in range(len(w))
        ],
        'eps0': e0.tolist(),
        'eps_inf': e8.tolist(),
        'LO_meV': (1000 * np.array(LO)).tolist(),
        'directions': {
            a: {
                'eps1': eps[:, i, i].real.tolist(),
                'eps2': eps[:, i, i].imag.tolist(),
                'elf': (-1 / eps[:, i, i]).imag.tolist(),
            }
            for i, a in enumerate('xyz')
        },
        'width': g,
    }


def polar(job, r, folder):
    """Loss function of the lattice for the Rate Lab: Im[-1/eps(w)] below the first zone edge, where one phonon answers with its long-range field."""
    I = infrared(folder, r['dfpt'])
    at = S.from_dict(job['structure'])
    w = np.array(I['w'])
    D = I['directions']
    elf = np.mean([D[a]['elf'] for a in D], axis=0)
    edge = (6 * math.pi**2 / at.get_volume()) ** (
        1 / 3
    ) * HBARC  # radius of a sphere with the volume of the zone, eV
    active = [m['meV'] / 1000 for m in I['modes'] if m['active']]
    if not active:
        raise ValueError('No vibration of this crystal carries a dipole, so a dark photon cannot excite one.')

    def W(q, e):
        return np.where(np.asarray(q) < edge, np.interp(e, w, elf, left=0, right=0), 0.0)

    return {
        'W': W,
        'gap': 0.5 * min(active),
        'density': at.get_masses().sum() * 1.66053907 / at.get_volume(),
        'name': job['name'],
        'w0': w,
        'elf0': elf,
        'eps2': None,
        'grid': w,
        'phonon': True,
        'full': False,
        'quality': 'Polar vibrations from perturbation theory: loss function of the lattice at long wavelength, cut off at the zone edge. '
        'Good for light mediators and masses below about 1 MeV; heavy mediators need the full momentum dependence.',
    }


# ---------------------------------------------------------------- the loss function at every momentum
_Q = {}


def tabled(r):
    """What a run says about its loss function at every momentum (loss_q.npz), None if it has none: {qmax 1/A, n, f_sum, mesh (built-in engine)}."""
    m = (r.get('tddft') or {}).get('momenta') or (r.get('optics') or {}).get('table') or {}
    return m if m.get('done') else None


def table(folder):
    """The stored W(q + G, w) of a run: {w, q [n,3] 1/A, weight [n], kernels {name: [n, w]}, ops [m,3,3]}."""
    p = os.path.join(folder, 'loss_q.npz')
    k = (p, os.path.getmtime(p))
    t = _Q.get(k)
    if t is None:
        with np.load(p) as z:
            t = {
                'w': z['w'].astype(float),
                'q': z['q'].astype(float),
                'weight': z['weight'].astype(float),
                'ops': z['ops'].astype(float) if 'ops' in z.files else np.eye(3)[None],
                'kernels': {n: np.maximum(z[n].astype(float), 0) for n in z.files if n in KERNEL},
            }
        _Q.clear()
        _Q[k] = t
    return t


def radial(t, kernel, spacing):
    """(q [1/A], W[q, w]): average over directions in shells half a k-point spacing wide, with the long-wavelength limit as the first entry."""
    q = np.linalg.norm(t['q'], axis=1)
    W = t['kernels'][kernel]
    b = np.where(q < 1e-6, 0, 1 + np.floor(q / (spacing / 2)).astype(int))
    Q, A = [], []
    for i in np.unique(b):
        k = b == i
        g = t['weight'][k]
        Q.append(float(np.average(q[k], weights=g)))
        A.append(np.average(W[k], axis=0, weights=g))
    return np.array(Q), np.array(A)


def bilinear(q, w, A):
    """Interpolating function of (q, w); zero outside the table."""

    def f(x, y):
        x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
        i = np.clip(np.searchsorted(q, x) - 1, 0, len(q) - 2)
        j = np.clip(np.searchsorted(w, y) - 1, 0, len(w) - 2)
        a, b = (x - q[i]) / (q[i + 1] - q[i]), (y - w[j]) / (w[j + 1] - w[j])
        v = (1 - a) * ((1 - b) * A[i, j] + b * A[i, j + 1]) + a * (
            (1 - b) * A[i + 1, j] + b * A[i + 1, j + 1]
        )
        return np.where((x <= q[-1]) & (y <= w[-1]) & (y >= w[0]), np.maximum(v, 0), 0.0)

    return f


def momentum(job, r, folder, kernel=None):
    """Rate Lab source with the computed momentum dependence (no Penn model), plus what the directional rate needs."""
    t = table(folder)
    at = S.from_dict(job['structure'])
    n = max(1, int(np.prod(tabled(r).get('mesh') or job['params']['kpts'] or 1)))
    zone = (2 * math.pi) ** 3 / at.get_volume()  # volume of the Brillouin zone, 1/A^3
    k = kernel if kernel in t['kernels'] else 'ALDA' if 'ALDA' in t['kernels'] else 'RPA'
    q, A = radial(t, k, (zone / n) ** (1 / 3))
    g, light = r.get('gap') or {}, optics_of(r) or {}
    e2 = [x['eps2'] for x in light.get('directions', {}).values()]
    out = {
        'W': None,
        'gap': 0.0 if g.get('metal') else (g.get('gap') or 0.0) + (light.get('scissor') or 0.0),
        'density': at.get_masses().sum() * 1.66053907 / at.get_volume(),
        'name': job['name'],
        'w0': t['w'],
        'elf0': A[0],
        # for what is absorbed as a whole and brings no momentum
        'eps2': np.interp(t['w'], light['w'], np.mean(e2, axis=0)) if e2 else None,
        'q': q,
        'table': A,
        'full': True,
        'zone': zone,
        'kernel': k,
        'folder': folder,
        'rotations': (job.get('extra') or {}).get('rotations'),
        'qmax_eV': float(q[-1] * HBARC),
        'quality': f'Computed at every momentum up to {q[-1] * HBARC / 1000:.1f} keV ({KERNEL[k]}, local fields included). Larger momenta are left out, so the rate is a lower bound.',
    }
    f = bilinear(q * HBARC, t['w'], A)
    out['W'] = f
    return out


# ---------------------------------------------------------------- rates that depend on direction
def wind(hours, axis=(0, 0, 1)):
    """Direction of the Earth's motion through the halo in the crystal frame, one unit vector per hour of the sidereal day.

    Set-up of Griffin et al. (PRD 98, 115034) and Coskuner et al. (PRD 103, 016006): the axis of the Earth stands at 42 degrees to its motion. The crystal is
    fixed to the ground so that `axis` points along the wind at t = 0; the wind then moves on a cone and stands at 84 degrees half a day later."""
    th, f = math.radians(42), 2 * math.pi * np.asarray(hours, float) / 24
    s, c = math.sin(th), math.cos(th)
    v = np.stack([s * np.sin(f), s * c * (np.cos(f) - 1), c * c + s * s * np.cos(f)], 1)
    z = np.array(axis, float) / np.linalg.norm(axis)
    x = np.cross([0, 1, 0] if abs(z[1]) < 0.9 else [1, 0, 0], z)
    x /= np.linalg.norm(x)
    return v @ np.stack([x, np.cross(z, x), z])


def h(vmin, c):
    """int d^3v f(v) delta(v.q - vmin) for the truncated Maxwell halo seen from the moving Earth; c = cosine between q and the Earth's velocity.

    The average over all directions is eta(vmin) / 2."""
    from scipy.special import erf

    from dmtargets import constants as C

    z = C.vesc / C.v0
    N = math.pi**1.5 * C.v0**3 * (erf(z) - 2 / math.sqrt(math.pi) * z * math.exp(-z * z))
    v = np.abs(vmin + c * C.vE)
    return math.pi * C.v0**2 / N * np.where(v < C.vesc, np.exp(-((v / C.v0) ** 2)) - math.exp(-z * z), 0.0)


def modulation(src, m, F, delta=0.0, hours=None, axis=(0, 0, 1), emin=None, nw=90):
    """Rate through a sidereal day divided by its direction-free value, for dark-matter mass m (eV) and form factor F(q in eV).

    Only what differs from the average over directions enters, in W and in the halo, so a material that answers equally in all directions gives
    exactly 1 on any k-point grid."""
    from dmtargets import constants as C
    from dmtargets.halo import eta

    hours = np.arange(24) if hours is None else np.asarray(hours)
    t = table(src['folder'])
    q = np.linalg.norm(t['q'], axis=1)
    vm = C.vE + C.vesc
    lo, top = max(src['gap'], emin or 0), min(0.5 * m * vm**2 - delta, t['w'][-1])
    if top <= lo:
        return hours, np.ones(len(hours)), 0.0
    w = np.linspace(lo, top, nw)
    keep = (q > 1e-6) & (q * HBARC > (lo + delta) / vm * 0.9) & (q * HBARC < 2.02 * m * vm)
    Q, g, qe = t['q'][keep], t['weight'][keep], q[keep] * HBARC
    W = np.array([np.interp(w, t['w'], a) for a in t['kernels'][src['kernel']][keep]])
    vmin = (w[None] + delta) / qe[:, None] + qe[:, None] / (2 * m)
    base = src['W'](qe[:, None], w[None])
    pre = g * qe * np.asarray(F(qe)) ** 2  # common factors cancel in the ratio
    # isotropic rate from the same one-dimensional integral the spectrum uses
    x = np.geomspace(lo / vm, min(2 * m * vm, src['qmax_eV']), 400)
    iso = np.trapezoid(
        np.trapezoid(
            x[:, None] ** 4
            * F(x)[:, None] ** 2
            * src['W'](x[:, None], w[None])
            * eta(((w[None] + delta) / x[:, None] + x[:, None] / (2 * m)).ravel()).reshape(len(x), len(w)),
            np.log(x),
            axis=0,
        ),
        w,
    )
    unit = src['zone'] * HBARC**3 / (4 * math.pi)
    e = Q / np.linalg.norm(Q, axis=1)[:, None]
    ops = t['ops']
    if src.get('rotations'):  # a molecular crystal: the same molecule in several orientations
        ops = np.array([np.array(R) @ o for R in src['rotations'] for o in ops])
    ops = np.concatenate([ops, -ops])  # time reversal: W(-q) = W(q)
    v = wind(hours, axis)
    open_ = vmin < vm
    out = np.zeros(len(hours))
    for i, d in enumerate(v):
        c = np.einsum('mab,nb,a->nm', ops, e, d)  # cosines for every symmetry copy of every momentum
        k, j = np.nonzero(open_)
        mean = np.zeros_like(vmin)
        mean[k, j] = 2 * h(vmin[k, j][:, None], c[k]).mean(1) - eta(vmin[k, j])
        out[i] = np.trapezoid((pre[:, None] * (W - base) * mean).sum(0), w) * unit
    return hours, 1 + out / max(iso, 1e-300), float(iso)


# ---------------------------------------------------------------- readable output
def _row(*a):
    return [None if isinstance(x, float) and not math.isfinite(x) else x for x in a]


def sections(job, r, folder, extra):
    from .analysis import item

    out, at = [], S.from_dict(job['structure'])
    t = r.get('tddft')
    if t and t.get('molecule') and t.get('kernels'):
        m = extra['molecule'] = molecule(t, r.get('nelectrons'))
        extra['scissor'] = t.get('scissor') or 0.0
        if m['kernels']:
            k = main_kernel(m['kernels'])
            x = m['kernels'][k]
            a = sorted(x['alpha'])
            m['main'] = k
            first = next((p for p in x['peaks'] if p['f'] > 0.01), None)
            out.append(
                {
                    'id': 'excitations',
                    'title': 'What light can excite',
                    'items': [
                        item(
                            'First bright excitation',
                            first and first['E'],
                            'eV',
                            f'{KERNEL[k]}. {1239.84 / first["E"]:.0f} nm' if first else '',
                            'first',
                        ),
                        item(
                            'Its strength',
                            first and first['f'],
                            'electrons',
                            'Oscillator strength: how many electrons take part',
                        ),
                        item(
                            'Polarisability',
                            x['alpha_mean'],
                            'A^3',
                            'Average over directions, atoms held still',
                        ),
                        item(
                            'Largest / smallest direction',
                            a[-1] / a[0] if a[0] > 0 else None,
                            '',
                            '1 = the same in every direction. Large values make the event rate change through the day',
                        ),
                        item(
                            'Dispersion coefficient C6',
                            x['C6_au'],
                            'hartree bohr^6',
                            'Strength of the van der Waals attraction between two of these molecules',
                        ),
                    ],
                    'table': {
                        'cols': ['Energy (eV)', 'Wavelength (nm)', 'Strength', 'Along', 'Polarised (%)'],
                        'rows': [
                            _row(
                                round(p['E'], 3),
                                round(1239.84 / p['E'], 1),
                                round(p['f'], 3),
                                p['axis'],
                                round(100 * p['polarised']),
                            )
                            for p in x['peaks']
                        ],
                    },
                    'note': 'Peaks are read from the spectrum, so close excitations merge. Dark states (zero strength) do not show here; the state list finds them.',
                }
            )
    if r.get('casida'):
        out.append(
            {
                'id': 'states',
                'title': 'Excited states one by one',
                'items': [
                    item(
                        'Lowest excited state',
                        r['casida'][0]['E'],
                        'eV',
                        'It may be dark: light cannot reach it directly, but scattering can',
                    ),
                    item(
                        'Brightest state in the list',
                        max(r['casida'], key=lambda s: s['f'])['E'],
                        'eV',
                        'Too high in this method: see the note below',
                    ),
                ],
                'table': {
                    'cols': ['Energy (eV)', 'Strength', 'Mostly'],
                    'rows': [_row(round(s['E'], 3), round(s['f'], 4), s['text']) for s in r['casida'][:40]],
                },
                'note': 'Singlet states from the Casida equation with the local kernel: the lowest ones and the six brightest. H is the highest filled orbital, L the lowest empty one. Use this list for dark and weak states, which few orbitals describe well. A bright state is a collective motion that needs many more empty orbitals than the few used here, so it comes out too high, often by 1 eV or more; read its position from the spectrum above.',
            }
        )
    K = (t or {}).get('kernels') or {}
    if t and not t.get('molecule') and K:
        w = np.array(t['w'])
        metal = (r.get('gap') or {}).get('metal')
        rows = []
        for k, v in K.items():
            ax = [a for a in 'xyz' if a in v]
            if not ax:
                continue
            ww = np.array(v.get('w') or w)
            e2 = np.mean([v[a]['eps2'] for a in ax], axis=0)
            L = np.mean([v[a]['elf'] for a in ax], axis=0)
            rows.append(
                _row(
                    KERNEL[k],
                    'infinite' if metal else round(float(np.mean([v[a]['eps1'][0] for a in ax])), 3),
                    round(float(ww[np.argmax(e2)]), 2),
                    None if k == 'BSE' else round(float(ww[np.argmax(L)]), 2),
                )
            )
        if t.get('excitons'):
            out += excitons.sections(job, at, t['excitons'], extra)
        extra['kernels'] = [k for k in K if any(a in K[k] for a in 'xyz')]
        out.append(
            {
                'id': 'kernels',
                'title': 'How much the electron-hole interaction changes',
                'items': (
                    []
                    if metal
                    else [
                        item(
                            'Gap correction added',
                            t.get('scissor') or 0.0,
                            'eV',
                            'Moves every empty band up by this much before the response is computed',
                        )
                    ]
                )
                + (
                    [
                        item(
                            'Strength of the long-range kernel',
                            t['alpha'],
                            '',
                            'a in -a/q^2, from the dielectric constant (Botti et al., PRB 69, 155112) unless you set it',
                        )
                    ]
                    if t.get('alpha') is not None
                    else []
                ),
                'table': {
                    'cols': ['Theory', 'Dielectric constant', 'Absorption peak (eV)', 'Loss peak (eV)'],
                    'rows': rows,
                },
            }
        )
    if tabled(r) and os.path.exists(os.path.join(folder, 'loss_q.npz')):
        s = momentum(job, r, folder)
        q, A = s['q'], s['table']
        pick = np.unique(np.searchsorted(q, np.linspace(0, q[-1], 28)).clip(0, len(q) - 1))
        extra['momentum'] = {
            'q': q[pick].tolist(),
            'w': s['w0'].tolist(),
            'W': np.round(A[pick], 6).tolist(),
            'kernel': s['kernel'],
            'f_sum': tabled(r)['f_sum'],
        }
        out.append(
            {
                'id': 'momentum',
                'title': 'Loss function at every momentum',
                'items': [
                    item(
                        'Largest momentum',
                        q[-1] * HBARC / 1000,
                        'keV',
                        f'{q[-1]:.2f} per Angstrom. Above it the rate is not computed',
                    ),
                    item('Momenta stored', tabled(r)['n'], '', 'Before symmetry copies'),
                ],
                'note': f'{KERNEL[s["kernel"]]}. The Rate Lab uses this table directly: no model for the momentum dependence, and rates that change with the direction of the dark-matter wind.',
            }
        )
    if r.get('loss_line'):
        out.append(
            {
                'id': 'loss_line',
                'title': 'Energy loss at chosen momenta',
                'items': [],
                'table': {
                    'cols': ['Theory', 'Momentum (1/A)', 'Loss peak (eV)', 'Height'],
                    'rows': [
                        _row(
                            {'IPA': 'Independent electrons'}.get(x['kernel'], x['kernel']),
                            x['q_invA'],
                            round(x['w'][int(np.argmax(x['elf']))], 2),
                            round(max(x['elf']), 3),
                        )
                        for x in r['loss_line']
                    ],
                },
                'note': 'Lanczos method: no empty bands are used, so there is no band count to converge.',
            }
        )
    d = r.get('dfpt')
    if d and d.get('eps_inf'):
        I = []
        e8 = np.array(d['eps_inf'])
        I.append(
            item(
                'Electronic dielectric constant',
                np.trace(e8) / 3,
                '',
                'Atoms held still' + _aniso(e8),
                'eps_inf',
            )
        )
        if r.get('phonons_ready') and os.path.exists(os.path.join(folder, 'phonopy.yaml')):
            ir = extra['infrared'] = infrared(folder, d)
            e0 = np.array(ir['eps0'])
            to = [m['meV'] for m in ir['modes'] if m['active']]
            I.append(
                item(
                    'Static dielectric constant',
                    np.trace(e0) / 3,
                    '',
                    'Atoms free to move: what a slow field sees, and what defect corrections need'
                    + _aniso(e0),
                    'eps0',
                )
            )
            if to:
                I += [
                    item(
                        'Strongest infrared line',
                        max(ir['modes'], key=lambda m: m['strength'])['meV'],
                        'meV',
                        'Transverse mode; light is absorbed here',
                    ),
                    item(
                        'Highest longitudinal mode',
                        max(max(v) for v in ir['LO_meV']),
                        'meV',
                        'Lies above the transverse one because the wave carries an electric field',
                    ),
                ]
        sy = at.get_chemical_symbols()
        out.append(
            {
                'id': 'dfpt',
                'title': 'Response to electric fields',
                'items': I,
                'table': {
                    'cols': ['Atom', 'Born charge (average)', 'xx', 'yy', 'zz'],
                    'rows': [
                        _row(
                            f'{e} {i + 1}',
                            *[round(float(v), 3) for v in (np.trace(z) / 3, z[0, 0], z[1, 1], z[2, 2])],
                        )
                        for i, (e, z) in enumerate(zip(sy, np.array(d['born'])))
                    ],
                },
                'note': 'The Born charge says how much dipole appears when an atom moves. Values far from the usual ionic charge mean electrons flow along with the atom.',
            }
        )
    x = r.get('wannier')
    if x:
        F = x['functions']
        I = [
            item('Orbitals', x['num_wann'], 'per cell'),
            item(
                'Average spread',
                np.mean([f['spread'] for f in F]),
                'A^2',
                'Size of an orbital squared. 1 to 3 is a bond; larger means less localised',
            ),
        ]
        if x.get('path_error_meV'):
            I.append(
                item(
                    'Interpolated bands, typical error',
                    x['path_error_meV']['rms'],
                    'meV',
                    f'Against the direct calculation along the path, up to 1 eV above the gap; largest {x["path_error_meV"]["max"]:.0f} meV',
                )
            )
        out.append(
            {
                'id': 'wannier',
                'title': 'Wannier functions',
                'items': I,
                'table': {
                    'cols': ['Orbital', 'Where it sits', 'Spread (A^2)'],
                    'rows': [_row(i + 1, f['text'], round(f['spread'], 3)) for i, f in enumerate(F)],
                },
                'note': 'The tight-binding model is in wannier_hr.dat (Files): it can be read by WannierTools, WannierBerri, PythTB and EPW.',
            }
        )
    return out


def _aniso(e):
    d = np.linalg.eigvalsh((e + e.T) / 2)
    return '' if d[-1] - d[0] < 0.01 * d[-1] else f'. By direction: {" / ".join(f"{x:.2f}" for x in d)}'


def trust(job, r, st, extra, add):
    t = r.get('tddft') or {}
    o = job['params'].get('options') or {}
    n = r.get('nelectrons')
    K = t.get('kernels') or {}
    if K and n:
        k = 'ALDA' if 'ALDA' in K else next(iter(K))
        f = float(
            np.mean([v['f_sum'] for v in K[k].values() if isinstance(v, dict) and v.get('f_sum')] or [0])
        )
        if f:
            add(
                'ok' if 0.75 < f / n < 1.25 else 'warn',
                'Electrons counted by the spectrum (f-sum rule)',
                f'{f:.1f} of {n:g}.'
                + (
                    ' Some of the strength lies above the energy range or needs more empty bands.'
                    if f / n <= 0.75
                    else (
                        ' The gap shift moves transitions up without weakening them, which adds strength. Positions are not affected.'
                        if t.get('scissor')
                        else ' The PAW projectors overshoot at high energy; the low-energy part is not affected.'
                    )
                    if f / n >= 1.25
                    else ''
                ),
            )
        if 'ALDA' in K and 'RPA' in K:
            q = [np.mean([v['f_sum'] for v in K[x].values() if isinstance(v, dict)]) for x in ('RPA', 'ALDA')]
            d = abs(q[1] / q[0] - 1)
            add(
                'ok' if d < 0.03 else 'warn' if d < 0.1 else 'bad',
                'The kernel keeps the sum rule',
                f'RPA {q[0]:.2f}, ALDA {q[1]:.2f} electrons.'
                + (
                    ''
                    if d < 0.03
                    else ' They should agree. Trust the RPA result more here, or raise the response cutoff.'
                    if d < 0.1
                    else ' They must agree. The local kernel fails here: use the RPA result, or raise the cutoff.'
                ),
            )
    if any(k in K for k in ('LR', 'Bootstrap', 'BSE')) and not t.get('scissor'):
        add(
            'warn',
            'No gap correction',
            'Kernels with electron-hole attraction are made for a corrected gap. With the plain DFT gap the two errors add up and the spectrum lies too low.',
        )
    if 'BSE' in K:
        excitons.trust(job, S.from_dict(job['structure']), extra.get('excitons'), add)
        add(
            'info',
            'Converging the BSE',
            'Positions of excitons change with the k-point grid more slowly than anything else here: 8x8x8 or more for a semiconductor. The bands included set the highest energy that can be trusted.',
        )
    if t.get('ecut') and t['ecut'] < 60 and not o.get('ecut_resp'):
        add(
            'info',
            'Response cutoff lowered to fit in memory',
            f'{t["ecut"]:g} eV instead of 60. Excitation energies hardly change; polarisabilities come out up to 10 % larger, and momenta above {math.sqrt(2 * 510998.95 * t["ecut"]) / 1e3:.1f} keV are left out. Set it by hand under "More options" if you have more memory.',
        )
    if t.get('molecule'):
        L = min(np.linalg.norm(v) for v in job['structure']['cell'])
        add(
            'info',
            'One molecule in a box',
            f'Box {L:.1f} A. In a crystal the neighbours lower the excitation energies by a few tenths of an eV and shift strength to higher energy.',
        )
    if r.get('loss_line'):
        i = o.get('lanczos') or 600
        add('info' if i >= 500 else 'warn', 'Lanczos steps', f'{i}. If the curves wiggle, double the number.')
    d = r.get('dfpt') or {}
    if d.get('born_sum') is not None:
        s = d['born_sum']
        add(
            'ok' if s < 0.1 else 'warn' if s < 0.5 else 'bad',
            'Born charges add up to zero',
            f'Largest leftover {s:.2f} e (removed evenly).'
            + (
                ''
                if s < 0.1
                else ' Use a denser k-point grid; the dielectric constant converges with it too.'
            ),
        )
    if d.get('pressure_GPa') is not None:
        q = abs(d['pressure_GPa'])
        add(
            'ok' if q < 2 else 'warn',
            'Pressure in the cell',
            f'{d["pressure_GPa"]:.1f} GPa.'
            + (
                ''
                if q < 2
                else ' Relax the cell with this functional first: frequencies shift by about 1 % per 2 to 5 GPa.'
            ),
        )
    if d.get('eps_inf') and job['params']['functional'] in ('LDA', 'PBE', 'PBEsol'):
        add(
            'info',
            'Size of the dielectric constant',
            'LDA and PBE gaps are too small, so the electronic dielectric constant comes out 5 to 15 % too large.',
        )
    x = r.get('wannier')
    if x:
        if not job.get('meta', {}).get('plan', {}).get('keep'):  # that one stops early on purpose
            add(
                'ok' if x['converged'] else 'warn',
                'Localisation finished' if x['converged'] else 'Localisation still improving',
                f'{x["cycles"]} cycles; total spread {x["omega"]["total"]:.2f} A^2.',
            )
        if x.get('grid_error_meV') is not None and x['window']['isolated']:
            add(
                'ok' if x['grid_error_meV'] < 1 else 'bad',
                'The model returns the input bands',
                f'{x["grid_error_meV"]:.3f} meV at the grid points, where the interpolation must be exact.',
            )
        e = (x.get('path_error_meV') or {}).get('rms')
        if e is not None:
            add(
                'ok' if e < 30 else 'warn',
                'Bands between grid points',
                f'{e:.0f} meV typical error along the path.'
                + (
                    ''
                    if e < 30
                    else ' It falls quickly with the grid: each step from 4 to 6 to 8 points gains about a factor of 5.'
                ),
            )
        wide = max(f['spread'] for f in x['functions'])
        if wide > 8:
            add(
                'warn',
                'A very wide orbital',
                f'Spread {wide:.1f} A^2. The bands chosen are probably tangled with others: change the window or the number of orbitals.',
            )


def tables(job, r, extra, row, T):
    m = extra.get('molecule')
    if m:
        for k, v in m['kernels'].items():
            T[f'molecule_{k}'] = '\n'.join(
                ['energy_eV,cross_section_Mb,strength_per_eV,strength_x,strength_y,strength_z']
                + [row(*x) for x in zip(m['w'], v['sigma_Mb'], v['strength'], *[v['axes'][a] for a in 'xyz'])]
            )
            T[f'excitations_{k}'] = '\n'.join(
                ['energy_eV,oscillator_strength,axis'] + [row(p['E'], p['f'], p['axis']) for p in v['peaks']]
            )
    t = r.get('tddft') or {}
    if not t.get('molecule'):
        for k, v in (t.get('kernels') or {}).items():
            for a in 'xyz':
                if a in v:
                    T[f'response_{k}_{a}'] = '\n'.join(
                        ['energy_eV,eps1,eps2,loss_function']
                        + [
                            row(*x)
                            for x in zip(v.get('w') or t['w'], v[a]['eps1'], v[a]['eps2'], v[a]['elf'])
                        ]
                    )
    if extra.get('excitons'):
        T['excitons'] = '\n'.join(
            [
                'energy_eV,binding_eV,pairs_of_equal_energy,oscillator_strength,radius_A,k1,k2,k3,filled_band_below_highest,empty_band_above_lowest'
            ]
            + [
                row(*[q[k] for k in ('E', 'binding', 'count', 'f', 'radius')], *q['k'], -q['from'], q['to'])
                for q in extra['excitons']
            ]
        )
    q = extra.get('momentum')
    if q:
        T['loss_momentum'] = '\n'.join(
            [row('energy_eV', *[f'q={x * HBARC / 1000:.3f}_keV' for x in q['q']])]
            + [row(w, *v) for w, v in zip(q['w'], np.array(q['W']).T)]
        )
    if r.get('casida'):
        T['excited_states'] = '\n'.join(
            ['energy_eV,oscillator_strength,character']
            + [row(s['E'], s['f'], s['text'].replace(',', ';')) for s in r['casida']]
        )
    for x in r.get('loss_line') or []:
        T[f'loss_{x["kernel"]}_q{x["q_invA"]:g}'] = '\n'.join(
            ['energy_eV,loss_function,eps1,eps2']
            + [row(*v) for v in zip(x['w'], x['elf'], x['eps1'], x['eps2'])]
        )
    I = extra.get('infrared')
    if I:
        T['infrared'] = '\n'.join(
            ['energy_eV,' + ','.join(f'eps1_{a},eps2_{a},loss_{a}' for a in 'xyz')]
            + [
                row(*v)
                for v in zip(I['w'], *[I['directions'][a][k] for a in 'xyz' for k in ('eps1', 'eps2', 'elf')])
            ]
        )
        T['vibrations_at_gamma'] = '\n'.join(
            ['energy_meV,wavenumber_per_cm,infrared_strength_e2_per_amu']
            + [row(v['meV'], v['cm'], v['strength']) for v in I['modes']]
        )
    if (r.get('dfpt') or {}).get('born'):
        T['born_charges'] = '\n'.join(
            ['atom,xx,xy,xz,yx,yy,yz,zx,zy,zz']
            + [row(a[0], *np.array(z).ravel()) for a, z in zip(job['structure']['atoms'], r['dfpt']['born'])]
        )
    x = r.get('wannier')
    if x:
        T['wannier_functions'] = '\n'.join(
            ['number,x_A,y_A,z_A,spread_A2,place']
            + [
                row(i + 1, *f['centre'], f['spread'], f['text'].replace(',', ';'))
                for i, f in enumerate(x['functions'])
            ]
        )
        b = x.get('bands')
        if b:
            T['wannier_bands'] = '\n'.join(
                [row('distance_per_A', *[f'band{i + 1}_eV' for i in range(len(b['e'][0]))])]
                + [row(a, *e) for a, e in zip(b['x'], b['e'])]
            )


def saved(folder):
    """The results of a run with the pieces kept in separate files."""
    return read_json(os.path.join(folder, 'results.json'), {}) or {}
