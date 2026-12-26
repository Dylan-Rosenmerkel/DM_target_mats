"""Rate Lab: from a Lagrangian to dark-matter event rates in a crystal.

Electron channel. For every interaction that couples to the electron *density* the material enters through one function, the energy-loss
function W(q, w) = Im[-1/eps(q, w)] (Hochberg et al., PRL 127, 151802 (2021); Knapen, Kozaczuk, Lin, PRD 104, 015031 (2021)):

    dR/dw = rho_x s_e / (m_x rho_T mu^2 8 pi^2 alpha)  int dq q^3 |F(q)|^2 W(q, w) eta(v_min),   v_min = (w + delta)/q + q/2m_x

s_e is the free-electron cross section at q0 = alpha m_e and F = F(q)/F(q0). The Lagrangian fixes both. Same formula and constants as
src/dmtargets/rates.py and research/ldm_models/ldm/core.py; tests/test_dm.py compares all three.

Phonon channel. One phonon from a scalar that couples to nucleons (Griffin et al., PRD 98, 115034 (2018); Trickle et al., JHEP 03 (2020) 036):

    S(q, w) = (pi/V) sum_n (1/w_n) |sum_j A_j e^{-W_j} (q.e_nj) / sqrt(m_j)|^2 delta(w - w_n)

averaged over the direction of q."""

import functools
import glob
import json
import math
import os

import numpy as np

from dmtargets import constants as C
from dmtargets.halo import eta as _eta

from . import REPO, dot_response, interactions, migdal
from . import response as X
from .files import read_json

HBARC_A = 1973.269804  # eV A
Q0 = C.q0_ref
E2 = 4 * math.pi * C.alpha
CM2 = C.cm**2
INF = float('inf')
LEAST = 1e-3  # eV: the smallest energy that counts as an event where neither a gap nor the user sets one

# ---------------------------------------------------------------- the Lagrangian menu
MODELS = [
    {
        'id': 'dark_photon',
        'name': 'Dark photon',
        'channel': 'electron',
        'tex': 'L = g_D χ̄γ^μχ A′_μ + ε e A′_μ J^μ_EM − ½ m²_A′ A′²',
        'plain': 'Dark matter carries a dark charge. A new massive photon, slightly mixed with ours, carries the force to electrons.',
        'params': [
            {'id': 'eps', 'name': 'Kinetic mixing ε', 'default': 1e-8, 'log': True},
            {'id': 'alpha_D', 'name': 'Dark coupling α_D = g_D²/4π', 'default': 0.5},
            {'id': 'm_med', 'name': 'Mediator mass (eV)', 'default': 3e6, 'log': True},
        ],
        'sigma': 'σ̄_e = 16π α α_D ε² μ² / (α² m_e² + m²_A′)²',
        'screened': 'The mixed photon is screened by the crystal exactly like light: W(q, ω) contains it.',
    },
    {
        'id': 'scalar',
        'name': 'Scalar coupled to electrons',
        'channel': 'electron',
        'tex': 'L = g_χ φ χ̄χ + g_e φ ēe − ½ m²_φ φ²',
        'plain': 'A new scalar particle carries the force. Slow electrons feel it through their density, like an electric potential.',
        'params': [
            {'id': 'g_chi', 'name': 'Dark coupling g_χ', 'default': 1.0},
            {'id': 'g_e', 'name': 'Electron coupling g_e', 'default': 1e-9, 'log': True},
            {'id': 'm_med', 'name': 'Mediator mass (eV)', 'default': 3e6, 'log': True},
        ],
        'sigma': 'σ̄_e = g_χ² g_e² μ² / π (α² m_e² + m²_φ)²',
        'screened': 'The electrons rearrange and screen the scalar just as they screen a charge.',
    },
    {
        'id': 'millicharge',
        'name': 'Millicharged particle',
        'channel': 'electron',
        'tex': 'L = Q e χ̄γ^μχ A_μ',
        'plain': 'Dark matter itself carries a tiny electric charge Q. The force is ordinary electromagnetism, with infinite range.',
        'params': [{'id': 'Q', 'name': 'Charge Q (units of e)', 'default': 1e-10, 'log': True}],
        'sigma': 'σ̄_e = 16π α² Q² μ² / (α m_e)⁴',
        'screened': 'Fully included. Note that halo millicharges can also be slowed by the atmosphere and rock, or accelerated by magnetic fields; that is not included.',
    },
    {
        'id': 'edm',
        'name': 'Electric dipole moment',
        'channel': 'electron',
        'tex': 'L = −(i/2) d χ̄σ^{μν}γ⁵χ F_{μν}',
        'plain': 'Dark matter is neutral but has a small electric dipole, which feels the electric field of the electrons.',
        'params': [{'id': 'd', 'name': 'Dipole d (e cm)', 'default': 1e-20, 'log': True}],
        'sigma': 'σ̄_e = 4 d² μ² / (α m_e²)   (d in units of 1/eV)',
        'screened': 'Couples to the electric field only, so the loss function is the exact response.',
    },
    {
        'id': 'inelastic',
        'name': 'Inelastic dark matter',
        'channel': 'electron',
        'tex': 'L = g_D χ̄₂γ^μχ₁ A′_μ + h.c. + ε e A′_μ J^μ_EM,   δ = m₂ − m₁',
        'plain': 'Scattering turns the dark matter into a slightly heavier (δ > 0) or lighter (δ < 0) partner. Lighter partners release extra energy.',
        'params': [
            {'id': 'eps', 'name': 'Kinetic mixing ε', 'default': 1e-8, 'log': True},
            {'id': 'alpha_D', 'name': 'Dark coupling α_D', 'default': 0.5},
            {'id': 'm_med', 'name': 'Mediator mass (eV)', 'default': 3e6, 'log': True},
            {'id': 'delta', 'name': 'Mass splitting δ (eV)', 'default': -2.0},
        ],
        'sigma': 'σ̄_e as for the dark photon (evaluated without the splitting)',
        'screened': 'As for the dark photon.',
    },
    {
        'id': 'absorb_vector',
        'name': 'Dark-photon absorption',
        'channel': 'absorption',
        'tex': 'L = κ e A′_μ J^μ_EM − ½ m² A′²',
        'plain': 'The dark photon itself is the dark matter. The crystal swallows it whole and its mass becomes an electronic excitation.',
        'params': [{'id': 'kappa', 'name': 'Mixing κ', 'default': 1e-15, 'log': True}],
        'sigma': 'R = (ρ_χ/ρ_T) κ² W(q→0, ω = m)',
        'screened': 'W is the in-medium absorption strength.',
    },
    {
        'id': 'absorb_alp',
        'name': 'Axion-like particle absorption',
        'channel': 'absorption',
        'tex': 'L = (g_ae / 2 m_e) ∂_μ a ēγ^μγ⁵e',
        'plain': 'An axion-like particle is absorbed by an electron (the axioelectric effect).',
        'params': [{'id': 'gae', 'name': 'Coupling g_ae', 'default': 1e-13, 'log': True}],
        'sigma': 'R = (ρ_χ/ρ_T) (3 m_a² / 4 m_e² e²) g_ae² Im ε(ω = m_a)',
        'screened': 'Not screened: uses Im ε instead of W.',
    },
    {
        'id': 'nucleon',
        'name': 'Scalar coupled to nucleons (phonons)',
        'channel': 'phonon',
        'tex': 'L = g_χ φ χ̄χ + g_n φ n̄n',
        'plain': 'The force acts on the nuclei. Light dark matter cannot knock one out, but it can make the whole crystal vibrate by one phonon.',
        'params': [
            {'id': 'sigma_n', 'name': 'Nucleon cross section σ̄_n (cm²)', 'default': 1e-42, 'log': True},
            {'id': 'm_med', 'name': 'Mediator mass (eV)', 'default': 1e9, 'log': True},
        ],
        'sigma': 'σ̄_n at q = m_χ v₀; needs a finished phonon run',
        'screened': 'Nuclear couplings are not screened by electrons in this model.',
    },
    {
        'id': 'migdal',
        'name': 'Scalar coupled to nucleons (Migdal effect)',
        'channel': 'migdal',
        'tex': 'L = g_χ φ χ̄χ + g_n φ n̄n',
        'plain': 'The force acts on the nuclei. The nucleus that is struck jerks its electric field through the electrons and shakes some of them loose, which a detector can see even when the recoil itself is hidden.',
        'params': [
            {'id': 'sigma_n', 'name': 'Nucleon cross section σ̄_n (cm²)', 'default': 1e-38, 'log': True},
            {'id': 'm_med', 'name': 'Mediator mass (eV)', 'default': 1e9, 'log': True},
        ],
        'sigma': 'σ̄_n at q = m_χ v₀, the same for protons and neutrons',
        'screened': 'The force on the nucleus is not screened. The field that shakes the electrons is: they rearrange around the moving ion.',
    },
]
EXCLUDED = 'Magnetic dipole, anapole and pseudoscalar scattering are left out on purpose: they couple to electron currents and spins, which the loss function does not contain. A number from the formulas here would look fine and be wrong.'


def mu(m, M=C.m_e):
    return m * M / (m + M)


def models():
    """The menu, followed by the interactions that the user wrote."""
    return MODELS + interactions.models()


def form(model, p, m=None):
    """|F(q)| relative to q0 for a model. m: mass of the dark matter, for formulas of the user that contain it."""
    if isinstance(model, dict):
        V = interactions.strength(model, p)
        return lambda q: np.abs(V(q, m) / V(Q0, m))
    if model in ('millicharge',):
        return lambda q: (Q0 / q) ** 2
    if model == 'edm':
        return lambda q: Q0 / q
    M = float(p.get('m_med', INF))
    return (lambda q: np.ones_like(q)) if M == INF else (lambda q: (Q0**2 + M**2) / (q**2 + M**2))


def sigma_e(model, p, m):
    """Reference cross section (cm^2) at q0 for the couplings of a model."""
    m = np.asarray(m, float)
    u = mu(m)
    if isinstance(model, dict):
        return u**2 * interactions.strength(model, p)(Q0, m) ** 2 / math.pi / CM2
    a = C.alpha
    if model in ('dark_photon', 'inelastic'):
        s = 16 * math.pi * a * p['alpha_D'] * p['eps'] ** 2 * u**2 / (Q0**2 + p['m_med'] ** 2) ** 2
    elif model == 'scalar':
        s = p['g_chi'] ** 2 * p['g_e'] ** 2 * u**2 / (math.pi * (Q0**2 + p['m_med'] ** 2) ** 2)
    elif model == 'millicharge':
        s = 16 * math.pi * a**2 * p['Q'] ** 2 * u**2 / Q0**4
    elif (
        model == 'edm'
    ):  # V(q) = d.q e/q^2, |V|^2 = 4 pi alpha d^2/q^2 (spin average), sigma = mu^2 |V(q0)|^2 / pi
        d = p['d'] * C.cm * math.sqrt(E2)
        s = (
            d**2 * u**2 * E2 / (math.pi * Q0**2)
        )  # d given in e cm: d[1/eV] = value * e * cm, e = sqrt(4 pi alpha)
    else:
        raise ValueError(model)
    return s / CM2


# ---------------------------------------------------------------- material response
def packages():
    """Full loss-function tables W(q, w) stored in this repository."""
    out = []
    for f in sorted(glob.glob(os.path.join(REPO, 'data', 'dmchain', '*', '*', '*_lq.mrp.h5'))):
        out.append(
            {
                'id': 'pkg:' + os.path.relpath(f, REPO),
                'name': f'{f.split(os.sep)[-3]} ({f.split(os.sep)[-2]})',
                'material': f.split(os.sep)[-3],
            }
        )
    return out


_CACHE = {}


@functools.lru_cache(maxsize=32)  # one entry for each position of a slider
def _estimate(text):
    from . import structures as S

    src = json.loads(text)
    return from_structure(
        S.from_dict(src['structure']),
        float(src['gap']),
        float(src['eps_inf']) if src.get('eps_inf') else None,
        src.get('name', ''),
    )


def load(src):
    """{W(q, w), gap, density, name, w0, elf0, eps2} for a source id: 'pkg:<path>' or 'job:<id>' (optics run) or a dict of model parameters.
    gap: the smallest energy in W. edge, if it is there: the true gap, when W starts higher."""
    if isinstance(src, dict):  # {structure, gap, eps_inf}: the no-DFT estimate
        return _estimate(json.dumps(src, sort_keys=True))
    if src in _CACHE:
        return _CACHE[src]
    if src.startswith('pkg:'):
        from dmtargets.material_response import MaterialResponse

        p = os.path.normpath(os.path.join(REPO, src[4:]))
        if not p.startswith(os.path.join(REPO, 'data', 'dmchain')):
            raise ValueError('not a response package of this repository')
        r = MaterialResponse.load(p)
        w = np.asarray(r.omega_eV)
        fn = r.elf_fn()
        o = {
            'W': fn,
            'gap': float(r.E_gap_eV),
            'density': float(r.density_g_cm3),
            'name': r.material,
            'w0': w,
            'elf0': np.asarray(fn(np.full(len(w), 1.0), w)),
            'eps2': None,
            'quality': 'Full momentum dependence from the project chain (RPA with local fields).',
            'full': True,
        }
        _CACHE[src] = o
        return o
    if src.startswith('job:'):
        from . import runner
        from . import structures as S

        d = runner.folder(src[4:])
        j = read_json(os.path.join(d, 'job.json'))
        r = read_json(os.path.join(d, 'results.json'), {})
        if r.get('migdal'):
            return migdal.source(j, r)
        if (r.get('dfpt') or {}).get('born') and r.get('phonons_ready'):
            return X.polar(j, r, d)
        if (r.get('dots') or {}).get('momentum'):
            return dot_response.source(j, r, estimate, valence(S.from_dict(j['structure'])))
        if ((r.get('tddft') or {}).get('momenta') or {}).get('done'):
            return X.momentum(j, r, d)
        O = X.optics_of(r)
        if not O:
            raise ValueError('this run has no loss function yet')
        at = S.from_dict(j['structure'])
        D = O['directions']
        w = np.array(O['w'])
        elf = np.mean([D[a]['elf'] for a in D], axis=0)
        e2 = np.mean([D[a]['eps2'] for a in D], axis=0)
        g = r.get('gap') or {}
        # light lifts electrons straight up, so the loss function starts at the smallest direct gap: what lies below is line width, not strength.
        # A particle may use the smaller indirect gap; the Penn algorithm knows nothing about those events
        edge = 0.0 if g.get('metal') or not g.get('gap') else g['gap'] + (O.get('scissor') or 0.0)
        gap = edge and max(edge, (g.get('direct_gap') or g['gap']) + (O.get('scissor') or 0.0))
        return dict(
            penn(w, elf, gap),
            edge=edge,
            density=at.get_masses().sum() * 1.66053907 / at.get_volume(),
            name=j['name'],
            eps2=e2,
            warning=cut_off(O),
            quality='Optical loss function of this run, extended to finite momentum with the Penn algorithm. '
            + PENN_NOTE,
            full=False,
        )
    raise ValueError('unknown response')


def cut_off(O):
    """Warning when the loss function stops before the energies where most of the loss sits, else None.

    Causality fixes the total: int dw W / w = pi/2 (1 - 1/eps(0)). A range that covers too little of it gives rates that are too low, because the
    Penn algorithm builds every momentum from the optical loss: silicon cut at 20 eV covers 90 % and loses a fifth of the rate at 10 MeV."""
    from .analysis import optics

    share = [d['kk'] / d['kk_expected'] for d in optics(O)['dirs'].values() if d['kk_expected'] > 0]
    if not share or np.mean(share) > 0.97:
        return None
    return (
        f'The loss function stops at {O["w"][-1]:.0f} eV and covers {100 * max(0, np.mean(share)):.0f} % of what causality requires. '
        'Rates come out too low. Repeat the optics run with more empty bands and a wider energy range (VASP: NBANDS and OMEGAMAX).'
    )


FREE_CARRIERS = (
    'A metal absorbs little energy only while its free electrons are being scattered, by vibrations or impurities. The response used here assumes how often '
    'that happens instead of computing it, so below about 1 eV this reach is no better than that assumption.'
)
PENN_NOTE = 'See "How good is this?" for its measured error.'


def _mermin(q, w, wp, g=0.01):
    """Im[-1/eps] of the uniform electron gas (Lindhard function with Mermin damping), hartree atomic units; wp fixes the density. w > 0.

    The damping g gives the plasmons a width. At low energies it is smaller, a fraction of the energy itself: there an electron gas loses energy
    to pairs of electrons and holes, W = 2 w / q^3 / eps(q, 0)^2, and a fixed damping would hide that."""
    g = np.minimum(g, 0.3 * w)
    kF = (3 * math.pi / 4 * wp**2) ** (1 / 3)
    z = q / (2 * kF)
    chi2 = 1 / (math.pi * kF)

    def lind(u):  # eps(q, w) with u = w / (q vF), complex
        def h(x):
            return (1 - x * x) * np.log((x + 1) / (x - 1))

        return 1 + chi2 / z**2 * (0.5 + (h(z - u) + h(z + u)) / (8 * z))

    e = lind((w + 1j * g) / (q * kF)) - 1
    s = np.where(np.abs(z - 1) < 1e-9, 1e-9, 0) + z
    e0 = chi2 / z**2 * (0.5 + (1 - s * s) * np.log(np.abs((s + 1) / (s - 1))) / (4 * s))
    r = 1j * g / w
    eps = 1 + (1 + r) * e / (1 + r * e / e0)
    return np.maximum((-1 / eps).imag, 0)


def penn(w, elf, gap):
    """Extend an optical loss function to finite momentum with the full Penn algorithm (D. R. Penn, Phys. Rev. B 35, 482 (1987)):

        W(q, w) = int dwp G(wp) W_gas(q, w; wp),    G(wp) = 2 W(0, wp) / (pi wp)

    The crystal is treated as a mixture of uniform electron gases whose weights reproduce the measured or computed optical loss function. It has
    the plasmons and the electron-hole pairs, and obeys the f-sum rule at every q. It knows nothing about the shape of the orbitals: near the gap
    and at large momentum it is an estimate (reference_error)."""
    from scipy.interpolate import RegularGridInterpolator

    w = np.asarray(w, float)
    elf = np.where(w >= gap, np.maximum(elf, 0), 0.0)
    Ha, a0 = 27.211386, 0.529177
    top = float(w[-1])
    x = np.unique(
        np.concatenate([np.geomspace(max(0.3, 0.5 * gap), top, 160), np.linspace(1, min(60, top), 140)])
    )
    G = 2 * np.interp(x, w, elf) / (math.pi * x)
    dx = np.gradient(x)
    if gap > 0:
        Q = np.geomspace(0.02, 25, 64)
        O = np.unique(np.concatenate([gap + np.geomspace(0.02, max(1.0, top - gap), 110), [gap, gap + 0.01]]))
    else:  # a metal takes up any energy, so light dark matter with a small momentum counts as well
        Q = np.geomspace(2e-4, 25, 110)
        O = np.concatenate([[0.0], np.geomspace(1e-3, top, 140)])
    T = np.zeros((len(Q), len(O)))
    keep, some = G * dx > 0, O > 0  # nothing is lost at zero energy
    for i, qi in enumerate(Q):  # q in 1/A
        T[i, some] = (_mermin(qi * a0, O[some, None] / Ha, x[keep][None] / Ha) * (G * dx)[keep][None]).sum(1)
    ip = RegularGridInterpolator((np.log(Q), O), T, bounds_error=False, fill_value=0.0)
    small = float(np.log(Q[0]))

    def W(q, om):
        q, om = np.broadcast_arrays(np.asarray(q, float), np.asarray(om, float))
        l = np.log(np.maximum(q, 1e-30) / HBARC_A)
        return np.where(om >= gap, ip(np.stack([np.maximum(l, small), om], -1)), 0.0)

    return {'W': W, 'gap': float(gap), 'w0': w, 'elf0': elf}


def estimate(gap, density, electrons_per_cell=None, volume=None, eps_inf=None, name='estimate', **_):
    """No DFT at all: one oscillator fixed by the electron density (plasma frequency) and the refractive index. eps_inf defaults to Moss' rule
    n^4 Eg = 95 eV. Without a gap the electrons are free. A first guess for ranking, nothing more."""
    n = electrons_per_cell / volume
    wp2 = 4 * math.pi * 14.3996448 * 7.61996424 * n
    e8 = INF if gap <= 0 else eps_inf or max(1.5, math.sqrt(95.0 / max(gap, 0.05)))
    wg2 = wp2 / (e8 - 1)
    w = np.concatenate([np.linspace(1e-3, 1, 200), np.linspace(1.01, 4 * math.sqrt(wp2), 2500)])
    wl = math.sqrt(wg2 + wp2)
    g = (0.25 if gap > 0 else 0.1) * wl  # width of the plasmon
    eps = 1 + wp2 / (wg2 - w**2 - 1j * g * w)
    ed = np.where(w > gap, np.sqrt(np.maximum(1 - (gap / w) ** 2, 0)), 0.0)
    elf = (-1 / eps).imag * ed
    return dict(
        penn(w, elf, gap),
        density=density,
        name=name,
        eps2=eps.imag * ed,
        quality='Model from the gap, the density and the refractive index only (one oscillator).',
        full=False,
        eps_inf=e8,
        wp=math.sqrt(wp2),
    )


# ---------------------------------------------------------------- rates with electrons
def spectrum(r, m, F, sigma=1.0, delta=0.0, w=None, nq=360, f=1.0):
    """dR/dw in events/(kg year eV) at the energies w for dark-matter mass m (eV)."""
    vm = C.vE + C.vesc
    top = 0.5 * m * vm**2 - delta
    if w is None and r.get('grid') is not None:  # sharp phonon lines: use the energies they were computed on
        w = r['grid'][(r['grid'] >= r['gap']) & (r['grid'] <= top)]
    if w is None:
        w = np.linspace(r['gap'], max(r['gap'] * 1.0001, min(top, r['w0'][-1])), 260)
    out = np.zeros(len(w))
    pref = (
        f
        * C.rho_chi
        * sigma
        * CM2
        / (m * r['density'] * C.gram / C.cm**3 * mu(m) ** 2 * 8 * math.pi**2 * C.alpha)
    )
    ok = (w > 0) & (w < top) & (w >= r['gap'])
    if not ok.any():
        return w, out
    e = w[ok] + delta
    a = m * vm
    s = np.sqrt(np.maximum(a * a - 2 * m * e, 0))
    hi = a + s
    lo = np.maximum(np.where(e > 0, a - s, s - a), 1e-3)
    t = np.linspace(0, 1, nq)
    lq = np.log(lo)[:, None] + t[None] * np.log(hi / lo)[:, None]
    q = np.exp(lq)
    ww = w[ok][:, None]
    I = (
        q**4
        * F(q) ** 2
        * r['W'](q, np.broadcast_to(ww, q.shape))
        * _eta(np.abs((ww + delta) / q + q / (2 * m)).ravel()).reshape(q.shape)
    )
    out[ok] = pref * np.trapezoid(I, lq, axis=1) * C.kg * C.year
    return w, out


def rate(r, m, F, sigma=1.0, delta=0.0, emin=None):
    """Total rate above emin (default: the gap), events/(kg year)."""
    lo = max(r['gap'], emin or 0.0)
    top = min(0.5 * m * (C.vE + C.vesc) ** 2 - delta, r['w0'][-1])
    if top <= max(lo, LEAST):
        return 0.0
    x = np.geomspace(max(lo, LEAST), top, 180)
    if r.get('grid') is not None:
        x = np.concatenate([[lo], r['grid'][(r['grid'] > lo) & (r['grid'] < top)], [top]])
    w, d = spectrum(r, m, F, sigma, delta, x)
    return float(np.trapezoid(d, w))


def sigma_n(model, p, m):
    """Cross section of one proton or neutron (cm^2) at q0 = m v0."""
    if not model.get('own'):
        return np.full(np.shape(m), p['sigma_n'])
    m = np.asarray(m, float)
    return (
        mu(m, interactions.CONSTANTS['m_n'][0]) ** 2
        * interactions.strength(model, p)(m * C.v0, m) ** 2
        / math.pi
        / CM2
    )


def carrier(model, p, m):
    """What migdal.falloff() needs: the mass of the carrier, or the potential itself."""
    if not model.get('own'):
        return p.get('m_med', INF)
    V = interactions.strength(model, p)
    return lambda q: V(q, m)


def pairs(w, gap, eeh=None):
    """Number of electron-hole pairs for a deposit w: 1 + floor((w - gap)/eeh); eeh defaults to 3 x gap (Si: 3.6-3.8 eV) and must be given
    for a material without a gap."""
    return np.where(w >= gap, 1 + np.floor((w - gap) / (eeh or 3 * gap)), 0).astype(int)


def absorption(r, m, model, coupling=1.0):
    """Events/(kg year) for absorbed dark matter of mass m (eV, array)."""
    from dmtargets import rates as R

    m = np.asarray(m, float)
    if model == 'absorb_vector':
        return (
            R.absorption_rate_per_kappa2(
                np.interp(m, r['w0'], r['elf0'], left=0, right=0) * (m >= r['gap']), r['density']
            )
            * coupling**2
        )
    if r.get('eps2') is None:
        raise ValueError('This response has no Im eps stored. Use an optics run, or the estimate.')
    if model == 'unscreened':
        return (
            R.absorption_rate_per_kappa2(
                np.interp(m, r['w0'], r['eps2'], left=0, right=0) * (m >= r['gap']), r['density']
            )
            * coupling**2
        )
    return (
        R.alp_rate_per_gaee2(
            np.interp(m, r['w0'], r['eps2'], left=0, right=0) * (m >= r['gap']), m, r['density']
        )
        * coupling**2
    )


# ---------------------------------------------------------------- one-phonon rate from a DFT phonon calculation
def phonon_modes(folder, qs, dirs):
    """Frequencies (eV) and |sum_j A_j q.e_j / sqrt(m_j)|^2 (natural units) at q = |q| * direction, for all |q| (eV) and directions."""
    from .analysis import vibrations

    with vibrations(folder) as ph:
        return _phonon_modes(ph, qs, dirs)


def _phonon_modes(ph, qs, dirs):
    u = ph.unitcell
    A = np.array(u.masses)
    mj = A * 931.49410242e6
    qc = (qs[:, None, None] * dirs[None]).reshape(-1, 3)
    red = (qc / HBARC_A) @ np.array(u.cell).T / (2 * math.pi)
    ph.run_qpoints(red, with_eigenvectors=True)
    d = (
        ph.get_qpoints_dict()
        if hasattr(ph, 'get_qpoints_dict')
        else {'frequencies': ph.qpoints.frequencies, 'eigenvectors': ph.qpoints.eigenvectors}
    )
    f = np.array(d['frequencies']) * 4.135667696e-3
    ev = np.array(d['eigenvectors'])
    nat = len(A)
    e = ev.reshape(
        len(qc), nat, 3, 3 * nat
    )  # phonopy's phases use the true atomic positions, so q must not be folded back and no extra e^{iq.r} is needed
    amp = np.einsum(
        'kj,kja,kjan->kn',
        np.broadcast_to(A / np.sqrt(mj), (len(qc), nat)),
        qc[:, None, :] * np.ones((1, nat, 1)),
        e,
    )
    W = f.reshape(len(qs), len(dirs), -1)
    S = (np.abs(amp) ** 2).reshape(W.shape)
    return W, S, u


def _sphere(n=26):
    k = np.arange(n) + 0.5
    ph, th = np.arccos(1 - 2 * k / n), math.pi * (1 + 5**0.5) * k
    return np.stack([np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)], 1)


def phonon_rate(folder, masses, sigma_n=1.0, m_med=INF, emin=1e-3, nq=48, ndir=20, bins=None):
    """Single-phonon rate for a scalar coupled to nucleons, events/(kg year) for each mass (eV), and the spectrum for the last mass.

    R = (rho_x / m_x rho_T) (pi s_n / mu_n^2) int d^3q/(2 pi)^3 |F|^2 (pi/V) sum_n S_n(q) / w_n  eta(v_min)/(2 q),   F(q0) = 1 at q0 = m_x v0.
    Debye-Waller factors are set to 1 and the phonon picture holds for q below about sqrt(2 M w), so masses above ~1 MeV are not computed."""
    mn = 938.918e6
    vm = C.vE + C.vesc
    out = []
    D = _sphere(ndir)
    last = None
    for m in masses:
        if m > 1.0e6:
            out.append(None)
            continue
        q = np.geomspace(max(1e-2, emin / vm * 0.98), 2 * m * vm, nq)
        if q[-1] <= q[0]:
            out.append(0.0)
            continue
        w, s, u = phonon_modes(folder, q, D)
        V = abs(np.linalg.det(np.array(u.cell))) / HBARC_A**3
        rT = np.array(u.masses).sum() * C.gram * 1.66053907e-24 / (V * HBARC_A**3 * 1e-24) / C.cm**3
        q0 = m * C.v0
        F2 = migdal.falloff(q, q0, m_med)
        ok = w > emin
        vmin = np.where(ok, w, 1.0) / q[:, None, None] + q[:, None, None] / (2 * m)
        G = np.where(ok, s / np.where(ok, w, 1.0) * _eta(vmin.ravel()).reshape(vmin.shape), 0.0) / (
            2 * q[:, None, None]
        )
        pref = C.rho_chi / (m * rT) * math.pi * sigma_n * CM2 / mu(m, mn) ** 2 * math.pi / V * C.kg * C.year
        I = 4 * math.pi / (2 * math.pi) ** 3 * q**2 * F2 * G.sum(2).mean(1)
        out.append(float(pref * np.trapezoid(I * q, np.log(q))))
        last = (w, G, q, F2, pref)
    spec = None
    if last is not None:
        w, G, q, F2, pref = last
        b = bins if bins is not None else np.linspace(0, w.max() * 1.05, 70)
        wt = np.gradient(np.log(q)) * q**3 * F2 * 4 * math.pi / (2 * math.pi) ** 3
        H, _ = np.histogram(w.ravel(), bins=b, weights=(G * wt[:, None, None] / len(D)).ravel())
        spec = {'e_meV': (500 * (b[1:] + b[:-1])).tolist(), 'dR': (pref * H / np.diff(b) / 1000).tolist()}
    return out, spec


# ---------------------------------------------------------------- what the interface asks for
def run(req):
    """One Rate Lab request -> spectra, rates against mass and reach."""
    mid = next((x for x in models() if x['id'] == req['model']), None)
    if mid is None:
        raise ValueError('This interaction does not exist any more.')
    law = mid if mid.get('own') else mid['id']
    p = {x['id']: float(x['default']) for x in mid['params']}
    p.update({k: float(v) for k, v in (req.get('params') or {}).items() if v not in (None, '')})
    expo = float(req.get('exposure', 1.0))
    nev = float(req.get('events', 3.0))
    out = {'model': req['model'], 'exposure': expo, 'events': nev}
    if mid['channel'] == 'phonon':
        from .runner import folder

        if not str(req.get('source')).startswith('job:'):
            raise ValueError(
                'This model needs phonons. Run "Phonons" for the material and choose that run as the source.'
            )
        d = folder(req['source'][4:])
        if not os.path.exists(os.path.join(d, 'phonopy.yaml')):
            raise ValueError('This run has no phonons. Choose a finished phonon run.')
        m = np.geomspace(3e3, 1e6, 16)
        emin = float(req.get('emin') or 1e-3)

        def one(x, sigma):
            return phonon_rate(d, [x], sigma, carrier(mid, p, x), emin)

        unit = [one(x, 1.0)[0][0] for x in m]
        ms = min(float(req.get('mass', 1e5)), 1e6)
        _, sp = one(ms, float(sigma_n(mid, p, ms)))
        out.update(
            masses=m.tolist(),
            rate=[u * float(s) for u, s in zip(unit, sigma_n(mid, p, m))],
            reach=[nev / (u * expo) if u else None for u in unit],
            reach_label='σ̄_n (cm²)',
            spectrum=sp,
            quality='Phonons from your finite-displacement run; one-phonon rate averaged over directions.',
        )
        return out
    r = load(req['source'])
    out.update(
        gap=r['gap'],
        density=r['density'],
        name=r['name'],
        quality=r['quality'],
        full=bool(r.get('full')),
        warning=r.get('warning'),
    )
    if mid['channel'] == 'migdal':
        return shaken(r, mid, p, req, out)
    if r.get('migdal'):
        raise ValueError(
            'This run holds the Migdal effect only. For dark matter that couples to electrons choose a loss function.'
        )
    if mid['channel'] == 'absorption':
        if r['gap'] <= 0:
            out['warning'] = FREE_CARRIERS
        least = max(r['gap'], 0.02, float(req.get('emin') or 0))
        if least >= r['w0'][-1]:
            raise ValueError(
                f'The loss function ends at {r["w0"][-1]:.0f} eV, below the lowest energy counted.'
            )
        m = np.geomspace(least, r['w0'][-1], 260)
        if mid.get('own'):  # the strength may depend on the energy; the reach is that of a constant one
            u = absorption(r, m, 'unscreened' if mid['bare'] else 'absorb_vector', 1.0)
            R = u * interactions.strength(mid, p)(m, m) ** 2
        else:
            R, u = (absorption(r, m, law, k) for k in (p.get('kappa', p.get('gae', 1.0)), 1.0))
        with np.errstate(divide='ignore'):
            out.update(
                masses=m.tolist(),
                rate=R.tolist(),
                reach=[float(x) if np.isfinite(x) else None for x in np.sqrt(nev / (u * expo))],
                reach_label={'absorb_vector': 'κ', 'absorb_alp': 'g_ae'}.get(
                    law if isinstance(law, str) else '', 'k'
                ),
            )
        return out

    def shape(m):
        return form(law, p, m)

    de = p.get('delta', 0.0) if law == 'inelastic' else 0.0
    emin = float(req.get('emin') or 0) or None
    ms = float(req.get('mass', 1e7))
    edge = r.get('edge', r['gap'])
    lo = 2 * max(edge + de, (emin or 0) + de, LEAST) / (C.vE + C.vesc) ** 2 * 1.02
    M = np.geomspace(max(lo, 1e3), max(10 * lo, 1e6 if r.get('phonon') else 1e9), 34)
    if r.get('phonon'):
        ms = min(ms, 1e6)
    u = np.array([rate(r, m, shape(m), 1.0, de, emin) for m in M])
    s = sigma_e(law, p, M)
    F, at_mass = shape(ms), float(sigma_e(law, p, ms))
    w, d = spectrum(r, ms, F, at_mass, de)
    eeh = req.get('eeh')
    out.update(
        masses=M.tolist(),
        sigma=s.tolist(),
        rate=(u * s).tolist(),
        reach=[float(nev / (x * expo)) if x > 0 else None for x in u],
        reach_label='σ̄_e (cm²)',
        mass=ms,
        sigma_at_mass=at_mass,
        rate_at_mass=rate(r, ms, F, at_mass, de, emin),
        m_min=lo / 1.02,
        edge=edge,
        spectrum={'w': w.tolist(), 'dR': d.tolist()},
    )
    if r.get(
        'qmax_eV'
    ):  # how much of the rate comes from the edge of the stored momenta: if a lot, more lies beyond it
        inner = dict(r, W=lambda q, e: np.where(q < 0.8 * r['qmax_eV'], r['W'](q, e), 0.0))
        a, b = rate(r, ms, F, 1.0, de, emin), rate(inner, ms, F, 1.0, de, emin)
        out['edge_share'] = 1 - b / a if a > 0 else 0.0
    if r.get(
        'complete'
    ):  # how much of the rate comes from the levels that a run of a dot computed, and not from the model above them
        inner = dict(r, W=lambda q, e: np.where(e < r['complete'], r['W'](q, e), 0.0))
        whole = rate(r, ms, F, 1.0, de, emin)
        out['computed_share'] = rate(inner, ms, F, 1.0, de, emin) / whole if whole > 0 else 1.0
    if r.get('phonon'):
        return out
    if r['gap'] > 0 or eeh:
        n = pairs(w, edge, float(eeh) if eeh else None)
        dw = np.where(w >= (emin or 0), np.gradient(w), 0.0)
        out['pairs'] = [{'n': int(k), 'rate': float((d * dw)[n == k].sum())} for k in range(1, 8)]
    if r.get('zone') and req.get('direction'):
        out['daily'] = daily(r, shape, de, ms, M, u, req, emin)
    return out


def shaken(r, model, p, req, out):
    """The rate through the Migdal effect. req: as for run(); out: what run() knows so far."""
    if not r.get('migdal'):
        raise ValueError(
            'This model needs the run "Migdal effect" of the material. A loss function does not say how strongly the electrons feel the moving nucleus.'
        )
    emin = float(req.get('emin') or 0) or None
    lo = 2 * max(r['gap'], emin or 0) / (C.vE + C.vesc) ** 2
    M = np.geomspace(1.02 * lo, max(10 * lo, 1e9), 34)
    unit = np.array([migdal.rate(r, m, carrier(model, p, m), 1.0, emin) for m in M])
    ms = max(float(req.get('mass', 1e8)), M[0])
    sig, med = float(sigma_n(model, p, ms)), carrier(model, p, ms)
    w, d = migdal.spectrum(r, ms, med, sig)
    seen = w >= max(r['gap'], emin or 0)
    w, d = w[seen], d[seen]
    dw = w[1] - w[0]
    n = pairs(w, r['gap'], float(req['eeh']) if req.get('eeh') else None)
    out.update(
        masses=M.tolist(),
        rate=(unit * sigma_n(model, p, M)).tolist(),
        reach=[float(out['events'] / (x * out['exposure'])) if x > 0 else None for x in unit],
        reach_label='σ̄_n (cm²)',
        mass=ms,
        rate_at_mass=float(d.sum() * dw),
        m_min=lo,
        spectrum={'w': w.tolist(), 'dR': d.tolist()},
        pairs=[{'n': k, 'rate': float((d * dw)[n == k].sum())} for k in range(1, 8)],
        published=migdal.rate(r, ms, med, sig, emin, 'usual'),
    )
    return out


def daily(r, shape, delta, mass, masses, unit, req, emin):
    """How the rate changes as the Earth turns the crystal through the dark-matter wind: the curve at one mass and its size against mass.
    shape: the form factor F(q) for a mass."""
    axis = [float(x) for x in req.get('axis') or (0, 0, 1)]
    if not any(axis):
        raise ValueError('The crystal axis needs at least one number that is not zero.')
    t, y, _ = X.modulation(r, mass, shape(mass), delta, axis=axis, emin=emin)
    pick = [i for i in np.linspace(0, len(masses) - 1, 12).astype(int) if unit[i] > 0]
    A = []
    for i in pick:
        q = X.modulation(
            r, masses[i], shape(masses[i]), delta, hours=np.arange(0, 24, 3), axis=axis, emin=emin, nw=50
        )[1]
        A.append([float(masses[i]), float((q.max() - q.min()) / 2)])
    size = float((y.max() - y.min()) / 2)
    rms = float(np.sqrt(np.mean((y / y.mean() - 1) ** 2)))
    return {
        'hours': [*map(float, t), 24.0],
        'relative': [*y.tolist(), float(y[0])],
        'size': size,
        'events_3sigma': float(9 / rms**2)
        if rms > 1e-4
        else None,  # a known curve is seen at 3 sigma once N rms^2 = 9
        'against_mass': A,
        'axis': axis,
    }


VAL = {
    **dict.fromkeys(['H', 'Li', 'Na', 'K', 'Rb', 'Cs', 'Cu', 'Ag', 'Au'], 1),
    **dict.fromkeys(['Be', 'Mg', 'Ca', 'Sr', 'Ba', 'Zn', 'Cd', 'Hg', 'He'], 2),
    **dict.fromkeys(['B', 'Al', 'Ga', 'In', 'Tl'], 3),
    **dict.fromkeys(['C', 'Si', 'Ge', 'Sn', 'Pb'], 4),
    **dict.fromkeys(['N', 'P', 'As', 'Sb', 'Bi'], 5),
    **dict.fromkeys(['O', 'S', 'Se', 'Te', 'Po'], 6),
    **dict.fromkeys(['F', 'Cl', 'Br', 'I'], 7),
    **dict.fromkeys(['Ne', 'Ar', 'Kr', 'Xe'], 8),
}


def outer_electrons(e):
    from ase.data import atomic_numbers

    z = atomic_numbers[e]
    return VAL.get(e) or (
        3 if 57 <= z <= 71 or z >= 89 else z - 18 if z < 31 else z - 36 if z < 49 else z - 68
    )


def valence(at):
    """Outer electrons per cell (s and p shells; group number for transition metals, 3 for rare earths): the electrons that respond below ~50 eV."""
    return sum(map(outer_electrons, at.get_chemical_symbols()))


def from_structure(at, gap, eps_inf=None, name=''):
    return estimate(
        gap, at.get_masses().sum() * 1.66053907 / at.get_volume(), valence(at), at.get_volume(), eps_inf, name
    )


def reference_error():
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'rate_estimate_check.json')
    return read_json(p)
