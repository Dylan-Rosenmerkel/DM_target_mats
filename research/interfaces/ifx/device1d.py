"""1D charge transport through a layer stack: collection probability of carriers generated in the absorber.

Model (one carrier type, low injection, so the equations are linear):
  * Inside each layer: drift-diffusion with the carrier's potential energy U(x) (eV). For electrons U = Ec(x) - phi(x), for
    holes U = -Ev(x) + phi(x); phi is the electrostatic potential (V) from an applied drive. Flux between grid nodes uses the
    Scharfetter-Gummel form, exact for a linear U between nodes:
        J_{j->j+1} = (D/h) [ B(d) n_j - B(-d) n_{j+1} ],   d = (U_{j+1} - U_j)/kT,   B(x) = x/(e^x - 1).
    The effective density-of-states mass enters as U -> U - 1.5 kT ln(m*) so equilibrium obeys n ~ m*^1.5 exp(-U/kT).
  * Bulk recombination n/tau in every layer (tau per layer).
  * Abrupt heterointerfaces: two nodes at the same x joined by thermionic emission (Richardson velocity v_r = sqrt(kT/2 pi m*)):
        J_{L->R} = v_r [ n_L exp(-max(0, dU)/kT) - n_R exp(-max(0, -dU)/kT) ],   dU = U_R - U_L   (detailed balance).
    Tunnelling through thin barriers is NOT included (conservative for spikes; add WKB if a layer is < ~5 nm).
  * Interface recombination velocity S at each heterointerface (applied on both faces: traps capture from either side).
  * Back surface (x = 0, far side of the absorber): recombination velocity S_back. Front (x = L, inside Si): the Si buffer ends
    at the depletion edge of the CCD, n = 0 there (every carrier that reaches it is collected).
  * Drive: a potential drop V_drive (V) across the stack, divided between layers like series capacitors (continuous D field:
    E_i ~ 1/eps_i), signed so it pushes the chosen carrier toward Si.

Output: collection probability phi(x) for a carrier born at x (adjoint / Donolato: phi solves the transposed system with the
collected flux as source), and the absorber-averaged collection efficiency (uniform generation, as for dark-matter events).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import spsolve

KB = 8.617333262e-5           # eV/K
ME = 9.1093837015e-31
QE = 1.602176634e-19


def bern(x):
    x = np.asarray(x, float)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-6
    out[small] = 1 - x[small] / 2
    xs = x[~small]
    out[~small] = xs / np.expm1(xs)
    return out


HBAR = 1.054571817e-34


def tunnel_factor(dU, d_nm, mass, kT, nE=200):
    """Thermionic-field-emission enhancement of a rectangular barrier of height dU (eV) and width d_nm: carriers with energy
    E < dU (Boltzmann-distributed above the band edge) tunnel with WKB probability exp(-2 d sqrt(2 m (dU - E)) / hbar).
    Returns [exp(-dU/kT) + int_0^dU exp(-E/kT) T(E) dE/kT] / exp(-dU/kT)  (>= 1; -> 1 for thick barriers)."""
    if dU <= 0 or d_nm <= 0:
        return 1.0
    E = np.linspace(0.0, dU, nE + 1)
    kappa = np.sqrt(2 * mass * ME * np.maximum(dU - E, 0.0) * QE) / HBAR
    T = np.exp(-2 * kappa * d_nm * 1e-9)
    # integrate in the shifted variable to avoid overflow: exp(-E/kT) / exp(-dU/kT) = exp((dU - E)/kT)
    integ = np.trapezoid(np.exp((dU - E) / kT) * T, E) / kT
    return float(1.0 + integ)


@dataclass
class Layer:
    name: str
    thick_um: float
    Ec: float                   # eV (left edge for graded layers)
    Ev: float
    mu: float                   # cm^2/Vs for the transported carrier
    tau: float                  # s, bulk lifetime
    mass: float                 # effective (DOS / Richardson) mass, m0
    eps: float = 10.0
    Ec_right: float | None = None   # linear grading inside the layer (alloy grading); None = flat
    Ev_right: float | None = None
    n: int = 60


@dataclass
class Result:
    x: np.ndarray
    U: np.ndarray
    phi: np.ndarray
    layer_of: np.ndarray
    cce_absorber: float
    cce_min: float
    info: dict = field(default_factory=dict)


def solve(layers: list[Layer], carrier='e', T=135.0, V_drive=1.0, S_int=1e3, S_back=1e3, S_list=None, V_bi=None,
          trans_list=None, tunnel=False, breakdown=False, dipole_list=None):
    """Collection probability through the stack layers[0] (absorber, back surface at x=0) ... layers[-1] (Si, collected at its
    right edge). S_int (cm/s) applies to every heterointerface unless S_list gives one value per interface.

    Extensions (all off by default, so earlier results are unchanged):
      V_bi       per-layer built-in potential drop (V) from a doping gradient, added to the drive inside that layer and signed
                 to push the carrier toward Si (a doping grade over n decades gives V_bi = n kT ln 10 / q).
      trans_list per-interface transmission factor (0..1) multiplying both thermionic rates: the k_par / wavefunction matching
                 probability from first principles (pwcond). Detailed balance is kept because both directions get it.
      tunnel     WKB tunnelling through a thin spike: if layer i+1 is a barrier (higher U than both neighbours) and thinner
                 than 30 nm, the rate into it gets the thermionic-field-emission factor of a rectangular barrier of that width
                 (see tunnel_factor). Approximation: the tunnelled carrier is placed in the spike layer and drifts out.
      dipole_list per-interface electrostatic step (eV) that LOWERS the carrier's offset at that interface, e.g. a doping
                 interface dipole (two delta-doped sheets either side of the junction; Capasso et al., APL 46, 664 (1985)
                 tuned heterojunction offsets by ~0.1-0.2 eV this way). Everything downstream shifts rigidly, so only the
                 thermionic link of that interface changes.
      breakdown  also solve the forward problem (uniform generation in the absorber) and return where the carriers go:
                 collected, back surface, each interface, each layer's bulk. The fractions sum to 1."""
    kT = KB * T
    nl = len(layers)
    S_list = S_list if S_list is not None else [S_int] * (nl - 1)
    # series-capacitor field split
    t = np.array([L.thick_um for L in layers]) * 1e-4          # cm
    eps = np.array([L.eps for L in layers])
    E = V_drive / (eps * np.sum(t / eps))                       # V/cm in each layer
    # nodes
    xs, Us, lay, h, Ds, taus, masses = [], [], [], [], [], [], []
    x0, phi0 = 0.0, 0.0
    V_bi = V_bi if V_bi is not None else [0.0] * nl
    Ebi = np.array([V_bi[i] / t[i] for i in range(nl)])          # V/cm from doping gradients
    for i, L in enumerate(layers):
        xx = np.linspace(0.0, t[i], L.n + 1)
        Ec = np.linspace(L.Ec, L.Ec if L.Ec_right is None else L.Ec_right, L.n + 1)
        Ev = np.linspace(L.Ev, L.Ev if L.Ev_right is None else L.Ev_right, L.n + 1)
        phi = phi0 + (E[i] + Ebi[i]) * xx                       # potential rises toward Si: pushes the carrier to Si
        if carrier == 'e':
            U = Ec - phi
        else:
            U = -Ev - phi                                       # hole energy; drive sign flipped so holes also go to Si
        U = U - 1.5 * kT * math.log(L.mass)
        xs.append(x0 + xx); Us.append(U); lay.append(np.full(L.n + 1, i))
        Ds.append(L.mu * kT); taus.append(L.tau); masses.append(L.mass)
        x0 += t[i]; phi0 += (E[i] + Ebi[i]) * t[i]
    N = sum(len(u) for u in Us)
    A = lil_matrix((N, N))
    w = np.zeros(N)                                             # control-volume widths (cm)
    off = np.cumsum([0] + [len(u) for u in Us])
    # intra-layer SG links
    for i in range(nl):
        U = Us[i]; n_i = len(U); hh = t[i] / (n_i - 1); D = Ds[i]
        d = (U[1:] - U[:-1]) / kT
        bp, bm = bern(d), bern(-d)
        for j in range(n_i - 1):
            a, b = off[i] + j, off[i] + j + 1
            # flux a->b = (D/h)(bp n_a - bm n_b): outflow from a, inflow to b
            A[a, a] += D / hh * bp[j]; A[a, b] -= D / hh * bm[j]
            A[b, b] += D / hh * bm[j]; A[b, a] -= D / hh * bp[j]
            w[a] += hh / 2; w[b] += hh / 2
        for j in range(n_i):
            A[off[i] + j, off[i] + j] += 0.0                    # recombination added below with w
    # thermionic links + interface recombination
    sinks_int = []
    for i in range(nl - 1):
        a, b = off[i + 1] - 1, off[i + 1]
        dU = Us[i + 1][0] - Us[i][-1] - (dipole_list[i] if dipole_list is not None else 0.0)
        m_emit = masses[i] if dU >= 0 else masses[i + 1]
        vr = math.sqrt(kT * QE / (2 * math.pi * m_emit * ME)) * 100.0        # cm/s
        tr = 1.0 if trans_list is None else trans_list[i]
        F = 1.0
        if tunnel and dU > 0 and i + 2 < nl:
            # spike: layer i+1 above both neighbours and thin
            Umax = max(Us[i + 1])
            if t[i + 1] * 1e7 < 30.0 and Us[i + 2][0] < Umax:
                F = tunnel_factor(dU, t[i + 1] * 1e7, masses[i + 1], kT)
        fa = tr * F * vr * math.exp(-max(0.0, dU) / kT)
        fb = tr * F * vr * math.exp(-max(0.0, -dU) / kT)
        A[a, a] += fa; A[a, b] -= fb
        A[b, b] += fb; A[b, a] -= fa
        A[a, a] += S_list[i]; A[b, b] += S_list[i]
        sinks_int.append((a, b, S_list[i]))
    # bulk recombination
    for i in range(nl):
        for j in range(len(Us[i])):
            k = off[i] + j
            A[k, k] += w[k] / taus[i]
    # back surface
    A[0, 0] += S_back
    # collection: last node held at n = 0 (Dirichlet). Collected flux = flux from node N-2 into node N-1.
    last = N - 1
    i = nl - 1; U = Us[i]; hh = t[i] / (len(U) - 1); D = Ds[i]
    dd = (U[-1] - U[-2]) / kT
    c = np.zeros(N); c[last - 1] = D / hh * bern(np.array([dd]))[0]        # J_coll = c . n  (n_last = 0)
    A = A.tocsr()
    keep = np.arange(N - 1)
    Ar = A[keep][:, keep]
    # adjoint: phi = Ar^-T c ; collection probability per carrier generated at node k is phi_k (generation enters as w_k G_k)
    phi = spsolve(csr_matrix(Ar.T), c[keep])
    phi = np.append(phi, 1.0)
    info = {}
    if breakdown:
        m0r = (np.concatenate(lay) == 0)[keep]
        g = np.where(m0r, w[keep], 0.0); gtot = g.sum()
        n = spsolve(Ar.tocsc(), g)
        n = np.append(n, 0.0)
        lay_all = np.concatenate(lay)
        taus_node = np.array([taus[k] for k in lay_all])
        bulk = [float(np.sum((w * n / taus_node)[lay_all == i]) / gtot) for i in range(nl)]
        ints = [float(S * (n[a] + n[b]) / gtot) for a, b, S in sinks_int]
        back = float(S_back * n[0] / gtot)
        coll = float(c[keep] @ n[keep] / gtot)
        info['breakdown'] = dict(collected=coll, back=back, interfaces=ints, bulk=bulk,
                                 total=coll + back + sum(ints) + sum(bulk))
    x = np.concatenate(xs) * 1e4
    Uall = np.concatenate(Us)
    layer_of = np.concatenate(lay)
    m0 = layer_of == 0
    wa = w[m0] if m0.sum() == len(w[m0]) else w[m0]
    cce = float(np.sum(phi[m0] * wa) / np.sum(wa))
    return Result(x=x, U=Uall, phi=phi, layer_of=layer_of, cce_absorber=cce, cce_min=float(phi[m0].min()),
                  info=dict(E_field_V_per_cm=E.tolist(), kT=kT, **info))


def layers_from_stack(mats_by_name, names, thick_um, carrier='e', tau=1e-6, graded=None, n=60, mu_scale=1.0):
    """Build Layer objects from material names. graded: optional list of booleans per layer; a graded layer's band edges run
    linearly from its left neighbour's edges to its right neighbour's (an ideal compositional grade)."""
    Ls = []
    for i, nm in enumerate(names):
        m = mats_by_name[nm]
        mu = (m.mu_e if carrier == 'e' else m.mu_h) * mu_scale
        mass = m.me if carrier == 'e' else m.mh
        Ls.append(Layer(nm, thick_um[i], m.Ec, m.Ev, mu, tau if np.isscalar(tau) else tau[i], mass, m.eps, n=n))
    if graded:
        # continuous piecewise-linear band edges: a graded layer starts where its left neighbour ends and ends halfway to its
        # right neighbour's own edges (or AT the neighbour's edges when that neighbour is flat), so no step is left anywhere
        # between graded layers.
        own = [(L.Ec, L.Ev) for L in Ls]
        right_end = list(own)
        for i, g in enumerate(graded):
            if not g or i == 0 or i == len(Ls) - 1:
                continue
            left = right_end[i - 1]
            nxt_graded = (i + 1 < len(Ls) - 1) and graded[i + 1]
            end = (0.5 * (own[i][0] + own[i + 1][0]), 0.5 * (own[i][1] + own[i + 1][1])) if nxt_graded else own[i + 1]
            Ls[i].Ec, Ls[i].Ev = left
            Ls[i].Ec_right, Ls[i].Ev_right = end
            right_end[i] = end
    return Ls
