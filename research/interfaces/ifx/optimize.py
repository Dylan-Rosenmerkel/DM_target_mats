"""Stack optimisation for charge collection: from a layer sequence (output of ifx.stack.search) to thicknesses, grades and
doping that maximise the collected fraction, with the main charge-loss channels switched on.

Loss physics added on top of ifx.device1d (each piece is simple, stated, and replaceable by a first-principles number):

1. Strain relaxation (Matthews-Blakeslee). A layer of mismatch f grows coherently up to the critical thickness
       h_c = b (1 - nu cos^2 alpha) / (8 pi f (1 + nu) cos lambda) * (ln(h_c / b) + 1)
   (60-degree dislocations: alpha = lambda = 60 deg, b = a / sqrt 2, nu = 0.28). Above h_c it relaxes by misfit dislocations.
2. Interface traps. S = sigma v_th N_it. A coherent interface keeps a baseline trap density N_it0 = D_it0 * dE_act
   (D_it0 = 1e11 cm^-2 eV^-1, dE_act = 0.4 eV of mid-gap traps active at low injection). A relaxed interface adds one
   dangling-bond row per misfit dislocation: N_it = f / (b a) * (1 - h_c / h). With f = 2 %, that is ~1e13 cm^-2.
   sigma = 1e-15 cm^2, v_th = sqrt(3 kT / m*).
3. Threading dislocations in a relaxed layer cut the bulk lifetime (Yamaguchi et al., JAP 1985):
       1 / tau = 1 / tau_0 + pi^3 D N_TD / 4.
   N_TD is about 1e8 cm^-2 for an abrupt relaxed layer and about 1e6 cm^-2 for a compositionally graded buffer
   (Fitzgerald et al., APL 1991).
4. Tunnelling through thin spikes (device1d.tunnel_factor) and a doping-gradient built-in field
   V_bi = n_dec kT ln 10 (device1d V_bi).
5. Optional per-interface transmission factor from first principles (pwcond; device1d trans_list).

Grading is per interface. Where the two sides of an interface belong to one alloy family (ifx.materials.same_family), a
compositional grade of thickness t_g (0 = abrupt) can be inserted. Its band edges run linearly from one side to the other,
its misfit relaxes gradually (baseline traps only, graded threading density), and the layer grown on it is coherent.

The objective is the absorber-averaged collection efficiency (uniform generation, as for a dark-matter event). The free
variables are searched with scipy differential_evolution:
  - the thickness of each intermediate layer (log scale, 2 nm .. 2 um),
  - the thickness of each gradable interface's grade (0 .. 1 um; below 5 nm counts as abrupt),
  - the number of doping decades in each intermediate layer and each grade (0 .. 4).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import differential_evolution

from . import device1d as dd
from . import materials as M

NU, COS2A, COSL = 0.28, 0.25, 0.5          # Poisson ratio, cos^2(60), cos(60)
SIGMA = 1e-15                              # cm^2 capture cross section
D_IT0 = 1e11                               # cm^-2 eV^-1 baseline (good epitaxial interface)
DE_ACT = 0.4                               # eV of the gap whose traps recombine at low injection
NTD_ABRUPT, NTD_GRADED = 1e8, 1e6          # cm^-2


def critical_thickness_nm(f, a_A):
    """Matthews-Blakeslee critical thickness (nm) for mismatch f on a substrate of lattice constant a_A (Angstrom)."""
    f = abs(f)
    if f < 1e-6:
        return math.inf
    b = a_A / math.sqrt(2) * 0.1           # nm
    h = 10 * b
    for _ in range(200):
        h_new = b * (1 - NU * COS2A) / (8 * math.pi * f * (1 + NU) * COSL) * (math.log(max(h, b * 1.0001) / b) + 1)
        if abs(h_new - h) < 1e-9:
            break
        h = h_new
    return max(h, b)


def v_th(mass, T):
    return math.sqrt(3 * dd.KB * T * dd.QE / (mass * dd.ME)) * 100.0      # cm/s


def interface_S(f, thick_nm, a_A, mass, T, graded=False):
    """Interface recombination velocity (cm/s) for a layer of mismatch f and thickness thick_nm grown on a substrate with
    lattice constant a_A. Returns (S, relaxed?, h_c_nm). A graded layer spreads the misfit over its thickness: no sharp
    misfit array at its interfaces (its dislocations go into the bulk term instead)."""
    hc = critical_thickness_nm(f, a_A)
    N_it = D_IT0 * DE_ACT
    relaxed = thick_nm > hc
    if relaxed and not graded:
        b_cm = a_A / math.sqrt(2) * 1e-8
        N_it += abs(f) / (b_cm * a_A * 1e-8) * (1 - hc / thick_nm)
    return SIGMA * v_th(mass, T) * N_it, relaxed, hc


def gradable_interfaces(mats, names):
    """Interface i (between names[i] and names[i+1]) can be graded if one alloy family contains both sides."""
    return [M.same_family(mats, names[i], names[i + 1]) for i in range(len(names) - 1)]


@dataclass
class Design:
    names: list
    thick_um: list
    grade_um: list
    decades: list
    cce: float = 0.0
    breakdown: dict = field(default_factory=dict)
    extra: dict = field(default_factory=dict)


def build(mats, names, thick_um, grade_um, decades, carrier, tau0, tau_abs, n=40):
    """Device layers (with grade layers inserted) + a map from device layers to roles. decades: one value per device layer
    that can be doped (intermediate layers and grades), in device order."""
    devs, role = [], []
    for i, nm in enumerate(names):
        m = mats[nm]
        mu = m.mu_e if carrier == 'e' else m.mu_h
        mass = m.me if carrier == 'e' else m.mh
        tau = tau_abs if i == 0 else tau0
        devs.append(dd.Layer(nm, thick_um[i], m.Ec, m.Ev, mu, tau, mass, m.eps, n=n)); role.append(('layer', i))
        if i < len(names) - 1 and grade_um[i] >= 0.005:
            B = mats[names[i + 1]]
            muB = B.mu_e if carrier == 'e' else B.mu_h
            mB = B.me if carrier == 'e' else B.mh
            # an alloy is no better than its worse end member (alloy scattering makes it worse still: factor 0.5)
            devs.append(dd.Layer(f'{nm}>{B.name}', grade_um[i], m.Ec, m.Ev, 0.5 * min(mu, muB), tau0,
                                 0.5 * (mass + mB), 0.5 * (m.eps + B.eps), Ec_right=B.Ec, Ev_right=B.Ev, n=n))
            role.append(('grade', i))
    return devs, role


def evaluate(mats, names, thick_um, grade_um, decades, carrier='e', T=135.0, V_drive=5.0, tau0=1e-7, tau_abs=1e-6,
             S_back=1e3, losses=True, tunnel=True, trans_list=None, strain_list=None, vdw_list=None, breakdown=False,
             dipoles=None, screened_absorber=False):
    """CCE of one design. screened_absorber=True: the absorber is quasi-neutral (a narrow-gap / semimetallic absorber screens
    the applied field), so carriers leave it by diffusion only; the drive field is cancelled there. dipoles: {material interface i: eV} offset reduction at abrupt interfaces. thick_um: per material layer (absorber and Si ends included); grade_um: per interface (0 = abrupt);
    strain_list / vdw_list: per interface (from the stack search). trans_list: per material interface (applied to the
    abrupt interface; for a graded interface it multiplies the first face only)."""
    nI = len(names) - 1
    devs, role = build(mats, names, thick_um, grade_um, decades, carrier, tau0, tau_abs)
    strain_list = strain_list or [0.0] * nI
    vdw_list = vdw_list or [False] * nI
    S0 = lambda mass: SIGMA * v_th(mass, T) * D_IT0 * DE_ACT          # noqa: E731
    S_dev, tr_dev, dip_dev, info = [], [], [], []
    for k in range(len(devs) - 1):
        r0, r1 = role[k], role[k + 1]
        i = r0[1] if r0[0] == 'layer' else r0[1]          # material interface index this device interface belongs to
        f, vdw = strain_list[i], vdw_list[i]
        graded = (r0[0] == 'grade') or (r1[0] == 'grade')
        top = devs[k]                                     # layer grown on top of this interface (nearer the absorber)
        a_sub = getattr(mats[names[i + 1]], 'a', 5.43) or 5.43
        if not losses or vdw or graded:
            S, relaxed, hc = S0(top.mass), False, critical_thickness_nm(f, a_sub)
            if losses and graded and r1[0] == 'grade':
                # the grade itself relaxes the misfit: threading dislocations at the graded density in the grade and above
                g = devs[k + 1]
                if g.thick_um * 1e3 > hc:
                    for L in (g, top):
                        D = L.mu * dd.KB * T
                        L.tau = 1.0 / (1.0 / L.tau + math.pi ** 3 * D * NTD_GRADED / 4)
                    relaxed = True
        else:
            S, relaxed, hc = interface_S(f, top.thick_um * 1e3, a_sub, top.mass, T)
            if losses and relaxed:
                D = top.mu * dd.KB * T
                top.tau = 1.0 / (1.0 / top.tau + math.pi ** 3 * D * NTD_ABRUPT / 4)
        S_dev.append(S)
        dip_dev.append((dipoles or {}).get(i, 0.0) if not graded else 0.0)
        first_face = r0[0] == 'layer'
        tr_dev.append((trans_list[i] if (trans_list is not None and first_face) else 1.0))
        info.append(dict(between=f'{devs[k].name}|{devs[k + 1].name}', f=float(f), h_c_nm=float(hc), relaxed=bool(relaxed),
                         S=float(S), vdw=bool(vdw), graded=bool(graded)))
    # doping: decades = {('layer', i) or ('grade', i): n_decades}; the two end layers are never doped
    decades = decades or {}
    V_bi = [0.0] * len(devs)
    for k in range(1, len(devs) - 1):
        V_bi[k] = decades.get(role[k], 0.0) * dd.KB * T * math.log(10)
    if screened_absorber:
        eps = [d.eps for d in devs]; t = [d.thick_um * 1e-4 for d in devs]
        E0 = V_drive / (eps[0] * sum(ti / ei for ti, ei in zip(t, eps)))
        V_bi[0] = -E0 * t[0]
    r = dd.solve(devs, carrier=carrier, T=T, V_drive=V_drive, S_back=S_back, S_list=S_dev, V_bi=V_bi,
                 trans_list=tr_dev, tunnel=tunnel, breakdown=breakdown, dipole_list=dip_dev)
    return r, info, devs


def optimise(mats, names, carrier='e', strain_list=None, vdw_list=None, absorber_um=5.0, si_um=1.0, T=135.0, V_drive=5.0,
             tau0=1e-7, tau_abs=1e-6, S_back=1e3, losses=True, trans_list=None, max_total_um=3.0, seed=0, maxiter=40,
             allow_doping=True, allow_grading=True, popsize=6, max_dipole=0.0):
    """Maximise the CCE over intermediate thicknesses, grade thicknesses (gradable interfaces) and doping decades."""
    k = len(names) - 2
    gi = [i for i, g in enumerate(gradable_interfaces(mats, names)) if g] if allow_grading else []
    nd = k + len(gi) if allow_doping else 0          # doped: intermediate layers + grades (upper bound on device count)
    nI = len(names) - 1
    bounds = [(math.log10(0.002), math.log10(2.0))] * k + [(0.0, 1.0)] * len(gi) + [(0.0, 4.0)] * nd
    nb0 = len(bounds)
    if max_dipole > 0:
        bounds += [(0.0, max_dipole)] * nI

    def unpack(xv):
        th = [float(10 ** v) for v in xv[:k]]
        gr = [0.0] * (k + 1)
        for n_, i in enumerate(gi):
            gr[i] = float(xv[k + n_])
        tot = sum(th) + sum(gr)
        if tot > max_total_um:
            th = [t * max_total_um / tot for t in th]; gr = [g * max_total_um / tot for g in gr]
        dec = {}
        if allow_doping:
            dv = [float(v) for v in xv[k + len(gi):nb0]]
            for n_ in range(k):
                dec[('layer', n_ + 1)] = dv[n_]
            for n_, i in enumerate(gi):
                dec[('grade', i)] = dv[k + n_]
        dip = {i: float(xv[nb0 + i]) for i in range(nI)} if max_dipole > 0 else {}
        return [absorber_um] + th + [si_um], gr, dec, dip

    def run(xv, bd=False):
        th, gr, dec, dip = unpack(xv)
        r, info, devs = evaluate(mats, names, th, gr, dec, carrier, T, V_drive, tau0, tau_abs, S_back, losses, True,
                                 trans_list, strain_list, vdw_list, breakdown=bd, dipoles=dip)
        return r, info, devs, th, gr, dec, dip

    if not bounds:
        r, info, devs, th, gr, dec, dip = run(np.zeros(0), True)
        return Design(names, th, gr, dec, r.cce_absorber, r.info.get('breakdown', {}),
                      dict(interfaces=info, devices=[d.name for d in devs], dipoles=dip))

    def obj(xv):
        try:
            return -run(xv)[0].cce_absorber
        except Exception:
            return 0.0

    res = differential_evolution(obj, bounds, seed=seed, maxiter=maxiter, popsize=popsize, tol=1e-4, polish=False)
    r, info, devs, th, gr, dec, dip = run(res.x, True)
    return Design(names, th, gr, dec, r.cce_absorber, r.info.get('breakdown', {}),
                  dict(interfaces=info, devices=[d.name for d in devs], nfev=int(res.nfev), dipoles=dip))
