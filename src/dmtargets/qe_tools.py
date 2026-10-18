"""Helpers to read Quantum ESPRESSO outputs and extract Dirac-band parameters.

Units: energies in eV, k in 1/Angstrom, velocities returned both in eV*Angstrom and in c.
"""
import re
import numpy as np

HBARC_EV_A = 1973.269804  # eV * Angstrom


def read_pw_bands(outfile):
    """Return (kpts_cart_2pi_over_alat, eigenvalues[nk, nbnd]) from a pw.x output (verbosity='high')."""
    txt = open(outfile).read()
    if 'End of band structure calculation' in txt:
        txt = txt.split('End of band structure calculation')[-1]
    elif 'End of self-consistent calculation' in txt:
        txt = txt.split('End of self-consistent calculation')[-1]
    blocks = re.split(r'\n\s+k =', txt)[1:]
    ks, es = [], []
    for b in blocks:
        head, _, rest = b.partition('\n')
        kk = re.findall(r'-?\d+\.\d+', head.replace('-', ' -'))[:3]
        body = rest.split('occupation numbers')[0]
        body = re.split(r'\n\s*\n\s*(the Fermi|highest|Writing|\s*k =)', body)[0]
        vals = [float(x) for x in re.findall(r'-?\d+\.\d+', body.replace('-', ' -'))]
        if vals:
            ks.append([float(x) for x in kk]); es.append(vals)
    n = min(len(e) for e in es)
    return np.array(ks), np.array([e[:n] for e in es])


def read_fermi(outfile):
    txt = open(outfile).read()
    m = re.findall(r'the Fermi energy is\s+(-?\d+\.\d+)', txt)
    if m:
        return float(m[-1])
    m = re.findall(r'highest occupied, lowest unoccupied level \(ev\):\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)', txt)
    if m:
        return 0.5 * (float(m[-1][0]) + float(m[-1][1]))
    m = re.findall(r'highest occupied level \(ev\):\s+(-?\d+\.\d+)', txt)
    return float(m[-1]) if m else None


def read_alat_bohr(outfile):
    return float(re.search(r'lattice parameter \(alat\)\s+=\s+([\d.]+)', open(outfile).read()).group(1))


def gap_info(eigs, nocc):
    """Direct/indirect gap between band nocc-1 (VB) and nocc (CB) on the given k list."""
    vb, cb = eigs[:, nocc - 1], eigs[:, nocc]
    iv, ic = np.argmax(vb), np.argmin(cb)
    direct = cb - vb
    idg = np.argmin(direct)
    return dict(indirect=cb[ic] - vb[iv], k_vbm=iv, k_cbm=ic, direct=direct[idg], k_direct=idg,
                vbm=vb[iv], cbm=cb[ic])


def dirac_model(k, E0, a, Delta, v):
    """Two-band gapped Dirac with particle-hole asymmetry: E_pm = E0 + a k^2 +- sqrt(Delta^2 + v^2 k^2)."""
    r = np.sqrt(Delta**2 + (v * k) ** 2)
    return E0 + a * k**2 - r, E0 + a * k**2 + r


def fit_dirac(k, Ev, Ec, kfit=None):
    """Least-squares fit of the VB/CB pair along one line through the gap.

    k in 1/Angstrom (signed), Ev/Ec in eV. Returns dict with Delta [eV], v [eV A], v_c [c],
    E0, a [eV A^2], m* = Delta/v^2 [m_e], rms residual [eV].
    """
    from scipy.optimize import least_squares
    k = np.asarray(k); sel = slice(None) if kfit is None else (np.abs(k) <= kfit)
    kk, ev, ec = k[sel], np.asarray(Ev)[sel], np.asarray(Ec)[sel]
    k0 = kk[np.argmin(ec - ev)]

    def res(p):
        E0, a, D, v, dk = p
        lo, hi = dirac_model(kk - dk, E0, a, D, v)
        return np.concatenate([lo - ev, hi - ec])
    D0 = 0.5 * np.min(ec - ev); E00 = 0.5 * np.mean((ec + ev)[np.argmin(ec - ev)])
    p0 = [E00, 0.0, max(D0, 1e-4), 2.0, k0]
    r = least_squares(res, p0, bounds=([-np.inf, -np.inf, 0, 0, kk.min()], [np.inf, np.inf, 1, 50, kk.max()]))
    E0, a, D, v, dk = r.x
    me_eVA2 = HBARC_EV_A**2 / (2 * 510998.95)          # hbar^2/2m_e in eV A^2 = 3.81
    mstar = (D / v**2) * 2 * me_eVA2 if v > 0 else np.inf  # m*/m_e with m* = Delta/v^2
    return dict(Delta=D, gap=2 * D, v_eVA=v, v_c=v / HBARC_EV_A, E0=E0, a=a, k0=dk, mstar_me=mstar,
                rms=np.sqrt(np.mean(r.fun**2)))


def read_epsilon_ph(outfile):
    """Dielectric tensor from ph.x output (last occurrence)."""
    txt = open(outfile).read()
    blk = txt.split('Dielectric constant in cartesian axis')[-1]
    rows = re.findall(r'\(\s*(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*\)', blk)[:3]
    return np.array([[float(x) for x in r] for r in rows])


def read_born_charges(outfile):
    txt = open(outfile).read()
    if 'Effective charges (d Force / dE) in cartesian axis' not in txt:
        return None
    blk = txt.split('Effective charges (d Force / dE) in cartesian axis')[-1]
    rows = re.findall(r'E\*?[xyz]\s+\(\s*(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*\)', blk)
    arr = np.array([[float(x) for x in r] for r in rows])
    return arr.reshape(-1, 3, 3)


def bhz_model(k, C, D, M, B, A):
    """Inverted-band (BHZ / two-band Kane) dispersion: E_pm = C + D k^2 +- sqrt((M - B k^2)^2 + A^2 k^2).

    Band inversion (topological ordering at Gamma) when M*B > 0. A = hbar*v is the Dirac velocity parameter.
    """
    r = np.sqrt((M - B * k**2) ** 2 + (A * k) ** 2)
    return C + D * k**2 - r, C + D * k**2 + r


def fit_bhz(k, Ev, Ec, kfit=None, p0=None, topology=None):
    """Fit VB/CB along one line through Gamma to the BHZ form. Returns parameters and derived quantities:
    gap at Gamma (2|M|), minimum gap and its |k| (ring if inverted), v = A/hbar in c, effective masses.

    topology: None (free fit), 'inverted' (M*B > 0) or 'trivial' (M*B < 0), imposed with M > 0 and the sign of B. Energies alone
    fix only M^2, B^2 and A^2 - 2MB: (M, B, A^2) and (M, -B, A^2 - 4MB) give identical bands. A trivial fit therefore always has an
    inverted twin; an inverted fit has a trivial twin only if A^2 >= 4MB (TB09 SrSn2As2: ambiguous; r2SCAN: A^2 < 4MB, fixed by the
    energies). When ambiguous, take the ordering from the orbital character at Gamma."""
    from scipy.optimize import least_squares
    k = np.asarray(k); sel = slice(None) if kfit is None else (np.abs(k) <= kfit)
    kk, ev, ec = k[sel], np.asarray(Ev)[sel], np.asarray(Ec)[sel]
    i0 = np.argmin(np.abs(kk))
    C0 = 0.5 * (ev[i0] + ec[i0]); M0 = 0.5 * (ec[i0] - ev[i0])
    p0 = p0 or [C0, 0.0, M0, -10.0 if topology == 'trivial' else 10.0, 2.0]
    inf = np.inf
    bounds = {None: (-inf, inf), 'inverted': ([-inf, -inf, 0, 0, -inf], [inf] * 5),
              'trivial': ([-inf, -inf, 0, -inf, -inf], [inf, inf, inf, 0, inf])}[topology]

    def res(p):
        lo, hi = bhz_model(kk, *p)
        return np.concatenate([lo - ev, hi - ec])
    r = least_squares(res, p0, bounds=bounds)
    C, D, M, B, A = r.x
    kd = np.linspace(0, np.abs(kk).max(), 4001)
    lo, hi = bhz_model(kd, *r.x)
    gap = hi - lo; j = np.argmin(gap)
    return dict(C=C, D=D, M=M, B=B, A_eVA=A, v_c=abs(A) / HBARC_EV_A, inverted=bool(M * B > 0),
                gap_Gamma=2 * abs(M), gap_min=float(gap[j]), k_gapmin=float(kd[j]),
                vbm_k=float(kd[np.argmax(lo)]), cbm_k=float(kd[np.argmin(hi)]),
                indirect_gap_line=float(hi.min() - lo.max()), rms=float(np.sqrt(np.mean(r.fun**2))))


def parabola_mass(k, E, kfit=0.05):
    """Effective mass m*/m_e from a parabolic fit E = E0 + hbar^2 k^2 / 2m* near k=0 (k in 1/A)."""
    sel = np.abs(k) <= kfit
    c = np.polyfit(np.asarray(k)[sel] ** 2, np.asarray(E)[sel], 1)[0]
    me_eVA2 = HBARC_EV_A**2 / (2 * 510998.95)
    return me_eVA2 / c if c != 0 else np.inf
