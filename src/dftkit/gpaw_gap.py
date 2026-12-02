"""Material-agnostic band gaps with GPAW: self-consistent scalar-relativistic SCF (PBE / r2SCAN / TB09-mBJ / ...), then a
fixed-density calculation at chosen k-points and non-self-consistent spin-orbit coupling.

Validated on SrSn2As2 (PBE+SOC vs QE fully relativistic SCF: 5-7 meV). GPAW cannot build the SOC radial potential
dV/dr from a meta-GGA, so its (tiny, <=1 meV) xc part is taken from PBE for meta-GGA runs (patched below).

    from dftkit.gpaw_gap import scf, soc_gap
    scf(atoms, 'r2scan', 'X_r2scan.gpw', kpts=(8, 8, 8))
    res = soc_gap('X_r2scan.gpw', kpts_crystal)      # dict: vbm, cbm, indirect, direct, locations, all eigenvalues
Run under MPI as: mpiexec -n N gpaw python script.py   (GPAW_SETUP_PATH must point at the setups).
"""
import os
import numpy as np
from gpaw import GPAW, PW, FermiDirac
import gpaw.spinorbit as _gso
from gpaw.spinorbit import soc_eigenstates
from gpaw.xc import XC as _XC

XC = {'pbe': 'PBE', 'r2scan': 'MGGA_X_R2SCAN+MGGA_C_R2SCAN', 'tb09': 'TB09', 'scan': 'MGGA_X_SCAN+MGGA_C_SCAN',
      'pbesol': 'PBEsol', 'lda': 'LDA'}

_orig_soc = _gso.soc
_PBE = _XC('PBE')


def _soc_pbe_xc(a, xc, D_sp, ignore_xc_potential=False):
    if getattr(xc, 'type', '') == 'MGGA':
        xc = _PBE
    return _orig_soc(a, xc, D_sp, ignore_xc_potential)


_gso.soc = _soc_pbe_xc


def gpaw_parallel():
    """Optional explicit GPAW parallel layout from the GPAW_PAR env (JSON, e.g. '{"domain": 1}'). GPAW 26.7 picks kpt 2 x domain 2 for
    the 96-atom SrSn2As2 supercell on 4 ranks and then fails an assertion in its BLACS distribution (2026-11-18)."""
    import json as _json, os as _os
    p = _os.environ.get('GPAW_PAR')
    return {'parallel': _json.loads(p)} if p else {}


def scf(atoms, xc, gpw, kpts=(8, 8, 8), ecut=600, txt=None, conv=None, width=0.05, mode_all=False, mixer=None):
    """width 0.05 eV: 0.01 eV made the Fermi-level search fail for near-zero-gap SCFs (InSb, InAs, SnTe with r2SCAN)."""
    atoms = atoms.copy()
    atoms.calc = GPAW(mode=PW(ecut), xc=XC.get(xc, xc), kpts={'size': kpts, 'gamma': True}, occupations=FermiDirac(width),
                      convergence=conv or {'density': 1e-6, 'eigenstates': 1e-9}, txt=txt or gpw.replace('.gpw', '.txt'),
                      **({'mixer': mixer} if mixer is not None else {}), **gpaw_parallel())
    atoms.get_potential_energy()
    atoms.calc.write(gpw, mode='all' if mode_all else '')
    return atoms.calc


def sane(calc, atoms, max_abs_e_per_atom=5e4, max_abs_ef=100.0):
    """Reject unphysical 'converged' states. TB09 (libxc without --disable-fhc) converged Si 12^3 to E = -736000 eV for two atoms,
    E_F = -82000 eV, gap 180 keV, while GPAW reported convergence (2026-10-18). Legitimate TB09 'energies' are large and positive
    (potential-only functional; GaAs +4168 eV per cell), so the energy bound is loose; the Fermi level (5-7 eV in all good runs)
    is the sharp test."""
    e = calc.get_potential_energy() / len(atoms)
    ef = calc.get_fermi_level()
    return abs(e) < max_abs_e_per_atom and abs(ef) < max_abs_ef


def robust_scf(atoms, xc, gpw, kpts=(8, 8, 8), **kw):
    """scf(); if the Fermi-level search / SCF fails (seen for r2SCAN on near-zero-gap InSb, InAs, SnTe), retry with
    gentler density mixing and 0.1 eV smearing. Also on KohnShamConvergenceError (TB09 SCF for Si did not converge)."""
    from gpaw import KohnShamConvergenceError
    if os.environ.get('DFTKIT_GENTLE'):                       # skip the default attempt (known runaway, e.g. TB09 Bi2Se3 with semicore setups)
        from gpaw import Mixer
        kw.update(width=0.1, mixer=Mixer(beta=0.05, nmaxold=5, weight=50.0))
        return scf(atoms, xc, gpw, kpts, txt=gpw.replace('.gpw', '_retry.txt'), **kw)
    try:
        calc = scf(atoms, xc, gpw, kpts, **kw)
        if sane(calc, atoms):
            return calc
        print('robust_scf: unphysical converged state (energy/Fermi level), retrying with gentle mixing', flush=True)
        raise KohnShamConvergenceError('unphysical state')
    except (AssertionError, KohnShamConvergenceError):        # KS non-convergence: TB09 Si
        from gpaw import Mixer
        kw.update(width=0.1, mixer=Mixer(beta=0.05, nmaxold=5, weight=50.0))
        return scf(atoms, xc, gpw, kpts, txt=gpw.replace('.gpw', '_retry.txt'), **kw)


def tb09_c(calc):
    """Self-consistent TB09 mixing parameter c of a live TB09 calculator (GPAW never prints it); None if not TB09."""
    try:
        return float(calc.hamiltonian.xc.kernel.c)
    except AttributeError:
        return None


def setup_info(calc):
    """Setup file and valence charge per element (records which PAW datasets a run used: TB09 always loads LDA setups)."""
    out = {}
    for a, sym in enumerate(calc.atoms.get_chemical_symbols()):
        st = calc.wfs.setups[a]
        out.setdefault(sym, dict(file=getattr(st, 'filename', None), valence=float(st.Nv)))
    return out


def _char_indices(setup, l):
    idx, i0 = [], 0
    for lj in setup.l_j:
        if lj == l:
            idx += list(range(i0, i0 + 2 * l + 1))
        i0 += 2 * lj + 1
    return idx


def soc_gap(gpw, kpts_crystal, labels=None, nbands_extra=12, txt=None, soc=True, char=None, char_k=0, window=4, on_grid=False):
    """Gap from SOC eigenvalues at the given k-points (crystal coordinates). Occupied spinor bands = number of electrons.

    char = (symbols, l): orbital character expected for the CONDUCTION-band edge (e.g. ({'In'}, 0) for zincblende Gamma6,
    ({'Pb'}, 1) for PbTe at L). At k-point index char_k the band with the largest weight of that character among
    nocc-window .. nocc+window-1 is located; if it lies below the Fermi level the ordering is inverted and the SIGNED gap
    E(char state) - E(lowest unoccupied state at char_k) is negative. Normal ordering: signed gap = band-index gap."""
    calc0 = gpw if not isinstance(gpw, str) else GPAW(gpw, txt=None)     # a live calculator is accepted too (TB09)
    nel = int(round(calc0.get_number_of_electrons()))
    nb = nel // 2 + nbands_extra
    if on_grid:
        # TB09 (and potential-only functionals) cannot do fixed_density from a gpw (no kinetic-energy density stored):
        # use the SCF k-grid itself (gpw written with mode='all'); kpts_crystal/char_k then refer to calc.get_bz_k_points().
        calc = calc0
    else:
        # nb bands are converged and used for SOC; 8 buffer bands are computed but not converged and NOT passed to SOC.
        # (unconverged bands in the SOC basis corrupted PbTe; requiring the top band itself to converge stalls when nb cuts
        # through a degenerate multiplet, as for Si: eigenstate error stuck at 1e-5.6 for 400 iterations)
        calc = calc0.fixed_density(kpts=np.asarray(kpts_crystal), symmetry='off', nbands=nb + 8, convergence={'bands': nb}, maxiter=400,
                                   txt=txt or (gpw.replace('.gpw', '_bands.txt') if isinstance(gpw, str) else None))
    wch = None
    if soc:
        bz = soc_eigenstates(calc, n1=0, n2=nb if not on_grid else None); e = bz.eigenvalues(); nocc = nel      # spinor bands
        if char is not None:
            syms, l = char; w = 0
            for a, sym in enumerate(calc.atoms.get_chemical_symbols()):
                if sym in syms:
                    w = w + bz.pdos_weights(a, _char_indices(calc.wfs.setups[a], l)).sum(-1)   # (nk, nb)
            wch = np.asarray(w)
    else:
        e = np.array([calc.get_eigenvalues(kpt=i)[:nb] for i in range(len(kpts_crystal))]); nocc = nel // 2
    vb, cb = e[:, nocc - 1], e[:, nocc]
    labels = labels or [str(i) for i in range(len(vb))]
    iv, ic, idr = int(np.argmax(vb)), int(np.argmin(cb)), int(np.argmin(cb - vb))
    signed = None; char_info = None
    if wch is not None:
        lo, hi = nocc - window, nocc + window
        char_info = dict(nocc=nocc, lo=lo, weights=wch[char_k, lo:hi].tolist(), energies=(e[char_k, lo:hi] - vb.max()).tolist())
        signed, inverted, n_star = signed_gap_from_char(char_info, float(cb.min() - vb.max()))
        char_info.update(n_star=n_star, inverted=inverted)
    return dict(signed_gap=signed, char=char_info,
                vbm=float(vb.max()), cbm=float(cb.min()), indirect=float(cb.min() - vb.max()), direct=float((cb - vb).min()),
                vbm_at=labels[iv], cbm_at=labels[ic], direct_at=labels[idr], nel=nel, soc=soc,
                vb=vb.tolist(), cb=cb.tolist(), labels=labels, k=np.asarray(kpts_crystal).tolist())


def signed_gap_from_char(char_info, band_gap, frac=0.5, min_weight=0.2):
    """Signed gap from stored character weights at the analysis k-point.

    The conduction-edge character state n* is the state CLOSEST to the Fermi level among those carrying >= frac of the maximum
    weight in the window (taking the global maximum mis-identified SnTe, where a state 0.46 eV above the gap has more Sn-p than
    the inverted valence-band top). n* below the Fermi level -> inverted, signed gap = E(n*) - E(lowest empty state at that k)
    < 0; otherwise signed gap = band-index gap. If no state in the window carries >= min_weight of the character, the ordering is
    undetermined there and the band-index gap is returned (n_star None)."""
    w = np.asarray(char_info['weights']); E = np.asarray(char_info['energies'])
    nocc, lo = char_info['nocc'], char_info['lo']
    if w.max() < min_weight:
        # the character state is not in the window (Si: the s-like Gamma2' lies ~3 eV up; picking among noise-level weights
        # flagged Si as inverted with -2.5 eV). No ordering information -> normal band-index gap, n_star = None
        return float(band_gap), False, None
    cand = np.where(w >= frac * w.max())[0]
    efermi = 0.5 * (E[nocc - lo - 1] + E[nocc - lo])
    j = cand[np.argmin(np.abs(E[cand] - efermi))]
    n_star = lo + int(j)
    if n_star < nocc:
        return float(E[j] - E[nocc - lo]), True, n_star
    return float(band_gap), False, n_star


def kset_around(points, d=0.02, n=1):
    """High-symmetry points plus a (2n+1)^3 cube of half-width d (crystal coords) around each: catches nearby extrema."""
    lab, pts = [], []
    g = np.linspace(-d, d, 2 * n + 1)
    for name, p in points.items():
        p = np.asarray(p, float)
        for i in g:
            for j in g:
                for k in g:
                    lab.append(name if (i == j == k == 0) else f'{name}{i:+.3f},{j:+.3f},{k:+.3f}')
                    pts.append(p + [i, j, k])
    return lab, np.array(pts)


def edge_character(calc, nb=None, eigenvalues=None, k_vbm=None, k_cbm=None, soc=True):
    """Orbital character of the band edges, for any material (no prior guess of the relevant orbital, unlike soc_gap(char=)).

    calc: a GPAW calculator whose k-points include the edges (a fixed_density run at the VBM/CBM k-points, or an SCF grid).
    Returns {'vbm': {'Te-p': w, ...}, 'cbm': {...}, 'k_vbm', 'k_cbm', 'gap'}: the weight of each (element, l) channel in the highest
    occupied and lowest empty (spinor, if soc) state, normalised to sum 1 over the channels. Comparing these between functionals (or
    GW) shows whether the band ORDER at the gap is the same: a band inversion swaps the VBM and CBM characters (dmchain.assess).
    eigenvalues: optional (1, nk, nb) scalar eigenvalues to use instead of the calculator's (GW-corrected bands)."""
    from gpaw.spinorbit import soc_eigenstates
    nel = int(round(calc.get_number_of_electrons()))
    syms = calc.atoms.get_chemical_symbols()
    if soc:
        n2 = nb or (nel // 2 + 12)
        kw = dict(n1=0, n2=n2)
        if eigenvalues is not None:
            kw['eigenvalues'] = np.asarray(eigenvalues)[:, :, :n2]
        bz = soc_eigenstates(calc, **kw)
        e = bz.eigenvalues(); nocc = nel

        def w_of(a, l):
            return np.asarray(bz.pdos_weights(a, _char_indices(calc.wfs.setups[a], l)).sum(-1))
    else:
        raise NotImplementedError('edge_character: scalar (soc=False) not implemented')
    vb, cb = e[:, nocc - 1], e[:, nocc]
    iv = int(np.argmax(vb)) if k_vbm is None else int(k_vbm)
    ic = int(np.argmin(cb)) if k_cbm is None else int(k_cbm)
    out = {'vbm': {}, 'cbm': {}}
    lname = 'spdf'
    for a, s in enumerate(syms):
        for l in sorted(set(calc.wfs.setups[a].l_j)):
            w = w_of(a, l)
            key = f'{s}-{lname[l]}'
            out['vbm'][key] = out['vbm'].get(key, 0.0) + float(w[iv, nocc - 1])
            out['cbm'][key] = out['cbm'].get(key, 0.0) + float(w[ic, nocc])
    for side in ('vbm', 'cbm'):
        tot = sum(out[side].values()) or 1.0
        out[side] = {k: v / tot for k, v in sorted(out[side].items())}
    out.update(k_vbm=iv, k_cbm=ic, gap=float(cb[ic] - vb[iv]))
    return out
