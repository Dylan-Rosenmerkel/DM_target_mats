"""Material-agnostic energy-loss function W(q+G, w) = -Im[eps^-1_GG(q, w)] from GPAW RPA (local fields), for DM rates.

Generalises dft/SrSn2As2/gpaw_elf_q.py. A handful of q-points of the ground-state k-grid gives the loss function at every q+G inside
the response cutoff (|q+G| up to sqrt(2 m ECUT)), in many directions; shells of |q+G| are then averaged into a table ELF(|k|, w)
that rates.py can integrate (via dmtargets.reference_elf-style interpolation).

Two shell-averaging conventions (they differ where the loss function is anisotropic or sharply peaked):
  'elf'  : < -Im eps^-1_GG >_shell                         (ours: the direction average of the loss itself, the quantity an
                                                           isotropic DM velocity distribution samples)
  'eps'  : -Im[ 1 / <eps_eff>_shell ],  eps_eff = 1/(eps^-1)_GG (with LF) or eps_GG (no LF)   (DarkELF's tables, arXiv:2101.08275)

    from dftkit.gpaw_elf import ground_state, elf_at_q, shell_table

Lorentzian broadening (point integration, eta) puts tails of strong higher-energy transitions just above the gap: for Si it
raised the 1 MeV DM rate vs DarkELF by 2.8x / 4.3x / 7.1x for eta = 0.05 / 0.1 / 0.2 eV (-> ~1.3 at eta -> 0), while omega > 5 eV
was unaffected. Near-threshold work: tetrahedron integration, or extrapolate eta -> 0.
"""
import os
import sys

import numpy as np

HA, BOHR = 27.211386, 0.529177


def ground_state(atoms, gpw, xc='PBE', kpts=(8, 8, 8), ecut=500, nbands=70, txt=None, communicator=None):
    """Ground state with nbands converged bands (iterative eigensolver), written with wavefunctions (mode='all') for the response code (gpw=None: not
    written). TB09 works here because the response only needs wavefunctions/eigenvalues from the file.
    communicator=gpaw.mpi.serial_comm runs the ground state redundantly on every MPI rank: GPAW's response code needs a calculator whose
    wfs live on one process (pair.py asserts calc.wfs.world.size == 1) and then parallelises the response over the world itself."""
    from gpaw import GPAW, PW, FermiDirac, Mixer, KohnShamConvergenceError
    from dftkit.gpaw_gap import XC
    # Bands for the response come from the iterative eigensolver (nbands + a buffer in the SCF, convergence on the first nbands), not from
    # diagonalize_full_hamiltonian: the dense H/S of ~10^4 plane waves per k (ZrTe5, 500 eV) needs ~5 GB per rank and was OOM-killed on
    # 16 GB with 4 ranks, serial or k-parallel (2026-12-04).
    from gpaw.mpi import serial_comm
    probe = GPAW(mode=PW(ecut), xc=XC.get(xc, xc), kpts={'size': (1, 1, 1)}, txt=None, communicator=serial_comm)
    probe.initialize(atoms.copy())
    nocc = int(round(probe.wfs.nvalence)) // 2
    del probe
    if nbands < nocc + 32:                        # SrSn2As2 15-atom cell (2026-11-04): 70 bands < 72 occupied = no conduction bands
        print(f'[ground_state] nbands {nbands} too few for {nocc} occupied bands: using {nocc + 32}', flush=True)
        nbands = nocc + 32
    nb_scf = nbands + max(8, nbands // 10)        # unconverged buffer bands above the converged ones
    for attempt in range(2):     # TB09 SCF for Si converges unreliably with the default mixer: retry gently
    # TB09 density target 1e-5, not 1e-7: ZrTe5 (2026-12-03) settled to 1e-10 eV in energy by cycle ~50 while the density residual kept
    # bouncing between 1e-6 and 5e-6 for 25+ cycles (the TB09 c-parameter feedback); 1e-7 is never met, and GPAW would run to maxiter
    # (~20 h) and then retry. Band energies at a 1e-5 density residual are converged far below 1 meV.
    # 2026-12-04: the ZrTe5 response ground state (ecut 500, 0.05 eV, same mixer as validate) went down to 10^-4.6 at cycle 38 and then
    # climbed back to 10^-3.95 by cycle 47 (same limit cycle as the 0.01 eV run): 1e-4 is the practical floor of the TB09 loop here, so
    # the TB09 target is 1e-4. Total energy and eigenstate residuals were converged (eig residual 10^-5 to 10^-6); the response is
    # scissored to the measured gap anyway.
    # 2026-12-04 23:45 UTC: with 82 bands the ZrTe5 step 1 cycled between 10^-3.0 and 10^-3.85 for 40 cycles (never 1e-4): target 3e-4.
    # Probable root cause: libxc built without --disable-fhc (GPAW warns: 'SCF calculations might not converge'); rebuilding libxc is
    # the real fix (open item in HANDOFF).
        a = atoms.copy()
        # TB09 step 1 copies validate (GPAW default mixer, 0.05 eV smearing), which converged ZrTe5 to 10^-5.5 in 48 cycles. Tried and
        # failed on ZrTe5 (2026-12-04): default mixer at 0.01 eV (stuck near 10^-4), Pulay beta 0.05 at 0.01 eV (10^-2.3) and at 0.05 eV
        # (10^-1.4 at cycle 25 vs 10^-2.5 for validate).
        kw = dict(mixer=Mixer(beta=0.05, nmaxold=5, weight=50.0), maxiter=600) if attempt else {}
        if communicator is not None:
            kw['communicator'] = communicator
        tb09 = str(xc).lower() == 'tb09'
        a.calc = GPAW(mode=PW(ecut), xc=XC.get(xc, xc), kpts={'size': kpts, 'gamma': True}, occupations=FermiDirac(0.05 if tb09 else 0.01), nbands=nb_scf,
                      convergence={'density': 3e-4 if tb09 else 1e-7, 'bands': nbands}, txt=txt if (txt or gpw is None) else gpw.replace('.gpw', f'{"_retry" if attempt else ""}.txt'), **kw)
        try:
            a.get_potential_energy()
            if tb09:
                # TB09 in two steps. ZrTe5 (41 meV gap, 2026-12-04) at 0.01 eV smearing never converged: occupations near the Fermi level
                # flip from cycle to cycle and, through the TB09 c parameter, move the whole potential (density error stuck at 10^-2.3 for
                # 30 cycles with beta 0.05; 10^-3.9 with the default mixer). At 0.05 eV (as in validate) it converges; continuing from
                # that density at 0.01 eV (sharp occupations for the response) then takes a few cycles (Si test: 3).
                a.calc.parameters['maxiter'] = 60          # set() refuses maxiter; parameters is read when the SCF is re-initialised
                a.calc.set(occupations=FermiDirac(0.01))
                try:
                    a.get_potential_energy()
                except KohnShamConvergenceError:
                    print('[ground_state] TB09 did not converge at 0.01 eV smearing: keeping 0.05 eV', flush=True)
                    a.calc.parameters['maxiter'] = 600
                    a.calc.set(occupations=FermiDirac(0.05))
                    a.get_potential_energy()
            from dftkit.gpaw_gap import sane
            if not sane(a.calc, a):                   # TB09 Si 12^3 'converged' to E = -736000 eV (2026-10-18)
                raise KohnShamConvergenceError('unphysical state')
            break
        except KohnShamConvergenceError:
            if attempt:
                raise
    if gpw is not None:
        a.calc.write(gpw, mode='all')
    return a.calc


def make_mgga_gpw_readable(path):
    """TB09 (any meta-GGA) .gpw written by the legacy calculator lacks density.ked and hamiltonian.mgga_potential, which the gpaw.new
    reader requires for MGGA, so GPAW(path) fails ('AttributeError: ked'). The response code needs only wave functions, eigenvalues,
    occupations and PAW data, so zero arrays of the right shape are added (the file is rewritten in place). After this the response
    can restart from the saved ground state instead of redoing a TB09 SCF of hours (ZrTe5: ~4 h, lost at every container reset)."""
    from ase.io.ulm import Reader, Writer, NDArrayReader
    r = Reader(path)
    if 'ked' in r.density.keys():
        r.close(); return False
    tmp = path + '.tmp'
    w = Writer(tmp, tag=r.get_tag())

    def cp(rr, ww, name):
        for key, value in rr._data.items():
            if isinstance(value, NDArrayReader):
                value = value.read()
            if isinstance(value, Reader):
                child = ww.child(key); cp(value, child, name + '.' + key)
                if name + '.' + key == '.density':
                    child.write(ked=np.zeros_like(value.density.read() if isinstance(value.density, NDArrayReader) else value.density))
                if name + '.' + key == '.hamiltonian':
                    child.write(mgga_potential=np.zeros_like(value.potential.read() if isinstance(value.potential, NDArrayReader) else value.potential))
            else:
                ww.write(key, value)
    cp(r, w, '')
    w.close(); r.close()
    os.replace(tmp, path)
    return True


def _diag_epsinv(df, q_c, xc_kernel='RPA', direction='x'):
    """Diagonals of v^1/2 chi v^1/2 (= eps^-1_GG - 1, local fields) and of v^1/2 chi0 v^1/2 (no local fields), one frequency at a
    time. Same algebra as GPAW's Chi0DysonEquations.calculate_vchi_symm, but GPAW's version holds chi0 three times over (the
    stored chi0, a copy, and a separate output vchi_wGG): with chi0_wGG = 4.3 GB plus the 2 GB ground state that was OOM on 16 GB
    for ZrTe5's low-symmetry q (2026-12-05). Here chi0 is transformed in place and only diagonals are kept: ~one chi0 of memory.
    Returns (qpd, omega in Ha, d_wG, d0_wG) gathered over frequencies."""
    from gpaw.response.dyson import DysonEquation
    dyson = df.get_chi0_dyson_eqs(q_c=q_c, xc=xc_kernel)
    chi0 = dyson.chi0
    chi0_wGG = chi0.body.get_distributed_frequencies_array()       # no .copy(): chi0 is discarded after this q
    if chi0.qpd.optical_limit:
        d_v = dyson._normalize(direction)
        W_w = dyson.wblocks.myslice
        chi0_wGG[:, 0] = np.dot(d_v, chi0.chi0_WxvG[W_w, 0])
        chi0_wGG[:, :, 0] = np.dot(d_v, chi0.chi0_WxvG[W_w, 1])
        chi0_wGG[:, 0, 0] = np.dot(d_v, np.dot(chi0.chi0_Wvv[W_w], d_v).T)
    Kxc_GG = dyson.xc_kernel(chi0.qpd, chi0_wGG=chi0_wGG) if dyson.xc_kernel else None
    v_G, K_GG = dyson.get_coulomb_scaled_kernel(Kxc_GG=Kxc_GG)
    sqrtv_G = v_G ** 0.5
    nw, nG = chi0_wGG.shape[0], chi0_wGG.shape[1]
    d0 = np.empty((nw, nG), complex); d = np.empty((nw, nG), complex)
    for w in range(nw):
        A = chi0_wGG[w]
        A *= sqrtv_G * sqrtv_G[:, np.newaxis]                    # v^1/2 chi0 v^1/2, in place
        d0[w] = np.diagonal(A)
        d[w] = np.diagonal(DysonEquation(A, A @ K_GG).invert())   # [1 - A K]^-1 A
    return chi0.qpd, np.asarray(chi0.wd.omega_w), dyson.wblocks.all_gather(d), dyson.wblocks.all_gather(d0)


def scissor_eigenvalues(calc, delta_eV):
    """Rigid scissor applied to the calculator itself: every unoccupied band (index >= N_el/2) moves up by delta_eV. At finite q the
    response only uses band energies and density matrix elements, so this equals GPAW's `eshift`, but it also works with tetrahedron
    integration (where GPAW refuses eshift). Insulators only (fixed band count below the gap). Returns the number of k points shifted."""
    nv = int(round(calc.get_number_of_electrons())) // 2
    n = 0
    for kpt in calc.wfs.kpt_u:
        kpt.eps_n[nv:] += delta_eV / HA
        n += 1
    return n


def elf_at_q(gpw, q_list, ecut=100.0, eshift=None, eta=0.1, nbands=None, omegamax=60.0, txt='elf_q.txt', integrationmode='point integration',
             xc_kernel='RPA', cache=None, cache_meta=None):
    """For each q (crystal coords of the gs grid): |q+G| vectors (1/A), omega grid (eV), loss with and without local fields,
    and eps_GG (no LF) / 1/(eps^-1)_GG (LF) diagonals for the 'eps' averaging convention.

    cache: directory for one .npz per q (written as soon as that q is done). A restarted run (container reset) reloads the q points
    whose file exists and whose stored settings equal cache_meta (dict of scalars), and computes only the rest."""
    from gpaw.response.df import DielectricFunction
    from gpaw.mpi import world
    df = DielectricFunction(calc=gpw, frequencies={'type': 'nonlinear', 'domega0': 0.05, 'omega2': 10.0, 'omegamax': omegamax},
                            ecut=ecut, eta=eta, nbands=nbands, intraband=False, eshift=eshift, txt=txt,
                            integrationmode=integrationmode)   # 'tetrahedron integration': no Lorentzian tails
    meta = {k: f'{float(v):.4g}' if isinstance(v, (int, float, np.floating)) else str(v) for k, v in (cache_meta or {}).items()}   # 4 digits: a re-run SCF moves eshift by ~1e-6 eV
    if cache and world.rank == 0:
        os.makedirs(cache, exist_ok=True)
    out = []
    # DMT_Q_PER_PROCESS=N: exit with code 75 after N newly computed q (all saved) so dmchain relaunches in a fresh process. ZrTe5
    # (chi0 4.3 GB) was OOM-killed on the 2nd q of a process even with every per-q object freed (2026-12-05): a fresh process per q
    # starts from the bare ground state every time.
    qmax = int(os.environ.get('DMT_Q_PER_PROCESS', '0') or 0) if cache else 0
    newq = 0
    for n, q_c in enumerate(q_list):
        f = os.path.join(cache, f'q{n:04d}.npz') if cache else None
        if f and os.path.exists(f):
            try:
                z = np.load(f, allow_pickle=False)
                same = all(str(z['meta_' + k]) == str(v) for k, v in meta.items()) and np.allclose(z['q_c'], q_c)
                if same:
                    out.append(f)                               # loaded at the end: 15 MB per q would pile up while chi0 is alive
                    continue
            except Exception:                                   # noqa: BLE001  (truncated file from a kill: recompute this q)
                pass
        # d = eps^-1_GG - 1 (LF), d0 = chi0 term (no LF; eps_GG = 1 - d0 in RPA); xc_kernel 'RPA' or a TDDFT kernel ('ALDA')
        qpd, om_ha, d, d0 = _diag_epsinv(df, np.asarray(q_c, float), xc_kernel=xc_kernel)
        qG = qpd.get_reciprocal_vectors(add_q=True) / BOHR                    # 1/A
        om = om_ha * HA
        epsinv = 1.0 + d; eps_nolf = 1.0 - d0
        b = dict(q_c=np.asarray(q_c, float), qG=qG, omega=om, elf=-np.imag(epsinv), elf0=-np.imag(1.0 / eps_nolf),
                 eps_lf=1.0 / epsinv, eps_nolf=eps_nolf)
        out.append(f if f else b)
        newq += 1
        if f:
            if world.rank == 0:
                np.savez(f + '.tmp.npz', **b, **{'meta_' + k: v for k, v in meta.items()})
                os.replace(f + '.tmp.npz', f)
            world.barrier()
        # free this q's response objects before the next q allocates its own: ZrTe5 (chi0_wGG 4.3 GB) was OOM-killed right after every
        # q (2026-12-05), because `inv` (and GPAW's cached chi0 inside it) was still alive while the next q built a new one
        del d, d0, qpd, epsinv, eps_nolf
        getattr(df, '_chi0cache', {}).clear()               # GPAW keeps the last chi0 for reuse at the same q; never reused here
        import gc; gc.collect()
        try:                                                # hand freed heap pages back to the OS: without this glibc keeps them and the
            import ctypes; ctypes.CDLL('libc.so.6').malloc_trim(0)   # resident size creeps up q by q (ZrTe5 OOM after 12 q, 2026-12-05)
        except OSError:
            pass
        if qmax and newq >= qmax and n + 1 < len(q_list):
            world.barrier()
            print(f'[elf_at_q] {newq} q done in this process: exiting (75) for a fresh one', flush=True)
            sys.exit(75)
    keys = ('q_c', 'qG', 'omega', 'elf', 'elf0', 'eps_lf', 'eps_nolf')
    def _load(o):
        if not isinstance(o, str):
            return o
        z = np.load(o, allow_pickle=False)
        return {k: z[k] for k in keys}
    return [_load(o) for o in out]


def shell_table(blocks, k_edges, convention='elf', lf=True):
    """Average over |q+G| shells (k_edges in 1/A). Returns k centres, omega, ELF[k, w] (NaN where a shell is empty), counts."""
    om = blocks[0]['omega']
    nk = len(k_edges) - 1
    acc = np.zeros((nk, len(om)), complex); cnt = np.zeros(nk, int)
    for b in blocks:
        k = np.linalg.norm(b['qG'], axis=1); idx = np.digitize(k, k_edges) - 1
        if convention == 'elf':
            val = (b['elf'] if lf else b['elf0']).T                          # [G, w]
        else:
            val = (b['eps_lf'] if lf else b['eps_nolf']).T
        for g in np.where((idx >= 0) & (idx < nk))[0]:
            acc[idx[g]] += val[g]; cnt[idx[g]] += 1
    with np.errstate(invalid='ignore', divide='ignore'):
        mean = acc / cnt[:, None]
        elf = mean.real if convention == 'elf' else -np.imag(1.0 / mean)
    elf[cnt == 0] = np.nan
    return 0.5 * (k_edges[1:] + k_edges[:-1]), om, elf, cnt
