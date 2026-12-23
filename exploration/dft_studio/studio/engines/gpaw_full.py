"""Many empty bands at once, faster. Shared by the scripts of gpaw_gw.py and gpaw_transport.py.

calc.diagonalize_full_hamiltonian() sets up H between plane waves by applying the potential to one plane wave after another: two Fourier
transforms for every row. But the matrix is known at once, <G|V|G'> = V(G - G'), from a single transform. That halves the time for Bi2Te3 (2500
plane waves, 307 bands) and takes a quarter of the time for silicon. The older code inside GPAW, which still computes TB09, also finds all bands
where only the lowest are wanted. The energies stay the same to 1e-12 eV. With other versions GPAW does it its own way.

LOCAL and LIGHT are for functionals whose potential is not local; gpaw_excited.py and gpaw_migdal.py use them too.

Hybrids have no such matrix: HYBRID first solves without their exact exchange and then sets up the whole Hamiltonian between those bands."""

FULL = '''

def full_bands(calc, n):
    """The lowest n bands at every k-point, by exact diagonalisation."""
    from inspect import signature
    known = lambda f, *names: list(signature(f).parameters) == list(names)
    if hasattr(calc, '_wfs_dft'):                             # calc.wfs would go on showing the states from before
        calc._wfs_dft = None, None

    def potential(V, G):
        """The matrix V(G' - G) of a potential V on the grid, for the plane waves with the indices G[3, plane wave]."""
        V, size = np.fft.fftn(V) / V.size, np.array(V.shape)[:, None]
        return np.array([V[tuple((G - G[:, i:i + 1]) % size)] for i in range(G.shape[1])])

    if getattr(calc, 'old', True):                            # the older code, which still computes some functionals
        from gpaw.old.wavefunctions.pw import PWWaveFunctions as holder
        name, own = 'hs', holder.hs
        if not known(own, 'self', 'ham', 'q', 's', 'md') or calc.wfs.bd.comm.size > 1:
            return calc.diagonalize_full_hamiltonian(nbands=n)

        def matrices(self, ham, q=-1, s=0, md=None):
            if ham.xc.type == 'MGGA' and np.any(ham.xc.dedtaut_sG[s]):
                return own(self, ham, q, s, md)
            N, dv, size = self.gd.N_c.prod(), self.gd.dv, len(self.pd.Q_qG[q])
            H = potential(ham.vt_sG[s], np.array(np.unravel_index(self.pd.Q_qG[q], self.gd.N_c))) * (dv / N)
            H.flat[::size + 1] += 0.5 * dv / N * self.pd.G2_qG[q]
            S = np.zeros_like(H)
            S.flat[::size + 1] = dv / N
            P, first = self.pt.expand(q), 0                   # projectors [plane wave, atom and channel]
            for a in self.pt.my_atom_indices:
                dO = self.setups[a].dO_ii
                p = P[:, first:first + len(dO)]
                first += len(dO)
                H += (p.conj() @ (unpack_hermitian(ham.dH_asp[a][s]) / N**2)) @ p.T
                S += (p.conj() @ (dO / N**2)) @ p.T
            return H, S

        from gpaw.utilities import unpack_hermitian
        options = {'expert': True}                            # only the bands that are wanted
    else:
        try:
            from gpaw.new.pw import fulldiag as holder
        except ImportError:
            return calc.diagonalize_full_hamiltonian(nbands=n)
        name, own, options = 'pw_matrix', holder.pw_matrix, {}
        if not known(own, 'pw', 'pt_aiG', 'dH_aii', 'dS_aii', 'vt_R', 'dedtaut_R', 'comm'):
            return calc.diagonalize_full_hamiltonian(nbands=n)

        def matrices(pw, pt_aiG, dH_aii, dS_aii, vt_R, dedtaut_R, comm):
            if comm.size > 1:
                return own(pw, pt_aiG, dH_aii, dS_aii, vt_R, dedtaut_R, comm)
            size, G = pw.shape[0], np.asarray(pw.indices_cG)
            H, S = [holder.create_distribution(size, size, comm, -1, 1).matrix(complex) for _ in range(2)]
            H.data[:] = potential(vt_R.data, G) * pw.dv
            if dedtaut_R is not None:                         # meta-GGA: half the gradient, times this potential, times the gradient
                K = pw.reciprocal_vectors()
                H.data += 0.5 * pw.dv * (K @ K.T) * potential(dedtaut_R.data, G)
            S.data[:] = 0
            H.data.flat[::size + 1] += pw.dv * pw.ekin_G
            S.data.flat[::size + 1] += pw.dv
            pt_aiG._lazy_init()
            P, first = pt_aiG._lfc.expand(), 0                # projectors [plane wave, atom and channel]
            for a, dH_ii in dH_aii.items():
                p = P[:, first:first + len(dH_ii)]
                first += len(dH_ii)
                H.data += (p.conj() @ dH_ii) @ p.T
                S.data += (p.conj() @ dS_aii[a]) @ p.T
            return H, S

    setattr(holder, name, matrices)
    try:
        calc.diagonalize_full_hamiltonian(nbands=n, **options)
    finally:
        setattr(holder, name, own)
'''

HYBRID = '''

def full_bands_of_hybrid(calc, n):
    """The lowest n bands of a hybrid at every k-point: the bands without exact exchange, mixed so that the whole Hamiltonian is diagonal.
    The exchange is that of the finished run. Its filled states come out the same as far as these n bands can describe them."""
    from functools import partial

    dft, hybrid = calc.dft, calc.dft.scf_loop.hamiltonian
    dft.ibzwfs.make_sure_wfs_are_read_from_gpw_file()
    hybrid.update_wave_functions(dft.ibzwfs)                  # the occupied states, before others take their place
    full_bands(calc, n)
    apply = partial(hybrid.apply, dft.potential.vt_sR, dft.potential.dedtaut_sR, dft.ibzwfs, dft.density.D_asii)
    for wfs in dft.ibzwfs.zero_padded_iter():
        wfs.subspace_diagonalize(apply, partial(dft.potential.deltaH, spin=wfs.spin), wfs.psit_nX.new())
    dft.ibzwfs.calculate_occs(dft.scf_loop.occ_calc, dft.density.nvalence + dft.density.charge)
'''

LOCAL = '''

def energies_in(calc, functional):
    """<psi|H|psi> of every state (eV) [spin, k, band], with the Hamiltonian of another functional ('null': none at all) at the density of `calc`.
    No Hubbard U. The states and their number stay those of `calc`."""
    from gpaw.new.xc import create_functional

    dft, U = calc.dft, [s.hubbard_u for s in calc.setups]
    own = dft.pot_calc.xc
    dft.pot_calc.xc = create_functional(functional, dft.pot_calc.fine_grid)
    for s in calc.setups:
        s.hubbard_u = None
    try:
        V = dft.pot_calc.calculate(dft.density)[0]
    finally:
        dft.pot_calc.xc = own
        for s, u in zip(calc.setups, U):
            s.hubbard_u = u
    dft.ibzwfs.make_sure_wfs_are_read_from_gpw_file()
    out = np.zeros((nspin, len(calc.get_ibz_k_points()), calc.get_number_of_bands()))
    for wfs in dft.ibzwfs:
        psi, x = wfs.psit_nX, out[wfs.spin, wfs.k]
        assert psi.desc.comm.size == 1 and wfs.band_comm.size == 1, 'the k-points are shared between the processes, nothing else'
        x[:] = psi.norm2('kinetic')
        for n in range(len(x)):
            x[n] += (np.abs(psi[n].ifft(grid=V.vt_sR.desc.new(dtype=complex)).data) ** 2 * V.vt_sR[wfs.spin].data).sum() * V.vt_sR.desc.dv
        for a, P in wfs.P_ani.items():
            x += np.einsum('ni,ij,nj->n', P.conj(), V.dH_asii[a][wfs.spin], P).real
    dft.ibzwfs.kpt_comm.sum(out)
    return out * 27.211386245988
'''

LIGHT = '''

def light(calc, local):
    """Correct how light of long wavelength couples to the states of a functional with a nonlocal part (exact exchange, Hubbard U, kinetic-energy
    density). GPAW takes the dipole <a|r|b> as <a|p|b> / (E_a - E_b), which holds for a local potential only. The nonlocal part shifts the
    energies much like a scissor does, so the differences of the energies without it belong there: `local` [spin, k, band].
    Silicon, HSE06: the response at zero momentum then continues the one at finite momenta; without this it is 37 % too small."""
    from gpaw.response.pair import ActualPairDensityCalculator as Pairs

    own, to_ibz, e = Pairs.calculate_optical_pair_density_head, np.asarray(calc.get_bz_to_ibz_map()), eigenvalues(calc)[0]

    def head(self, n, m_m, kpt1, kpt2, block=False):
        true, near = [x[kpt1.s, to_ibz[kpt1.K], n] - x[kpt2.s, to_ibz[kpt2.K], np.asarray(m_m)] for x in (e, local)]
        ratio = np.divide(near, true, out=np.ones_like(true), where=np.abs(true) > 1e-6)
        return own(self, n, m_m, kpt1, kpt2, block) / np.maximum(ratio, 0.4)[:, None]      # no less: the local energies may have no gap at all

    Pairs.calculate_optical_pair_density_head = head
'''


def meta_gga(functional, p):
    """Whether a functional uses the kinetic-energy density and has a potential that acts on it."""
    return (
        functional['group'] == 'Meta-GGA'
        or bool(functional.get('meta'))
        or any(x.startswith('MGGA') for x in p.get('xc') or [])
    )


def nonlocal_potential(functional, p):
    """Whether the potential of a functional acts on more than the density at a point."""
    return bool(
        functional.get('hybrid') or p.get('U') and functional.get('needs_U') or meta_gga(functional, p)
    )


def with_light(functional, p, text, bands=None):
    """A job script that computes a response from the file gs.gpw, made right for functionals with a nonlocal part: (functions it needs, script).
    bands: how many a hybrid has to compute first; other functionals have them already."""
    if not nonlocal_potential(functional, p):
        return '', text
    write = "calc.write('gs.gpw', 'all')"
    if text.count(write) != 1:
        raise ValueError('the script writes no ground state for the response')
    more = "light(calc, energies_in(calc, 'PBE'))                       # the response needs more than GPAW does by itself for this functional\n"
    if functional.get('hybrid'):
        more = (
            f"progress(1, 100, 'Empty bands with exact exchange')\nfull_bands_of_hybrid(calc, {bands})\n"
            + more
        )
    return (FULL + HYBRID if functional.get('hybrid') else '') + LOCAL + LIGHT, text.replace(
        write, more + write
    )
