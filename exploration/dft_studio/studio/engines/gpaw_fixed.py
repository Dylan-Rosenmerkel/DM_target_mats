"""States at momenta outside the grid of the electron cycle, for functionals where GPAW alone gets them wrong. Shared by the GPAW scripts.

calc.fixed_density() solves for new momenta in the potential of the finished run. That is right for functionals with a potential of their own at
every point, and wrong for two groups:

TB09    is computed by the older code inside GPAW, which sets up the potential again from the density. TB09 also depends on the kinetic-energy
        density, which it does not have then, and the bands move by up to 0.7 eV without a warning. CARRIED moves the finished potential into a
        calculation of the newer code, which keeps it. The response needs it too: GPAW cannot read a file that the older code wrote with TB09.
hybrids need the exchange with every occupied state on the grid. GPAW would take the states of the new momenta instead. EXCHANGE hands it those
        of the finished run. Hybrids whose exchange has an infinite range need LONG_RANGE too: the interaction between grid points.

Both reproduce the energies of the electron cycle at common momenta (silicon: to 1e-3 meV)."""

import re

CARRIED = '''

def carried(calc, **kw):
    """The finished calculation `calc` of the older code inside GPAW as one of the newer code: the same potential, density and datasets.
    Its states are solved again in that potential. xc is only a label from here on: nothing computes a potential any more."""
    from gpaw.utilities import unpack_density, unpack_hermitian

    old, ham = calc, calc.hamiltonian
    whole = lambda x: np.array([ham.gd.collect(y, broadcast=True) for y in x])

    def matrices(parts, unpack):
        out = []
        for a, setup in enumerate(old.setups):
            x = np.zeros((nspin, setup.ni * (setup.ni + 1) // 2))
            if a in parts:
                x[:] = parts[a]
            parts.partition.comm.sum(x)
            out.append(np.array([unpack(y) for y in x]))
        return out

    V, n = whole(ham.vt_sG), whole(old.density.nt_sG)
    H, D = matrices(ham.dH_asp, unpack_hermitian), matrices(old.density.D_asp, unpack_density)
    name = ham.xc.get_setup_name()                            # the newer code has no functional called GLLBSC, only its datasets
    new = calculator(xc='PBE' if name == 'GLLBSC' else name, gpts=ham.gd.N_c, nbands=old.get_number_of_bands(), txt='carried.txt')
    new.create_new_calculation(atoms)
    dft = new.dft
    assert [s.ni for s in dft.setups] == [s.ni for s in old.setups], 'different datasets'
    for x, y in ((dft.potential.vt_sR, V), (dft.density.nt_sR, n)):
        x.scatter_from(y)
    for x, y in ((dft.potential.dH_asii, H), (dft.density.D_asii, D)):
        for a, z in x.items():
            z[:] = y[a]
    new = new.fixed_density(update_fermi_level=True, txt='carried.txt', **kw)
    if not kw:                                                # the same momenta: the energies must come out the same
        a, b = eigenvalues(old)[0], eigenvalues(new)[0]
        filled = int(np.ceil(nel / 2))
        miss = float(np.abs(a - b)[:, :, :filled].max())
        assert miss < 2e-3, f'the potential did not survive the move: energies differ by {miss:.4f} eV'
    return new
'''

EXCHANGE = '''

def fixed_density(calc, **kw):
    """calc.fixed_density() for a hybrid: states at new momenta, with the exchange of the occupied states of the finished run `calc`."""
    from gpaw.new.pw import hybrids

    Hybrid, source = hybrids.PWHybridHamiltonian, calc.dft.scf_loop.hamiltonian
    own = Hybrid.update_wave_functions, hybrids.truncated_coulomb
    calc.dft.ibzwfs.make_sure_wfs_are_read_from_gpw_file()
    source.update_wave_functions(calc.dft.ibzwfs)

    def keep(self, ibzwfs, forces=False):
        self.mypsits, self.nbzk = source.mypsits, source.nbzk
        self.devc = self.devv = self.evv = self.dekin = 0.0
        self.nupdates += 1
        for wfs in ibzwfs:                                    # nothing reads these, but they must exist
            if wfs._occ_n is None:
                wfs._occ_n = np.zeros(ibzwfs.nbands)

    Hybrid.update_wave_functions, hybrids.truncated_coulomb = keep, lambda *a, **k: source.coulomb
    try:
        out = calc.fixed_density(**kw)
        out.get_eigenvalues(kpt=0)                            # makes sure that the states are solved for before the exchange goes back
        return out
    finally:
        Hybrid.update_wave_functions, hybrids.truncated_coulomb = own
'''

LONG_RANGE = '''

def any_momentum():
    """The Coulomb interaction cut off at the edge of the k-point supercell, for momenta that are not on the grid as well. GPAW tabulates its
    Fourier transform on the grid. In between, the phase of the remaining momentum goes into the sum over the supercell."""
    from gpaw.hybrids.wstc import WignerSeitzTruncatedCoulomb as Coulomb

    own, tables = Coulomb.get_potential_new, {}

    def table(self, rest):
        x = np.stack(np.meshgrid(*[np.arange(n) / n for n in self.gd.N_c], indexing='ij'), -1)
        corners = np.indices((2, 2, 2)).reshape(3, 8).T
        r = np.array([np.linalg.norm((x - c) @ self.gd.cell_cv, axis=-1) for c in corners])
        near = r < r.min(axis=0) + 1e-6                       # a point on the edge belongs to several cells
        phase = sum(n * np.exp(-2j * np.pi * ((x - c) @ rest)) for n, c in zip(near, corners)) / near.sum(axis=0)
        return np.fft.fftn(np.fft.ifftn(self.K_Q) * phase).real

    def potential(self, pw):
        whole = np.rint(pw.kpt_c * self.nk_c)
        rest = pw.kpt_c * self.nk_c - whole
        if np.abs(rest).max() < 1e-8:
            return own(self, pw)
        key = (id(self), *np.round(rest, 9))
        if key not in tables:
            tables[key] = table(self, rest)
        G2, Q = 2 * pw.ekin_G, pw.indices_cG.T * self.nk_c + whole.astype(int)
        out = 4 * np.pi * (1 - np.exp(-G2 / (4 * self.a**2))) / G2
        inside = (np.abs(Q) < self.gd.N_c // 2).all(axis=1)
        out[inside] += tables[key][tuple(Q[inside].T)]
        return out

    Coulomb.get_potential_new = potential


any_momentum()
'''


def adapt(functional, text):
    """The body of a job script, changed where it asks for states at new momenta: (functions it needs, body)."""
    if functional.get('hybrid') and '.fixed_density(' in text:
        helpers = EXCHANGE + ('' if functional['id'].startswith('HSE') else LONG_RANGE)
        text = text.replace("calc.write('ground.gpw')", "calc.write('ground.gpw', 'all')")
        return helpers, re.sub(r'(\w+)\.fixed_density\(', r'fixed_density(\1, ', text)
    if (
        functional['id'] in ('TB09', 'GLLB-SC') and 'spin_orbit(calc)' in text
    ):  # which GPAW has for the newer code only
        return CARRIED, text.replace('spin_orbit(calc)', 'spin_orbit(carried(calc))')
    if functional['id'] == 'TB09' and any(x in text for x in ('.fixed_density(', 'calc.dft', "'gs.gpw'")):
        start = 'nspin = calc.get_number_of_spins()\n'
        if start not in text:
            raise ValueError('no ground state to take the potential from')
        return CARRIED, text.replace(
            start,
            start
            + 'calc = carried(calc)                                          # the same potential in the newer code of GPAW, for what follows\n',
            1,
        )
    return '', text
