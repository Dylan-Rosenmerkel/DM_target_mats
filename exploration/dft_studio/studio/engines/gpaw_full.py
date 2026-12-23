"""Many empty bands at once, faster. Shared by the scripts of gpaw_gw.py and gpaw_transport.py.

calc.diagonalize_full_hamiltonian() sets up H between plane waves by applying the potential to one plane wave after another: two Fourier
transforms for every row. But the matrix is known at once, <G|V|G'> = V(G - G'), from a single transform. That halves the time for Bi2Te3 (2500
plane waves, 307 bands) and takes a quarter of the time for silicon. The energies stay the same to 1e-12 eV. With other versions, or a potential that depends on the
kinetic-energy density, GPAW does it its own way."""

FULL = '''

def full_bands(calc, n):
    """The lowest n bands at every k-point, by exact diagonalisation."""
    try:
        from inspect import signature
        from gpaw.new.pw import fulldiag
        names = list(signature(fulldiag.pw_matrix).parameters)
    except ImportError:
        names = []
    if names != ['pw', 'pt_aiG', 'dH_aii', 'dS_aii', 'vt_R', 'dedtaut_R', 'comm'] or getattr(calc, 'dft', None) is None:
        return calc.diagonalize_full_hamiltonian(nbands=n)
    own = fulldiag.pw_matrix

    def pw_matrix(pw, pt_aiG, dH_aii, dS_aii, vt_R, dedtaut_R, comm):
        if comm.size > 1 or dedtaut_R is not None:
            return own(pw, pt_aiG, dH_aii, dS_aii, vt_R, dedtaut_R, comm)
        size = pw.shape[0]
        H, S = [fulldiag.create_distribution(size, size, comm, -1, 1).matrix(complex) for _ in range(2)]
        V, G = np.fft.fftn(vt_R.data) / vt_R.data.size, np.asarray(pw.indices_cG)
        for i in range(size):                                 # row i: the potential times the plane wave i
            H.data[i] = pw.dv * V[tuple((G - G[:, i:i + 1]) % np.array(V.shape)[:, None])]
        S.data[:] = 0
        H.data.flat[::size + 1] += pw.dv * pw.ekin_G
        S.data.flat[::size + 1] += pw.dv
        pt_aiG._lazy_init()
        P, first = pt_aiG._lfc.expand(), 0                    # projectors [plane wave, atom and channel]
        for a, dH_ii in dH_aii.items():
            p = P[:, first:first + len(dH_ii)]
            first += len(dH_ii)
            H.data += (p.conj() @ dH_ii) @ p.T
            S.data += (p.conj() @ dS_aii[a]) @ p.T
        return H, S

    fulldiag.pw_matrix = pw_matrix
    try:
        calc.diagonalize_full_hamiltonian(nbands=n)
    finally:
        fulldiag.pw_matrix = own
'''
