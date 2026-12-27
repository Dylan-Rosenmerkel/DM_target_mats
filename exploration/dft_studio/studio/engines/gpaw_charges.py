"""The part of a GPAW script that leaves density.npz, from which charges.py works out bonds and charges.

GPAW stores smooth stand-ins for the orbitals inside the sphere of every atom. For the density a bump on the nucleus makes up for the missing
electrons. The electron localisation function needs the true orbitals there: the sphere of a large atom reaches over the place where it meets its
neighbour, and with the smooth ones alone GaN would have 0.48 between its atoms instead of 0.32 (0.28 with norm-conserving pseudopotentials)."""

IMPORTS = [
    'from gpaw.core.atom_arrays import AtomArraysLayout',
    'from scipy.interpolate import CubicSpline',
    """
try:
    from gpaw.sphere.spherical_harmonics import Y, nablarlYL
except ImportError:                       # GPAW 25
    from gpaw.spherical_harmonics import Y, nablarlYL""",
]

SCRIPT = '''
# ---- density.npz, for bonds and charges: what the interface makes its pictures and the charge of every atom from
def free_atom(setup):
    """The valence density of the free atom (Angstrom, 1/Angstrom^3), with the bump near the nucleus that calc.dft adds too."""
    data = setup.data
    r = data.rgd.r_g
    n = sum(f * phi**2 for f, phi in zip(data.f_j, data.phit_jg)) / (4 * np.pi) + data.nct_g / (4 * np.pi) ** 0.5
    bump = data.create_compensation_charge_functions(0)[0]
    missing = sum(data.f_j) - data.rgd.integrate(n)
    return r * Bohr, (n + missing * bump / data.rgd.integrate(bump)) / Bohr**3


def around(place, radius, shape, cell):
    """Grid points within radius of an atom (fractions of the cell; bohr): their indices, vectors and distances."""
    N = np.array(shape)
    reach = np.ceil(radius * np.linalg.norm(np.linalg.inv(cell), axis=0) * N).astype(int) + 1
    near = np.rint(place * N).astype(int)
    points = near + np.stack(np.meshgrid(*[np.arange(-m, m + 1) for m in reach], indexing='ij'), -1).reshape(-1, 3)
    x = (points / N - place) @ cell
    r = np.linalg.norm(x, axis=1)
    use = r < radius
    return tuple((points[use] % N).T), x[use], np.maximum(r[use], 1e-6)


def waves(l_j, radial, r_g, x, r):
    """Partial waves of an atom at the points x: values [i, point] and gradients [i, point, 3]."""
    f, g = [], []
    for l, wave in zip(l_j, radial):
        part = CubicSpline(r_g[1:], wave[1:] / r_g[1:] ** l)
        for L in range(l**2, (l + 1) ** 2):
            y = Y(L, *x.T) * np.ones(len(r))
            slope = np.stack([s * np.ones(len(r)) for s in nablarlYL(L, x.T)], -1)
            f.append(part(r) * y)
            g.append((part(r, 1) / r * y)[:, None] * x + part(r)[:, None] * slope)
    return np.array(f), np.array(g)


def finer(grid, spacing, points):
    """A grid of this spacing (Angstrom) with about so many points at most, or the given one where that is as fine already."""
    new = grid.uniform_grid_with_grid_spacing(max(spacing, (atoms.get_volume() / points) ** (1 / 3)) / Bohr)
    return new if (new.size_c > grid.size_c).all() else None


def localisation():
    """The electron localisation function of the valence electrons (Becke and Edgecombe): 1 where electrons are paired, 0.5 in an even electron gas."""
    density = calc.dft.density
    density.update_ked(calc.dft.ibzwfs)
    smooth, kinetic = density.nt_sR.to_pbc_grid(), density.taut_sR.to_pbc_grid()
    fine = finer(smooth.desc, 0.12, 1e6)
    n, tau = (x.interpolate(grid=fine).gather() if fine else x.gather() for x in (smooth, kinetic))
    occupied = density.D_asii.gather(broadcast=True)
    places, setups = calc.dft.relpos_ac, list(calc.dft.setups)
    if world.rank > 0:
        return None
    parts = 2 if n.dims[0] == 2 else 1                                # spin directions; the first of four is the density when spins turn
    n, tau, cell = n.data[:parts].copy(), tau.data[:parts].copy(), smooth.desc.cell_cv
    K = [2j * np.pi * np.fft.fftfreq(m, 1 / m) * (np.arange(m) != m / 2) for m in n.shape[1:]]
    along = [np.fft.ifftn(np.fft.fftn(n, axes=(1, 2, 3)) * np.moveaxis(k[:, None, None], 0, i), axes=(1, 2, 3)).real for i, k in enumerate(K)]
    slope = np.einsum('isxyz,iv->svxyz', np.array(along), np.linalg.inv(cell).T)
    for a, setup in enumerate(setups):
        data, r_g, radius = setup.data, setup.data.rgd.r_g, max(setup.rcut_j)
        at, x, r = around(places[a], 2 * radius, n.shape[1:], cell)
        core, core_kinetic = (CubicSpline(r_g, c / (4 * np.pi) ** 0.5 / parts) for c in (data.nct_g, data.tauct_g))
        inside = r < radius
        true, stand_in = (waves(setup.l_j, w, r_g, x[inside], r[inside]) for w in (data.phi_jg, data.phit_jg))
        for s in range(parts):
            np.add.at(n[s], at, -core(r))                             # only the valence electrons
            np.add.at(tau[s], at, -core_kinetic(r))
            change = -(core(r, 1) / r)[:, None] * x
            dn, dtau = np.zeros((2, len(r)))
            for sign, (f, g) in ((1, true), (-1, stand_in)):
                D = occupied[a][s].real
                dn[inside] += sign * np.einsum('ij,ip,jp->p', D, f, f, optimize=True)
                dtau[inside] += sign * np.einsum('ij,ipv,jpv->p', D, g, g, optimize=True) / 2
                change[inside] += sign * 2 * np.einsum('ij,ip,jpv->pv', D, f, g, optimize=True)
            np.add.at(n[s], at, dn)
            np.add.at(tau[s], at, dtau)
            for v in range(3):
                np.add.at(slope[s, v], at, change[:, v])
    n = np.maximum(n, 1e-11)
    even = 0.3 * (3 * np.pi**2) ** (2 / 3) * parts ** (2 / 3) * (n ** (5 / 3)).sum(axis=0)
    excess = tau.sum(axis=0) - ((slope**2).sum(axis=1) / n).sum(axis=0) / 8
    return np.where(n.sum(axis=0) < 1e-6, 0, 1 / (1 + (excess / even) ** 2))


def with_bumps(spacing, points):
    """The smooth valence density (1/Angstrom^3) plus a bump on every nucleus for the electrons it lacks: numbers of [spin, x, y, z] on process 0.

    pseudo_densities() of GPAW does the same, but stops with an AssertionError when an atom at the border between two processes changes sides on
    the finer grid. Here one process adds all bumps."""
    density, setups = calc.dft.density, calc.dft.setups
    smooth = density.nt_sR.to_pbc_grid()
    fine = finer(smooth.desc, spacing, points)
    n = (smooth.interpolate(grid=fine) if fine else smooth.copy()).gather()
    occupied = density.D_asii.gather(broadcast=True)
    if n is None:
        return None
    spins = n.dims[0]
    missing = AtomArraysLayout([(spins, setup.Delta_iiL.shape[2]) for setup in setups]).empty()
    for a, setup in enumerate(setups):
        missing[a] = np.einsum('sij, ijL -> sL', occupied[a].real, setup.Delta_iiL)
        missing[a][: spins % 3, 0] += (setup.Delta0 + setup.Nv / (4 * np.pi) ** 0.5) / (spins % 3)
    setups.create_compensation_charges(n.desc, calc.dft.relpos_ac).add_to(n, missing)
    return n.data / Bohr**3


def charges():
    if not hasattr(calc.dft, 'density'):                               # GLLB-SC runs in the older code inside GPAW, which keeps its density in another form
        save(no_charges=True)
        return
    found, n = {}, with_bumps(0.1, 1.5e6)
    if n is not None:
        found['n'] = n[: len(n) % 3].sum(axis=0)
        if len(n) == 2:
            found['spin'] = n[0] - n[1]
    try:
        found['elf'] = localisation()
    except (AssertionError, NotImplementedError) as problem:           # no kinetic energy density for this kind of calculation
        print('No electron localisation function:', problem)
    datasets = list(calc.dft.setups)
    if world.rank == 0:
        for setup in datasets:
            found['r_' + setup.symbol], found['n_' + setup.symbol] = free_atom(setup)
        np.savez_compressed('density.npz', **{k: np.asarray(v, 'f4') for k, v in found.items()})


charges()
'''
