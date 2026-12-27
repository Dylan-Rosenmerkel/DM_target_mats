"""GPAW job script for quasiparticle energies: one-shot GW (G0W0).

The starting point can be any functional: what it used for exchange and correlation is found as the difference between the energy of a state and
its energy without that part (LOCAL in gpaw_full.py; the same as GPAW's own numbers to 1e-6 eV for PBE, van der Waals functionals and PBE+U).

gw() returns the part of calc.py that follows the shared header (see gpaw.py). SPIN_ORBIT is shared with gpaw_topology.py."""

import math

from .. import structures as S
from .gpaw_excited import PLANE, states_below
from .gpaw_full import FULL, HYBRID, LIGHT, LOCAL, nonlocal_potential

SPIN_ORBIT = '''

def spin_orbit(calc, n):
    """Spin-orbit coupling between the lowest n bands, H[k, 2n, 2n] in eV on the full grid (second variation, ZORA form).

    The bands with coupling are the eigenvalues of diag(e, e) + H at every k-point. With H at hand, corrected energies or another
    strength of the coupling need no new calculation. (soc_eigenstates(eigenvalues=...) would do that too, but gives energies that are
    740 times too large in GPAW 26.11.)"""
    kw = {'zora': True} if 'zora' in inspect.signature(soc_eigenstates).parameters else {}
    states = soc_eigenstates(calc, n2=n, **kw)
    E, V = np.asarray(states.eigenvalues()), np.asarray(states.eigenvectors())      # V[k, state, band and spin]
    H = np.einsum('kma,km,kmb->kab', V, E, V.conj(), optimize=True)
    to_ibz = calc.wfs.kd.bz2ibz_k
    for K in range(len(H)):
        H[K] -= np.diag(np.repeat(calc.get_eigenvalues(kpt=to_ibz[K])[:n], 2))
    return H
'''

GW = '''
# ---- the starting point must have a gap: GW corrects it, but cannot open one that is not there
if gap['metal'] or gap['gap'] < 0.02:
    raise ValueError(f"{XC} finds no band gap here (overlap {max(0.0, -gap['gap']):.2f} eV), and one-shot GW needs one to start from")
nocc = int(round(nel / 2))
FIRST, LAST = max(0, nocc - NV), nocc + NC                    # bands to correct: FIRST ... LAST - 1


# ---- the k-points to correct (every one on the grid, or those that matter for the gap)
if EVERY_K:
    points = list(range(len(k)))
else:
    direct = int(np.argmin(e[0, :, nocc] - e[0, :, nocc - 1]))
    points = sorted({int(np.argmax(e[0, :, nocc - 1])), int(np.argmin(e[0, :, nocc])), direct, int(np.argmin(np.linalg.norm(k, axis=1)))})

# ---- GW takes out the exchange and correlation of the functional and puts its own in, state by state. Both parts for the bands to correct
progress(1, 100, 'Exact exchange')
bare = energies_in(calc, 'null')[:, points][:, :, FIRST:LAST]     # all energies but exchange and correlation, and the Hubbard U
keep, calc.dft.pot_calc.xc = calc.dft.pot_calc.xc, create_functional('null', calc.dft.pot_calc.fine_grid)
fock = NonSelfConsistentHybridXCCalculator.from_dft_calculation(calc.dft, 'EXX', log=None)._calculate(calc.dft.ibzwfs, FIRST, LAST, points)[2]
calc.dft.pot_calc.xc = keep
calc.write('ground.gpw', 'all')

# ---- empty states: as many bands as there are plane waves below the cutoff of the response
progress(1, 100, f'Computing {BANDS} bands')
FULLBANDS(calc, BANDS)
calc.write('empty.gpw', 'all')
LIGHT

class Exchange:
    """What G0W0 asks for: the exchange and correlation of the functional, and the exact exchange, in Hartree [spin, k, band]."""

    def calculate(self, n1, n2, kpt_indices):
        assert (n1, n2, list(kpt_indices)) == (FIRST, LAST, points)
        return (eigenvalues(calc)[0][:, points][:, :, FIRST:LAST] - bare) / 27.211386245988, fock / 27.211386245988


# ---- G0W0:  E = e + Z <n| Sigma(e) - v_xc |n>,  Sigma = i G W
# 'WS': the bare Coulomb interaction is cut off at the edge of the k-point supercell, as in the exchange part. In silicon this gives with
# 4 x 4 x 4 points what the usual treatment of q = 0 does not reach with 8 x 8 x 8.
if world.rank == 0:                                           # left over from an earlier run, perhaps with other settings
    shutil.rmtree('qcache_gw', ignore_errors=True)
world.barrier()
gw = G0W0('empty.gpw', filename='gw', bands=(FIRST, LAST), kpts=points, ecut=ECUT_GW, ecut_extrapolation=EXTRAPOLATE, integrate_gamma='WS', **FREQUENCIES)
gw.exx_vxc_calculator = Exchange()
for iq in range(gw.nqpts):                                    # one momentum at a time
    progress(2 + iq, gw.nqpts + 4, f'Screened interaction, momentum {iq + 1} of {gw.nqpts}')
    gw.calculate(qpoints=[iq])
r = gw.calculate()
qp, start, Z = (np.asarray(r[x])[0] for x in ('qp', 'eps', 'Z'))
shift = qp - start                                           # eV
names = {int(np.argmax(e[0, :, nocc - 1])): 'valence band top', int(np.argmin(e[0, :, nocc])): 'conduction band bottom'}
out = {'bands': [FIRST, LAST], 'nocc': nocc, 'ecut': ECUT_GW, 'empty_bands': int(gw.nbands), 'extrapolated': EXTRAPOLATE, 'every_k': EVERY_K, 'points': []}
for i, ik in enumerate(points):
    out['points'].append({'index': ik, 'k': k[ik].tolist(), 'name': names.get(ik, ''), 'dft': start[i].tolist(), 'gw': qp[i].tolist(), 'Z': Z[i].tolist(),
                          **{x: np.asarray(r[x])[0, i].tolist() for x in ('vxc', 'exx', 'sigma')}})
if EXTRAPOLATE:                                               # what the largest cutoff alone would have given
    alone = qp + Z * (np.asarray(r['sigma_eskn'])[-1, 0] - np.asarray(r['sigma'])[0])
    opening = lambda x: x[:, nocc - FIRST:].min() - x[:, :nocc - FIRST].max()
    out['gap_change_extrapolation'] = float(opening(qp) - opening(alone))

# ---- from the corrected states to all bands
# A weight Z outside 0 ... 1 means that the self-energy has a pole near this state (deep valence bands, where plasmons can be excited): its
# energy cannot be trusted and is not used.
good = (Z > 0.4) & (Z < 1.05)
out['bad'] = [[points[i], FIRST + int(n)] for i, n in zip(*np.nonzero(~good))]
m = nocc - FIRST
if not (good[:, m - 1].all() and good[:, m].all()):
    raise ValueError('the self-energy has a pole at the band edges themselves (Z = %s): one-shot GW gives no sound answer here' % np.round(Z[:, m - 1:m + 1], 2).tolist())


def line(x, y):
    """Straight line through the shifts, held constant outside the energies that were computed."""
    slope, middle = np.polyfit(x - x.mean(), y, 1) if np.ptp(x) > 0.2 else (0.0, y.mean())
    return lambda v: middle + slope * (np.clip(v, x.min(), x.max()) - x.mean())


filled = line(start[:, :m][good[:, :m]], shift[:, :m][good[:, :m]])
empty = line(start[:, m:][good[:, m:]], shift[:, m:][good[:, m:]])
miss = np.where(good, shift - np.concatenate([filled(start[:, :m]), empty(start[:, m:])], axis=1), 0.0)      # what the lines miss at each k-point
out['fit'] = {'valence': float(np.sqrt(np.mean(miss[:, :m] ** 2))), 'conduction': float(np.sqrt(np.mean(miss[:, m:] ** 2)))}
table = np.zeros((*KPTS, LAST - FIRST))
if EVERY_K:                                                   # ... on the full grid, to interpolate between the k-points
    for q, ik in zip(calc.get_bz_k_points(), calc.wfs.kd.bz2ibz_k):
        table[tuple(np.round(q * KPTS).astype(int) % KPTS)] = miss[ik]


def corrected(x, kpts):
    """GW energies of the DFT states with energies x[spin, k, band]: the shift is a line in energy, plus what the line misses, interpolated in k.
    They keep the order of the states, so two of them may have changed places."""
    y = np.concatenate([x[..., :nocc] + filled(x[..., :nocc]), x[..., nocc:] + empty(x[..., nocc:])], axis=-1)
    at = (np.asarray(kpts) % 1).T * np.array(KPTS)[:, None]
    for n in range(LAST - FIRST):
        y[:, :, FIRST + n] += map_coordinates(table[..., n], at, order=1, mode='grid-wrap')
    return y


exact = corrected(e, k)[:, :, :LAST]
if not EVERY_K:                                               # where the correction itself was computed, use it
    for i, ik in enumerate(points):
        exact[0, ik, FIRST:LAST] = np.where(good[i], qp[i], exact[0, ik, FIRST:LAST])
save(gw=out, gap_dft=gap, gap=edges(np.sort(exact, axis=-1), k, nel, fermi_level(calc), 2))
'''

PATH = """
# ---- the bands along the standard path, before and after
progress(98, 100, 'Bands along the path')
fresh = GPAW('ground.gpw', txt=None, parallel={{'domain': 1}})
path = atoms.cell.bandpath({path}npoints={npoints})
x, ticks, labels = path.get_linear_kpoint_axis()
b = fresh.fixed_density(kpts=path.kpts, symmetry='off', nbands=LAST + {more}, convergence={{'bands': LAST + {converged}}}, txt='bands.txt')
ep = np.array([[b.get_eigenvalues(kpt=i)[:LAST + {converged}] for i in range(len(path.kpts))]])
states = corrected(ep, path.kpts)
eg = np.sort(states, axis=-1)
axis = {{'x': x.tolist(), 'ticks': [[float(a), str(l)] for a, l in zip(ticks, labels)], 'kpts': path.kpts.tolist()}}
save(bands_dft=dict(axis, e=ep[:, :, :LAST].tolist(), electrons_per_band=2), bands=dict(axis, e=eg[:, :, :LAST].tolist(), electrons_per_band=2),
     gap_path_dft=edges(ep, path.kpts, nel, fermi_level(calc), 2), gap_path=edges(eg, path.kpts, nel, fermi_level(calc), 2))
"""

COUPLED = """
# ---- spin-orbit coupling on top
H = spin_orbit(b, LAST + {converged})
two = lambda y: np.linalg.eigvalsh(H + np.array([np.diag(np.repeat(v, 2)) for v in y[0]]))[None]
eg2, ep2 = two(states), two(ep)                               # H is in the order of the states
RESULTS['gap_scalar'] = RESULTS['gap']                         # the grid has no coupling, the path does
save(gap=None, bands_soc=dict(axis, e=eg2[:, :, :2 * LAST].tolist(), electrons_per_band=1), gap_path_scalar=RESULTS['gap_path'], gap_path_dft_scalar=RESULTS['gap_path_dft'],
     gap_path=edges(eg2, path.kpts, nel, fermi_level(calc), 1), gap_path_dft=edges(ep2, path.kpts, nel, fermi_level(calc), 1))
"""


def plan(p, volume):
    """Sizes of a GW run: cutoff of the response (eV) and the bands it uses."""
    o = p.get('options') or {}
    cut = float(o.get('ecut_gw') or {'quick': 80, 'standard': 150, 'tight': 250}.get(p.get('quality'), 150))
    waves = volume * (cut / PLANE) ** 1.5 / (6 * math.pi**2)
    return cut, math.ceil(1.15 * waves) + 8


def size(at, p):
    """Plane waves in the screened interaction; a run uses as many bands."""
    return states_below(at.get_volume(), plan(p, at.get_volume())[0])


def seconds(at, p, npw, nv, nk):
    """Time on one core after the ground state: all bands, the screened interaction at every momentum, and the self-energy of the chosen states, which
    sums over all k-points and bands. The constants (ns) come from runs on Si and GaAs."""
    o, ng, K = p.get('options') or {}, size(at, p), math.prod(p['kpts'])
    pair = 35 * npw * math.log2(max(npw, 2))
    states = int(o.get('nv') or 4) + int(o.get('nc') or 4)
    points = min(nk, 3) if o.get('points') == 'edges' else nk
    cutoffs = 2 if o.get('extrapolate', True) else 1
    t = 3 * nk * npw**3  # diagonalisation
    t += nk * K / 4 * nv * ng * (pair + 2 * ng**2)  # response, with symmetry
    t += points * K * states * ng * (pair + 10 * cutoffs * ng**2)  # self-energy
    return t * 1e-9 * (10 if o.get('frequencies') == 'full' else 1)


def memory(at, p, npw, nk, cores):
    """GB that GW needs besides the ground state."""
    ng, full = size(at, p), (p.get('options') or {}).get('frequencies') == 'full'
    return (nk * ng * npw * 16 + (150 if full else 6) * ng**2 * 16 * cores) / 1e9


def gw(p, s, o, f, c):
    import numpy as np

    cut, bands = plan(p, abs(np.linalg.det(np.array(s['cell'], float))))
    nv, nc = int(o.get('nv') or 4), int(o.get('nc') or 4)
    soc = bool(p.get('soc'))
    full = o.get('frequencies') == 'full'
    more, converged = (c.nsoc, c.nsoc - 6) if soc else (8, 2)
    settings = (
        f'\n\n# ---- GW settings\nNV, NC = {nv}, {nc}                                # filled and empty bands to correct\n'
        f'ECUT_GW = {cut:g}                              # plane waves in the screened interaction, eV\n'
        f'BANDS = {bands}                                # empty states included\n'
        f'EXTRAPOLATE = {bool(o.get("extrapolate", True))}                        # to infinite cutoff, from three cutoffs\n'
        f'EVERY_K = {o.get("points") != "edges"}                          # correct every k-point of the grid, or only the band edges\n'
        + (
            "FREQUENCIES = {'frequencies': {'type': 'nonlinear', 'domega0': 0.025, 'omega2': 10.0}}    # the full frequency dependence\n"
            if full
            else "FREQUENCIES = {'ppa': True}                    # plasmon-pole model for the frequency dependence\n"
        )
    )
    path = S.path_arguments(S.from_dict(s), o.get('path'))
    text = (
        c.ground('100', forces=False)
        + settings
        + (SPIN_ORBIT if soc else '')
        + FULL
        + (HYBRID if c.hybrid else '')
        + LOCAL
    )
    many = GW.replace('FULLBANDS', 'full_bands_of_hybrid' if c.hybrid else 'full_bands')
    if nonlocal_potential(f, p):
        text += LIGHT
        many = many.replace('LIGHT\n', "light(calc, energies_in(calc, 'PBE'))\n")
    text += many.replace('LIGHT\n', '')
    text += PATH.format(path=path, npoints=int(o.get('npoints') or 120), more=more, converged=converged)
    if soc:
        text += COUPLED.format(converged=converged)
    return text
