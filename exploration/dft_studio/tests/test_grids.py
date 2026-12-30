"""How many k-points a calculation gets."""

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk
from ase.neighborlist import neighbor_list
from ase.spacegroup import crystal

from studio import builders, facets, grids
from studio import structures as S


@pytest.fixture(scope='module')
def references():
    """The crystals that a defect is compared with: silicon, and aluminium, which is a metal."""
    return builders.defect(bulk('Si', a=5.43), 'substitute', {'index': 0, 'element': 'Al', 'n': [1, 1, 1]})[
        1
    ]['references']


def test_the_crystals_of_the_elements_with_exact_exchange(references):
    """The time grows with the square of the number of momenta there, so they are as far apart as for any other run with a hybrid."""
    si, al = references['Si'], references['Al']
    assert grids.element_grid(si, False) == tuple(si['kpts']) and min(si['kpts']) >= 10
    coarse = grids.element_grid(si, True)
    apart = grids.reciprocal_lengths(si['structure']['cell']) / coarse
    assert max(coarse) <= 7 and apart.max() <= grids.WIDE * grids.ELEMENT + 1e-9
    # a metal needs them all
    assert al['metal'] and grids.element_grid(al, True) == tuple(al['kpts'])


def test_a_grid_that_is_coarse_already_stays(references):
    few = {**references['Si'], 'kpts': [2, 2, 2]}
    assert grids.element_grid(few, True) == (2, 2, 2)


CRYSTALS = {
    'copper': bulk('Cu', 'fcc', a=3.61),
    'iron': bulk('Fe', 'bcc', a=2.87),
    'magnesium': bulk('Mg', 'hcp', a=3.21, c=5.21),
    'gallium arsenide': bulk('GaAs', 'zincblende', a=5.65),
    'rutile': crystal(
        ('Ti', 'O'), [(0, 0, 0), (0.305, 0.305, 0)], spacegroup=136, cellpar=[4.59, 4.59, 2.96, 90, 90, 90]
    ),
}


def distances(at):
    """Of all pairs of atoms up to 5 Angstrom, with the elements, for one atom of each cell."""
    i, j, d = neighbor_list('ijd', at, 5.0)
    kind, count = np.unique(
        np.column_stack([np.sort(at.numbers[[i, j]], axis=0).T, np.round(d, 2)]), axis=0, return_counts=True
    )
    return kind, count / len(at)


@pytest.mark.parametrize('name', CRYSTALS)
@pytest.mark.parametrize('hkl', [(1, 1, 1), (1, 0, 0), (2, 1, 0), (2, 1, 1)])
def test_every_cell_behind_a_surface_holds_the_same_crystal(name, hkl):
    upright = S.oriented(CRYSTALS[name], hkl, tilted=True)
    ways = S.stacks(upright)
    kind, count = distances(upright)
    sizes = [len(s) for s in ways]
    assert ways[-1] == upright and sizes == sorted(set(sizes))
    for s in ways:
        assert np.allclose(s.cell[:2], upright.cell[:2]) and s.cell[2, 2] > 0
        assert len(s) / s.get_volume() == pytest.approx(len(upright) / upright.get_volume())
        same, often = distances(s)
        assert np.allclose(same, kind, atol=0.011) and np.allclose(often, count)


def test_the_cell_with_the_least_work():
    """An oblique face repeats straight above itself only after many layers, and a cell that leans needs few of them. Along the close-packed faces
    the upright cell is small and keeps the symmetry."""
    at = CRYSTALS['copper']
    found = {}
    for hkl in [(1, 1, 0), (2, 1, 0)]:
        u = S.oriented(at, hkl, tilted=True)
        k = grids.kgrid(u.cell[:], 0.2)
        s, n = grids.behind_surface(u, k, 0.2)
        # along the surface the grid of the slab, and across it no fewer points per length than in the upright cell
        assert n[:2] == tuple(k[:2]) and n[2] * s.cell[2, 2] >= k[2] * u.cell[2, 2] - 1e-6
        found[hkl] = len(u), len(s)
    assert found == {(1, 1, 0): (2, 2), (2, 1, 0): (10, 2)}


def test_layers_with_opposite_moments_are_not_the_same():
    """Iron layers whose moments point up and down in turn: half the cell would be a ferromagnet."""
    at = Atoms('Fe2', cell=[2.87, 2.87, 2.87], scaled_positions=[[0, 0, 0], [0.5, 0.5, 0.5]], pbc=True)
    assert [len(s) for s in S.stacks(at)] == [1, 2]
    at.set_initial_magnetic_moments([2, -2])
    assert [len(s) for s in S.stacks(at)] == [2]


def test_the_same_grid_in_the_plan_and_in_the_run():
    """The plan of a run on many faces, and a run on one of them."""
    at = CRYSTALS['copper']
    p = {'kpts': grids.kgrid(at.cell[:], 0.25), 'options': {'faces': '210', 'thickness': 8}}
    (x,) = facets.plan(S.to_dict(at), p)
    job = {'goal': 'slab', 'params': {'kpts': x['kslab']}, 'structure': x['slab']}
    assert len(x['bulk']['atoms']) < 10 and x['cells'] * len(x['bulk']['atoms']) == len(x['slab']['atoms'])
    assert grids.reference_grid(job, x['bulk'])[:2] == tuple(x['kbulk'][:2])
