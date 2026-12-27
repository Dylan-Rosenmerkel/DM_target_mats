"""How many k-points a calculation gets."""

import pytest
from ase.build import bulk

from studio import builders, grids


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
