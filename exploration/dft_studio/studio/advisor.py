"""Suggested settings for a crystal and a question, each with its reason, and warnings about combinations that give wrong physics.

This is the door to five modules, for all code that only wants the answers:
    kinds      what kind of crystal it is
    accuracy   cutoffs and smearing for the three levels of accuracy
    grids      k-points
    suggest    the settings that go with a crystal and a question
    checks     what is wrong with chosen settings"""

from .accuracy import HARD, PAW, QUALITY, RESPONSE, RYDBERG, STIFF, STRESS, cutoff_nc, from_dojo, rough
from .checks import validate
from .grids import (
    WIDE,
    different,
    keeping,
    kgrid,
    own_grids,
    reciprocal_lengths,
    reference_grid,
    spacing,
    tied,
    turns,
)
from .kinds import MAGNETIC, character, flat_axes, hollow
from .suggest import advise, suited

__all__ = [
    'HARD', 'MAGNETIC', 'PAW', 'QUALITY', 'RESPONSE', 'RYDBERG', 'STIFF', 'STRESS', 'WIDE', 'advise', 'character', 'cutoff_nc', 'different',
    'flat_axes', 'from_dojo', 'hollow', 'keeping', 'kgrid', 'own_grids', 'reciprocal_lengths', 'reference_grid', 'rough', 'spacing', 'suited',
    'tied', 'turns', 'validate',
]  # fmt: skip
