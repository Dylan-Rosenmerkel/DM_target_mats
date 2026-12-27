/* The words of the subject, each with a plain explanation, for the guide and the search. */

export const GLOSSARY = {
  functional:
    'The recipe for the part of the electron-electron interaction that nobody knows exactly (exchange and correlation). The main choice that decides how accurate a result is.',
  cutoff:
    'The largest kinetic energy of the plane waves that build the electron states. Higher is finer and slower. The energy goes down steadily as it grows.',
  'k-points':
    'Sample points in momentum space. A crystal is infinite; the grid stands for all the momenta an electron can have. Small cells and metals need many.',
  gap: 'The energy between the highest filled and the lowest empty state. Zero for a metal.',
  pseudopotential:
    'Replaces the nucleus and the inner electrons by a smooth potential that acts the same on the outer electrons. One file per element.',
  scf: 'Self-consistent field: density gives potential, potential gives new states, states give a new density. Repeated until nothing changes.',
  smearing:
    'Blurs which states are filled, so that a coarse k-point grid still works for metals. Too much changes the physics.',
  'spin-orbit':
    'Couples the spin of an electron to its motion near the nucleus. Splits bands; large for heavy elements such as Pb, Bi, Te.',
  'loss function':
    'Im(−1/ε): how readily the crystal takes energy ω at momentum q from a passing charge, including the screening by all other electrons. Dark-matter scattering rates are integrals over it.',
  relax: 'Moving the atoms downhill until the forces vanish.',
  phonon: 'One quantum of a crystal vibration.',
  supercell:
    'Several copies of the unit cell treated as one bigger cell, for example to hold a single defect.',
  'effective mass':
    'How heavy an electron seems when it moves in the crystal: from the curvature of its band. Light means mobile.',
};
