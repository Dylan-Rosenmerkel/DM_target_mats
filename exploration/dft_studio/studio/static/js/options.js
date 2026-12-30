/* The options of every kind of calculation: name, usual value, what it does, and when it applies. */
import { goal } from './state.js';

/* Options that only some goals have: [key, label, default, hint, kind]. An empty field means "use the default". */
export const GOAL_OPTIONS = {
  bands: [
    ['npoints', 'Points along the path', 120, 'More points give smoother lines.'],
    ['empty', 'Empty bands', 12, 'How many bands above the gap are computed.'],
    ['path', 'Path', '', 'Leave empty for the standard path. Example: GXWKGL', 'text'],
    [
      'film',
      'Squeeze and stretch the crystal',
      'none',
      'A slider on the result page shows how the bands and the gap follow.',
      'menu',
      [
        ['none', 'No'],
        ['volume', 'In all directions'],
        ['c', 'Along z only'],
        ['plane', 'Along x and y only'],
        ['shape', 'Along z at fixed volume'],
      ],
    ],
    ['film_reach', 'Largest change of length (%)', 4, 'In both directions.'],
  ],
  dos: [
    ['width', 'Broadening (eV)', 0.05, 'Each state becomes a Gaussian of this width.'],
    ['emax', 'Highest energy above the gap (eV)', 10, ''],
  ],
  relax: [
    [
      'learn',
      'Learn the forces on the way',
      true,
      'A model learns from every answer of DFT and does the steps between them. DFT decides when the atoms are at rest. Two to four times faster for crystals with many free atoms.',
      'check',
    ],
    ['max_steps', 'Most steps', 60, ''],
  ],
  eos: [
    ['npoints', 'Number of volumes', 7, ''],
    ['range', 'Largest change of length', 0.04, '0.04 means from −4 % to +4 %.'],
  ],
  optics: [
    [
      'gap_target',
      'True gap (eV)',
      '',
      'If you know it: empty bands are shifted so that the gap becomes this value. DFT gaps are too small.',
    ],
    ['scissor', 'Or: shift of the empty bands (eV)', '', 'Overrides the line above.'],
    [
      'momenta',
      'Loss function at every momentum',
      false,
      'What dark matter and fast electrons meet. The Rate Lab then needs no model for the momentum, and gives rates that change through the day.',
      'check',
    ],
    [
      'reach',
      'Largest momentum (1/Å)',
      8,
      'One keV is 0.51 per Å. The smooth waves of the program miss the ripples close to the atoms: in silicon the result is 3 % too high at 4 to 5 per Å, 11 % at 5 to 6 and 30 % at 6 to 7.',
    ],
    [
      'between',
      'Distance of the momenta (1/Å)',
      '',
      'Empty: 0.26, for a metal 0.18. Half of it takes about 60 times as long.',
    ],
    ['eta', 'Broadening (eV)', 0.1, ''],
    ['omegamax', 'Highest frequency (eV)', 60, ''],
    ['nbands', 'Number of bands', '', 'Empty: chosen from the number of atoms.'],
    ['all_bands', 'Use all bands', false, 'Most accurate, slowest.', 'check'],
    [
      'q_steps',
      'Finite momentum',
      '',
      'Steps on the k-point grid along the first reciprocal vector, for example 1 2 3. Gives the loss function at finite q, which heavy dark matter needs.',
      'list',
    ],
  ],
  phonons: [
    [
      'supercell',
      'Supercell',
      '',
      'Repeats of the cell. The push of one atom should have died out at its edge, about 10 Å away. Sound suffers first when it is too small.',
      'list',
    ],
    ['displacement', 'Displacement (Å)', 0.02, ''],
  ],
  heat: [
    [
      'supercell',
      'Supercell',
      '',
      'Repeats of the cell. The push of one atom should have died out at its edge, about 10 Å away.',
      'list',
    ],
    [
      'volumes',
      'Sizes with vibrations',
      3,
      'Three are enough up to a few hundred degrees. Five take almost twice as long and follow the crystal to higher temperatures.',
      'menu',
      [
        [3, 'Three'],
        [5, 'Five'],
      ],
    ],
    ['displacement', 'Displacement (Å)', 0.02, 'How far one atom is pushed.'],
    ['max_steps', 'Most relaxation steps', 40, 'At each size, where symmetry leaves the atoms free to move.'],
  ],
  conduct: [
    [
      'supercell',
      'Supercell',
      '',
      'Repeats of the cell. The push of one atom should have died out at its edge, about 10 Å away.',
      'list',
    ],
    [
      'reach',
      'Reach of a collision (Å)',
      '',
      'Atoms farther apart than this do not take part in the same collision. Empty: up to the third neighbours.',
    ],
    [
      'snapshots',
      'Shaken crystals',
      '',
      'Crystals in which every atom is moved at once. Empty: as many as the symmetry of the crystal asks for.',
    ],
    [
      'minutes',
      'Longest time for the collisions (min)',
      60,
      'After the forces are known, collisions are summed over finer and finer meshes. They stop earlier when the answer stays the same.',
    ],
    ['displacement', 'Displacement of one atom (Å)', 0.02, 'For the vibrations.'],
    ['kick', 'Displacement of all atoms (Å)', 0.03, 'In the shaken crystals.'],
    ['max_steps', 'Most relaxation steps', 40, 'Where symmetry leaves the atoms free to move.'],
  ],
  elastic: [['strain', 'Strain amplitude', 0.006, 'Small enough to stay in the linear range.']],
  slab: [['relax', 'Relax the atoms first', false, 'Surfaces with cut bonds rebuild. Slower.', 'check']],
  dots: [
    [
      'relax',
      'Relax the atoms',
      true,
      'The atoms at the surface start from a guess, so leave this on unless they come from a finished run.',
      'check',
    ],
    [
      'levels',
      'Method for the levels',
      'auto',
      'Plane waves are accurate. Atomic orbitals take a fraction of the time and put the gap of silicon dots 0.2 eV too high.',
      'menu',
      [
        ['auto', 'Suggested: by the number of atoms'],
        ['waves', 'Plane waves'],
        ['orbitals', 'Atomic orbitals'],
      ],
    ],
    [
      'relax_in',
      'Method for the relaxation',
      'auto',
      'Atomic orbitals are several times faster. In Si₁₀H₁₆ the gap comes out 0.02 eV off with them.',
      'menu',
      [
        ['auto', 'Suggested: orbitals, waves for hybrids and meta-GGAs'],
        ['orbitals', 'Atomic orbitals'],
        ['waves', 'Plane waves'],
      ],
    ],
    ['empty', 'Empty levels', '', 'How many are calculated. Empty: a third of the atoms of the dot.'],
    [
      'scatter',
      'Steps at finite momentum',
      false,
      'What a dark-matter particle or a fast electron can do to a single dot, for the Rate Lab. Needs as many empty levels as the dot has atoms.',
      'check',
    ],
    ['max_steps', 'Most relaxation steps', 60, 'A run that needs more stops and says so.'],
    ['npoints', 'Points along the path', 30, 'For the bands of a film. They are smooth, so few will do.'],
  ],
  ribbon: [
    [
      'relax',
      'Relax the atoms',
      true,
      'Bonds at an edge shrink by a few per cent, which changes the gap.',
      'check',
    ],
    [
      'edge_moments',
      'Magnetic edges',
      false,
      'Tries both edges pointing the same way, opposite ways, and no moments, and keeps the lowest. Three runs instead of one.',
      'check',
    ],
    ['max_steps', 'Most relaxation steps', 60, ''],
    ['npoints', 'Points along the bands', 61, 'More points give smoother lines.'],
  ],
  interface: [
    [
      'relax',
      'Relax the atoms first',
      false,
      'Matters when the bond lengths of the two sides differ.',
      'check',
    ],
  ],
  defect: [
    [
      'eps_static',
      'Static dielectric constant of the crystal',
      '',
      'For the image-charge correction. Si 11.7, GaAs 12.9.',
    ],
    [
      'relax',
      'Relax the atoms around the defect',
      true,
      'Needed for real levels: neighbours move by 0.1 Å or more.',
      'check',
    ],
  ],
  barrier: [
    [
      'learn',
      'Learn the forces on the way',
      true,
      'A model learns from every answer of DFT and does most of the steps. DFT still decides when the pass is found. Several times faster.',
      'check',
    ],
    [
      'pictures',
      'Pictures between start and end',
      5,
      'Odd numbers put one near the middle. More for winding ways.',
    ],
    [
      'aside',
      'Let the atom leave the straight line',
      false,
      'Finds detours. Slower, because the symmetry is given up. Already on where the straight line is seldom the best.',
      'check',
    ],
    [
      'swing',
      'Vibrations at the start and on the pass',
      true,
      'For the number of attempts per second, and to test the pass.',
      'check',
    ],
    [
      'dense',
      'Heights again with more k-points',
      'metals',
      '',
      'choice',
      [
        [
          'metals',
          'For metals',
          'Two or three energies more at the end. Without them the barrier in a metal can be off by 0.1 eV.',
        ],
        ['always', 'Always', 'Also shows how much the k-points matter in an insulator.'],
        ['never', 'Never', 'The barrier belongs to the k-points of the search.'],
      ],
    ],
  ],
  dynamics: [
    ['temperature', 'Temperature (K)', 300, ''],
    [
      'picoseconds',
      'Length (ps)',
      2,
      'After the warm-up. 2 ps show how the atoms swing; diffusion needs 10 and more.',
    ],
    [
      'supercell',
      'Repeats of the cell',
      '',
      'Leave empty for about 9 Å in every direction. Larger cells hold longer waves.',
      'list',
    ],
    [
      'ensemble',
      'Contact with a heat bath',
      'bath',
      '',
      'choice',
      [
        ['bath', 'Yes', 'Keeps the average temperature. The usual choice.'],
        ['alone', 'No', 'The energy stays the same instead, which also tests the time step.'],
      ],
    ],
    [
      'learn',
      'Learn the forces on the way',
      true,
      'DFT is asked only where the atoms do something new, and checks the result at the end. Without it, DFT does every step.',
      'check',
    ],
    ['target', 'Allowed error of the learned forces (%)', 10, 'DFT is asked earlier when this is small.'],
    ['step', 'Time step (fs)', '', 'Leave empty: 2 fs for silicon, 0.5 fs with hydrogen.'],
    ['settle', 'Warm-up (ps)', 0.5, 'Left out of all averages.'],
    ['seed', 'Start number', 1, 'Another number gives another random start, for a second opinion.'],
  ],
  tddft: [
    [
      'kernels',
      'Theory',
      ['RPA', 'ALDA'],
      'Computing several costs little: they share the expensive part. Only the Bethe-Salpeter equation adds much time.',
      'pick',
      [
        ['RPA', 'RPA', 'Electrons respond to the average field only. The baseline.'],
        [
          'ALDA',
          'TDDFT, local kernel',
          'Good for molecules, plasmons and energy loss at finite momentum. No excitons in crystals.',
        ],
        ['LR', 'TDDFT, long-range kernel', 'Cheap excitons for semiconductors. Needs the true gap.'],
        ['Bootstrap', 'TDDFT, bootstrap kernel', 'Like the one above, with its strength found by itself.'],
        [
          'BSE',
          'Bethe-Salpeter (excitons)',
          'The reference for absorption edges and excitons. Small cells only.',
        ],
      ],
    ],
    [
      'momenta',
      'Loss function at every momentum',
      false,
      'For dark-matter rates without a momentum model, and for rates that change with direction through the day. One response calculation per k-point.',
      'check',
    ],
    [
      'states',
      'Molecules: list this many excited states',
      0,
      'One by one, including dark ones, with the orbitals they connect. 0 switches it off.',
    ],
    [
      'gap_target',
      'Crystals: true gap (eV)',
      '',
      'Empty bands are shifted so that the gap becomes this value.',
    ],
    [
      'eta',
      'Broadening (eV)',
      0.1,
      'Its tail reaches below real transitions: use 0.05 or less for rates close to the threshold.',
    ],
    ['omegamax', 'Highest energy (eV)', '', 'Empty: 60 for crystals, 40 for molecules.'],
    [
      'ecut_resp',
      'Response cutoff (eV)',
      '',
      'Sets the largest momentum stored and how finely the electrons can screen. Empty: 60.',
    ],
    [
      'empty_energy',
      'Empty bands up to (eV)',
      '',
      'Above the bottom of the potential. Empty: 60 for crystals, 25 for molecules.',
    ],
    ['alpha', 'Strength of the long-range kernel', '', 'Empty: from the dielectric constant.'],
    ['bse_valence', 'BSE: filled bands', 4, ''],
    ['bse_conduction', 'BSE: empty bands', 4, ''],
    [
      'bse_ecut',
      'BSE: cutoff of the attraction (eV)',
      '',
      'Leave empty: 100 eV, less in large cells. In LiF the binding falls by 0.15 eV from 100 to 200 eV.',
    ],
    ['q_list', 'Quantum ESPRESSO: momenta (1/Å)', '0.1 0.3 0.6', 'One run each.', 'list'],
    ['q_dir', 'Quantum ESPRESSO: direction', '1 0 0', '', 'list'],
    ['lanczos', 'Quantum ESPRESSO: Lanczos steps', 600, 'More steps resolve sharper lines.'],
  ],
  plasmon: [
    [
      'lines',
      'Directions of momentum',
      2,
      '1 to 3: the shortest ones that differ. Each takes half as many response calculations as there are k-points along it.',
    ],
    [
      'eta',
      'Broadening (eV)',
      0.2,
      'Taken off again from the widths. Wider hides the steps of a coarse grid.',
    ],
    ['omegamax', 'Highest energy (eV)', 60, ''],
    ['ecut_resp', 'Response cutoff (eV)', '', 'How finely the electrons can screen. Empty: 60.'],
    ['empty_energy', 'Empty bands up to (eV)', '', 'Above the bottom of the potential. Empty: 60.'],
  ],
  dfpt: [
    [
      'qgrid',
      'Momentum grid',
      '',
      'Vibrations are computed on this grid and interpolated between. 1 1 1 gives only the long waves: infrared and dielectric constants.',
      'list',
    ],
    [
      'fields',
      'Electric fields and Born charges',
      true,
      'For materials with a gap. Switch off for metals.',
      'check',
    ],
    ['tr2_ph', 'Convergence limit', 1e-14, '', 'sci'],
    ['mixing', 'Mixing', 0.7, 'Lower it if the response does not converge.'],
  ],
  tc: [
    [
      'qgrid',
      'Momentum grid',
      '2 2 2',
      'Vibrations and their coupling are computed on this grid. The suggestion follows the size of the cell.',
      'list',
    ],
    [
      'fermi_factor',
      'Fermi surface: how many times more k-points',
      3,
      'In each direction. Raise it if the coupling still depends on the width of the Fermi surface.',
    ],
    ['tr2_ph', 'Convergence limit', 1e-14, '', 'sci'],
    ['mixing', 'Mixing', 0.7, 'Lower it if the response does not converge.'],
  ],
  wannier: [
    [
      'bands',
      'Which bands',
      'valence',
      '',
      'choice',
      [
        [
          'valence',
          'Filled bands',
          'One orbital per bond or lone pair. Always works for a material with a gap.',
        ],
        [
          'frontier',
          'Bands around the gap',
          'Atomic-like orbitals that describe filled and lowest empty bands. This is the tight-binding model.',
        ],
      ],
    ],
    [
      'wkpts',
      'Grid for the orbitals',
      '',
      'Empty: from the k-points above. 6 6 6 or more for smooth bands in small cells.',
      'list',
    ],
    ['orbitals', 'Draw the orbitals', true, 'Stores them for the 3D viewer.', 'check'],
    [
      'num_wann',
      'Number of orbitals',
      '',
      'Empty: from the elements (s and p shells, d for transition metals).',
    ],
    [
      'start',
      'Start from',
      'atoms',
      'For the bands around the gap. The filled bands alone always start from the states themselves.',
      'choice',
      [
        ['atoms', 'Orbitals of the atoms', 'The valence orbitals of every atom. Works in almost every case.'],
        [
          'bands',
          'The states themselves',
          'Picks the points in space where the states differ most (SCDM). For bonds and electrons between the atoms.',
        ],
      ],
    ],
    [
      'keep',
      'Shape',
      '',
      '',
      'choice',
      [
        ['', 'As small as possible', 'Maximally localised orbitals, the usual choice.'],
        [
          'yes',
          'Like the atoms',
          'Stops early, so that every orbital stays on its atom with its symmetry. Bands between the k-points are a little less exact.',
        ],
      ],
    ],
    [
      'projections_text',
      'Own starting orbitals',
      '',
      'Empty: as chosen above. Otherwise in the notation of Wannier90, for example Si:sp3',
      'text',
    ],
    ['skip', 'Lowest bands to leave out', 0, 'For semicore states far below the others.'],
    [
      'froz_max',
      'Exact up to (eV)',
      '',
      'Above the highest filled state. Bands below this energy are reproduced exactly. Empty: 3 eV above the gap, less where free waves of the vacuum begin.',
    ],
    ['npoints', 'Points along the path', 100, ''],
  ],
  edges: [
    [
      'wkpts',
      'Grid for the orbitals',
      '',
      'Empty: from the k-points above. A finer grid gives better bands between its points; 10 or more for a layer, 6 or more for a crystal.',
      'list',
    ],
    [
      'froz_max',
      'Exact up to (eV)',
      '',
      'Above the highest filled state. Bands below this energy are reproduced exactly. Empty: 3 eV above the gap, less where free waves of the vacuum begin.',
    ],
    ['skip', 'Lowest bands to leave out', 0, 'For semicore states far below the others.'],
  ],
  transport: [
    [
      'spacing',
      'First mesh (1/bohr)',
      0.04,
      'Distance between its points. It is refined by itself near the band edges, or the Fermi level of a metal.',
    ],
    [
      'window',
      'Energies beyond the band edges (eV)',
      1,
      'More is needed only for very high doping or temperature.',
    ],
    [
      'nbands',
      'States at every k-point',
      '',
      'The basis for the bands in between. Empty: enough for a few meV.',
    ],
  ],
  migdal: [
    [
      'gap_target',
      'True gap (eV)',
      '',
      'Moves the empty bands up. The chance falls with the fourth power of the energy, so the gap matters.',
    ],
    ['w_max', 'Highest energy (eV)', 40, 'More needs more empty bands, and the time grows with them.'],
    ['nbands', 'Number of bands', '', 'Empty: enough for the highest energy.'],
    [
      'k_screen',
      'Screening up to (1/Å)',
      4.5,
      'Waves up to this momentum rearrange around the ion. The field itself is treated without a limit.',
    ],
    ['eta', 'Broadening of the screening (eV)', 0.3, ''],
  ],
  berry: [
    [
      'wkpts',
      'Grid for the orbitals',
      '',
      'Empty: from the k-points above. A finer grid gives better curvature between its points; 10 or more for a layer, 6 or more for a crystal.',
      'list',
    ],
    [
      'froz_max',
      'Exact up to (eV)',
      '',
      'Above the highest filled state. Bands below this energy are reproduced exactly. Empty: 3 eV above the gap, less where free waves of the vacuum begin.',
    ],
    ['skip', 'Lowest bands to leave out', 0, 'For semicore states far below the others.'],
    [
      'spacing',
      'Mesh for the spin current (1/bohr)',
      '',
      'Distance between its points. Empty: 0.01 for a crystal, 0.005 for a layer. The page shows the uncertainty that is left.',
    ],
    [
      'reach',
      'Distance of exact momenta (1/bohr)',
      '',
      'Curvature and spin come from exact states at these momenta and, in between, from a small matrix around the nearest one. Empty: 0.1 for a crystal, 0.08 for a layer.',
    ],
  ],
  gw: [
    [
      'points',
      'What to correct',
      'all',
      '',
      'choice',
      [
        ['all', 'The whole band structure', 'Every k-point of the grid, with interpolation between them.'],
        [
          'edges',
          'Only the gap',
          'Band edges and Γ. Several times faster; the rest of the bands follows a straight line in energy.',
        ],
      ],
    ],
    [
      'frequencies',
      'Screening at each frequency',
      'ppa',
      '',
      'choice',
      [
        [
          'ppa',
          'Plasmon-pole model',
          'One pole stands for all plasmons. Good for semiconductors and insulators.',
        ],
        [
          'full',
          'Full frequency dependence',
          'No model. Ten times slower or more; use it to check the model once.',
        ],
      ],
    ],
    ['ecut_gw', 'Cutoff of the screened interaction (eV)', '', 'Empty: 80, 150 or 250, by accuracy level.'],
    [
      'extrapolate',
      'Extrapolate to infinite cutoff',
      true,
      'From three cutoffs, computed together.',
      'check',
    ],
    ['nv', 'Filled bands to correct', 4, 'Counted down from the gap.'],
    ['nc', 'Empty bands to correct', 4, 'Counted up from the gap.'],
    ['npoints', 'Points along the path', 120, ''],
    ['path', 'Path', '', 'Leave empty for the standard path. Example: GXWKGL', 'text'],
  ],
  topology: [
    [
      'route',
      'How to find the class',
      'auto',
      '',
      'choice',
      [
        [
          'auto',
          'The faster way that works',
          'Parities if the crystal has a centre of inversion, otherwise Wannier centres.',
        ],
        [
          'both',
          'Both ways',
          'Two independent answers that must agree. Crystals with a centre of inversion only.',
        ],
      ],
    ],
    [
      'spacing',
      'Wannier centres: first step along each line (1/Å)',
      0.15,
      'Studio makes the steps smaller by itself where the states change fast. Start with a smaller one when a check of the result asks for it.',
    ],
  ],
  magnetic: [
    [
      'most',
      'Arrangements to compare',
      4,
      'The ferromagnet and the antiferromagnets that differ most from it and from each other. With four or more, one tests the model.',
    ],
    [
      'axis',
      'Find the axis the moments prefer',
      true,
      'Adds spin-orbit coupling at the end. Cheap.',
      'check',
    ],
    ['atoms', 'Largest cell (atoms)', 16, 'Longer sequences need larger cells.'],
  ],
  stability: [
    [
      'relax',
      'Let the atoms move',
      false,
      'In every crystal, with its cell held at the measured size. Needed for structures that were never relaxed or measured.',
      'check',
    ],
    ['most', 'Competing compounds, at most', 8, 'The nearest in composition come first.'],
    ['atoms', 'Largest cell (atoms)', 20, 'Larger competitors are left out, and named in the results.'],
  ],
  facets: [
    [
      'relax',
      'Let the atoms move',
      true,
      'Atoms at a surface shift until they are at rest. This lowers the energy, in oxides by a lot.',
      'check',
    ],
    ['most', 'Number of faces', 4, 'Those with the most widely spaced lattice planes come first.'],
    [
      'faces',
      'Or name the faces',
      '',
      'Miller indices of the conventional cell, for example 111 100 1-10. For hexagonal crystals four numbers work too.',
      'text',
    ],
    ['thickness', 'Thickness of the slabs (Å)', 12, 'Repeat with thicker ones before you quote a number.'],
    ['vacuum', 'Empty space (Å)', 12, 'Between a slab and its periodic copy.'],
  ],
  adsorb: [
    [
      'relax',
      'Let the atoms move',
      true,
      'The guest finds its height, and the surface gives way. Without it the energies are far off.',
      'check',
    ],
    ['max_steps', 'Most steps of a relaxation', 80, 'For each place.'],
  ],
  stm: [
    [
      'relax',
      'Let the atoms move',
      true,
      'Atoms at a surface buckle or pair up, and the picture shows it. Leave it off for a layer that is at rest already.',
      'check',
    ],
    [
      'voltages',
      'Voltages (V)',
      '',
      'Empty: 0.5, 1 and 2, each with both signs. A number with a sign stands for that side alone, for example −1.5.',
      'text',
    ],
    [
      'dense',
      'Finer k-points for the picture, times',
      2,
      'The states of the picture come from a grid this many times denser than that of the density.',
    ],
  ],
  converge: [
    ['ecuts', 'Cutoffs to try (eV)', '', 'Empty: five values around the chosen cutoff.', 'list'],
    ['kgrids', 'k-point counts to try', '', 'Along the shortest direction, for example 4 6 8 10.', 'list'],
  ],
};

/* When an option applies: (params, material) -> yes or no. Options not listed always apply. */
const molecule = m => m.character === 'molecule';

const withKernel =
  (...names) =>
  (p, m) =>
    p.engine === 'gpaw' && !molecule(m) && ((p.options || {}).kernels || []).some(k => names.includes(k));

/* the next coarser (factor above 1) or finer grid with equal distances in all directions; the same grid if there is none.
   lengths: of the reciprocal vectors; flat: directions with one point; tied: directions that symmetry makes equal; even: no odd numbers */
export function otherGrid({ lengths, flat, tied, even }, kpts, factor) {
  const widest = Math.max(...lengths.map((b, i) => (flat.includes(i) ? 0 : b / kpts[i])));
  let next = kpts;
  /* one step may be too small to change a whole number */
  for (let n = 1; n < 30 && next.join() === kpts.join(); n++) {
    const apart = widest * factor ** n;
    const k = lengths.map((b, i) => (flat.includes(i) ? 1 : Math.max(1, Math.ceil(b / apart - 1e-6))));
    const most = Math.max(...tied.map(i => k[i])); // or the grid would have less symmetry than the crystal
    const same = k.map((m, i) => (tied.includes(i) && !flat.includes(i) ? most : m));
    next = even ? same.map(m => (m > 1 ? m + (m % 2) : m)) : same;
  }
  return next;
}

const inGPAW = p => p.engine === 'gpaw';

export const inQE = p => p.engine === 'qe';

const isBuiltin = p => p.engine === 'builtin';
const isOther = p => !isBuiltin(p);

const isFilm = build => !!build && build.extra.info.film !== 'single';

export const APPLIES = {
  bands: { film: isBuiltin, film_reach: isBuiltin },
  dos: { emax: isOther },
  transport: { nbands: inGPAW },
  relax: { learn: (p, m) => inGPAW(p) && !p.relax_cell && !molecule(m) },
  optics: {
    all_bands: inGPAW,
    q_steps: inGPAW,
    momenta: isBuiltin,
    reach: p => isBuiltin(p) && !!(p.options || {}).momenta,
    between: p => isBuiltin(p) && !!(p.options || {}).momenta,
  },
  wannier: { projections_text: inQE },
  berry: { wkpts: isOther, froz_max: isOther, skip: isOther, spacing: isBuiltin, reach: isBuiltin },
  dots: { scatter: (p, m, build) => !isFilm(build), npoints: (p, m, build) => isFilm(build) },
  tddft: {
    momenta: inGPAW,
    states: (p, m) => inGPAW(p) && molecule(m),
    gap_target: (p, m) => inGPAW(p) && !molecule(m),
    ecut_resp: inGPAW,
    empty_energy: inGPAW,
    alpha: withKernel('LR'),
    bse_valence: withKernel('BSE'),
    bse_conduction: withKernel('BSE'),
    bse_ecut: withKernel('BSE'),
    q_list: inQE,
    q_dir: inQE,
    lanczos: inQE,
  },
};

export const KERNEL_APPLIES = (id, p, m) => ['RPA', 'ALDA'].includes(id) || (inGPAW(p) && !molecule(m));

/* Options behind "More options", so that the common ones stand out. */
export const FINE = {
  bands: ['empty', 'path'],
  optics: ['scissor', 'reach', 'between', 'eta', 'omegamax', 'nbands', 'all_bands', 'q_steps'],
  tddft: ['eta', 'omegamax', 'ecut_resp', 'empty_energy', 'alpha', 'q_dir', 'lanczos', 'bse_ecut'],
  plasmon: ['eta', 'omegamax', 'ecut_resp', 'empty_energy'],
  dfpt: ['tr2_ph', 'mixing'],
  tc: ['tr2_ph', 'mixing'],
  wannier: ['num_wann', 'start', 'keep', 'projections_text', 'skip', 'froz_max', 'npoints'],
  edges: ['skip', 'froz_max'],
  berry: ['skip', 'froz_max', 'reach'],
  ribbon: ['max_steps', 'npoints'],
  dots: ['relax_in', 'empty', 'max_steps', 'npoints'],
  gw: ['frequencies', 'ecut_gw', 'extrapolate', 'nv', 'nc', 'npoints', 'path'],
  topology: ['spacing'],
  migdal: ['nbands', 'k_screen', 'eta'],
  transport: ['window', 'nbands'],
  dynamics: ['target', 'step', 'settle', 'seed'],
  magnetic: ['atoms'],
  stability: ['most', 'atoms'],
  facets: ['faces', 'thickness', 'vacuum'],
  stm: ['voltages'],
  adsorb: ['max_steps'],
  heat: ['displacement', 'max_steps'],
  conduct: ['reach', 'snapshots', 'displacement', 'kick', 'max_steps'],
};

/* Options that are grids or sizes: they stand with the k-points, not with the other settings. */
export const GRIDS = {
  phonons: ['supercell'],
  heat: ['supercell'],
  conduct: ['supercell'],
  dynamics: ['supercell'],
  dfpt: ['qgrid'],
  tc: ['qgrid', 'fermi_factor'],
  wannier: ['wkpts'],
  edges: ['wkpts'],
  berry: ['wkpts', 'spacing'],
  converge: ['ecuts', 'kgrids'],
  transport: ['spacing'],
  stm: ['dense'],
};

/* the fields of a goal; those of an added calculation come from its file */
export const optionsOf = id =>
  GOAL_OPTIONS[id] ||
  Object.entries(goal(id).options || {}).map(([key, o]) => [
    key,
    o.name,
    o.value,
    o.help,
    o.choices ? 'menu' : { boolean: 'check', string: 'text' }[typeof o.value],
    o.choices,
  ]);

export const CORES = n => `${n} ${n === 1 ? 'core' : 'cores'}`;
