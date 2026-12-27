/* New calculation: one line per choice (material, question, accuracy, functional, program, settings), each with its reason and
   each open to change, and what it will cost next to the start button. */
'use strict';

const FIT = { best: 'Suggested', good: 'Good choice', ok: '', avoid: 'Not advised', no: 'Not possible' };
const FIT_ORDER = { best: 0, good: 1, ok: 2, avoid: 3, no: 4 };
const COST = ['', 'about as fast as PBE', '2 to 3 times PBE', '5 to 10 times PBE', '30 to 100 times PBE'];
const BUILT = {
  slab: 'Surface slab',
  stm: 'Surface slab',
  adsorb: 'Surface with a guest',
  interface: 'Junction of two crystals',
  defect: 'Crystal with a defect',
  barrier: 'Start of the hop',
  ribbon: 'Ribbon of a layer',
  dots: 'Quantum dots',
};

/* Options that only some goals have: [key, label, default, hint, kind]. An empty field means "use the default". */
const GOAL_OPTIONS = {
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
      'Wannier centres: step along each line (1/Å)',
      0.15,
      'Smaller steps are safer when the gap is small.',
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
GOAL_OPTIONS.berry = GOAL_OPTIONS.edges; // the same model

/* When an option applies: (params, material) -> yes or no. Options not listed always apply. */
const molecule = m => m.character === 'molecule';
const withKernel =
  (...names) =>
  (p, m) =>
    p.engine === 'gpaw' && !molecule(m) && ((p.options || {}).kernels || []).some(k => names.includes(k));
/* the next coarser (factor above 1) or finer grid with equal distances in all directions; the same grid if there is none.
   lengths: of the reciprocal vectors; flat: directions with one point; tied: directions that symmetry makes equal; even: no odd numbers */
function otherGrid({ lengths, flat, tied, even }, kpts, factor) {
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
const inQE = p => p.engine === 'qe';
const isBuiltin = p => p.engine === 'builtin';
const isFilm = build => !!build && build.extra.info.film !== 'single';
const APPLIES = {
  bands: { film: isBuiltin, film_reach: isBuiltin },
  dos: { emax: p => !isBuiltin(p) },
  relax: { learn: (p, m) => inGPAW(p) && !p.relax_cell && !molecule(m) },
  optics: {
    all_bands: inGPAW,
    q_steps: inGPAW,
    momenta: isBuiltin,
    reach: p => isBuiltin(p) && !!(p.options || {}).momenta,
    between: p => isBuiltin(p) && !!(p.options || {}).momenta,
  },
  wannier: { projections_text: inQE },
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
const KERNEL_APPLIES = (id, p, m) => ['RPA', 'ALDA'].includes(id) || (inGPAW(p) && !molecule(m));
/* Options behind "More options", so that the common ones stand out. */
const FINE = {
  bands: ['empty', 'path'],
  optics: ['scissor', 'reach', 'between', 'eta', 'omegamax', 'nbands', 'all_bands', 'q_steps'],
  tddft: ['eta', 'omegamax', 'ecut_resp', 'empty_energy', 'alpha', 'q_dir', 'lanczos', 'bse_ecut'],
  plasmon: ['eta', 'omegamax', 'ecut_resp', 'empty_energy'],
  dfpt: ['tr2_ph', 'mixing'],
  tc: ['tr2_ph', 'mixing'],
  wannier: ['num_wann', 'start', 'keep', 'projections_text', 'skip', 'froz_max', 'npoints'],
  edges: ['skip', 'froz_max'],
  berry: ['skip', 'froz_max'],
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
const GRIDS = {
  phonons: ['supercell'],
  heat: ['supercell'],
  conduct: ['supercell'],
  dynamics: ['supercell'],
  dfpt: ['qgrid'],
  tc: ['qgrid', 'fermi_factor'],
  wannier: ['wkpts'],
  edges: ['wkpts'],
  berry: ['wkpts'],
  converge: ['ecuts', 'kgrids'],
  transport: ['spacing'],
  stm: ['dense'],
};
const SECTIONS = [
  ['electrons', 'Electrons and light'],
  ['atoms', 'Atoms, heat and stability'],
  ['orbitals', 'Orbitals and topology'],
  ['order', 'Magnets and superconductors'],
  ['own', 'Your own'],
];
/* the fields of a goal; those of an added calculation come from its file */
const optionsOf = id =>
  GOAL_OPTIONS[id] ||
  Object.entries(goal(id).options || {}).map(([key, o]) => [
    key,
    o.name,
    o.value,
    o.help,
    o.choices ? 'menu' : { boolean: 'check', string: 'text' }[typeof o.value],
    o.choices,
  ]);

/* ---- state of the page; survives visits to other pages */
class Draft {
  constructor(material, reuse) {
    this.material = material;
    this.build = material.build || null;
    this.mode = 'single';
    this.goal = this.build ? this.build.goal : 'scf';
    this.recipe = 'all';
    this.quality = keep.get('quality', 'standard');
    this.params = null;
    this.touched = {};
    this.advice = null;
    this.name = null;
    this.cores = null;
    this.place = keep.get('cluster', ''); // name of a cluster, or empty: this computer
    this.files = null;
    this.xc = [];
    this.also = []; // more materials for the same calculation
    this.relaxed = false; // relax each of them first
    this.asked = !!this.build || !!reuse; // the question has been chosen
    if (reuse) this.adopt(reuse);
  }

  /* another question about the same materials. It gets a draft of its own: answers may still be on their way to this one */
  ask(mode, key, value) {
    const { also, cores, place } = this;
    return Object.assign(new Draft(this.material), { also, cores, place, mode, [key]: value, asked: true });
  }

  /* start from the settings of an earlier run instead of the suggested ones */
  adopt({ goal: g, params, extra, cores, note }) {
    this.note = note;
    if (S.boot.quality[params.quality]) this.quality = params.quality;
    const { options, xc, ...rest } = params;
    this.goal = g;
    this.touched = rest;
    this.params = { ...rest, options: { ...options } };
    this.xc = xc || [];
    this.cores = cores;
    /* a single layer needs no cutting: its microscope pictures start from the layer itself */
    if (BUILT[g] && !(g === 'stm' && !(extra && extra.hkl))) this.build = { goal: g, extra, kpts: rest.kpts };
    if (extra && extra.base) this.base = extra.base;
    if (extra && extra.source) this.source = extra.source; // the file of an added calculation, should it be gone by now
  }

  /* the cluster it will run on; one that is no longer in Settings does not count */
  cluster() {
    return clusterList().find(c => c.name === this.place);
  }
  coreCount() {
    const c = this.cluster();
    return c ? c.cores : this.cores || S.boot.cores;
  }
  /* for the server: how many cores, and where */
  target() {
    const c = this.cluster();
    return c ? { cores: c.cores, cluster: c.name } : { cores: this.cores || undefined };
  }

  /* ask for suggested settings; what the user has set by hand stays. False if they were asked for again in the meantime */
  async advise() {
    const turn = (this.turn = (this.turn || 0) + 1);
    const { structure, gap, computed, unpaired } = this.material;
    const before = this.advice;
    const about = { structure, gap, computed, unpaired };
    const advice = await api('advise', { ...about, goal: this.goal, quality: this.quality });
    if (turn !== this.turn) return false;
    this.advice = advice;
    this.params = { ...this.advice.params, ...this.fixed(), options: this.suited(before) };
    if (this.params.functional === 'libxc') this.params.xc = this.xc;
    this.suitProgram();
    return true;
  }

  /* options: the suggested ones, except where the user has changed the earlier suggestion */
  suited(before) {
    const now = (this.params && this.params.options) || {};
    const old = (before && before.params.options) || {};
    const own = Object.entries(now).filter(([k, v]) => JSON.stringify(v) !== JSON.stringify(old[k]));
    return { ...this.defaults(), ...this.advice.params.options, ...Object.fromEntries(own) };
  }

  /* what goes with the program: its atomic data decide how fine the waves must be, together with the functional, and programs smear in two ways. Studio's own engine takes a coarser grid for spectra and for exact exchange */
  suitProgram() {
    const { engine: program } = this.params;
    if (!('ecut' in this.touched)) this.params.ecut = this.cutoff().value;
    if (!('smearing' in this.touched)) this.params.smearing = this.advice.widths[program];
    if ('kpts' in this.fixed()) return;
    this.params.kpts = (this.ownGrid() || this.advice.params).kpts;
  }

  /* the suggested plane-wave cutoff {value, text} */
  cutoff() {
    const { engine: program, functional } = this.params;
    const { cutoffs, firm, rough, reasons } = this.advice;
    if (rough.includes(functional) && firm[program] !== cutoffs[program])
      return {
        value: firm[program],
        text: 'This functional changes quickly from point to point, or may do so. It gets a higher cutoff than PBE would here.',
      };
    const key = ['gpaw', 'vasp'].includes(program) ? 'ecut' : 'ecut_nc';
    return { value: cutoffs[program], text: (reasons.find(x => x.key === key) || {}).text };
  }

  /* the grid of Studio's own engine {kpts, text}, where it differs from the usual one */
  ownGrid() {
    const { engine: program, functional, xc } = this.params;
    const exact =
      fn(functional).hybrid || (functional === 'libxc' && (xc || []).some(x => x.startsWith('HYB_')));
    return program === 'builtin' ? this.advice.own_grids[exact ? 'exact' : 'plain'] : null;
  }

  /* what no suggestion may change */
  fixed() {
    return { ...(this.build && this.build.kpts && { kpts: this.build.kpts }), ...this.touched };
  }

  defaults() {
    if (this.goal === 'defect' || this.goal === 'dots') return { relax: true };
    /* a zigzag edge has a flat band, which splits up into moments */
    if (this.goal === 'ribbon' && this.build)
      return { relax: true, edge_moments: this.build.extra.info.name === 'zigzag' };
    return {};
  }

  set(key, value) {
    this.params[key] = value;
    this.touched[key] = value;
  }

  options() {
    return Object.fromEntries(
      Object.entries(this.params.options || {}).filter(([, v]) => v !== '' && v != null),
    );
  }

  /* spin-orbit coupling: does this program use it for this goal, and does it need a run of its own? */
  canCouple() {
    return this.goal !== 'topology' && (S.boot.spin_orbit[this.params.engine] || []).includes(this.goal);
  }
  canPair() {
    return this.canCouple() && inQE(this.params);
  }

  /* the same calculation for all materials: one functional and one program; grids are suggested for each */
  requestMany() {
    const { structure, name, id, gap, unpaired } = this.material;
    const { functional, engine: program, xc } = this.params;
    return {
      goal: this.goal,
      quality: this.quality,
      materials: [{ structure, name, id, gap, unpaired }, ...this.also.map(m => ({ id: m.id }))],
      fixed: { ...this.touched, functional, engine: program, xc, options: this.options() },
      relax: this.relaxed,
      ...this.target(),
    };
  }

  request() {
    const m = this.material;
    return {
      name: this.name || `${m.name}: ${sentence(goal(this.goal).name)}`,
      goal: this.goal,
      structure: m.structure,
      params: { ...this.params, options: this.options() },
      extra: this.build
        ? this.build.extra
        : { ...(this.source && { source: this.source }), ...(this.base && { base: this.base }) },
      ...this.target(),
      material_id: m.id,
      gap_exp: m.gap,
    };
  }
}

/* One line of the page: what is chosen now and why. Opens to change it; the choices are built when it is opened. */
class Choice {
  constructor(name, build, open) {
    this.build = build;
    this.now = h('div.now');
    this.hand = h('span.hand', 'Change');
    this.body = h('div.body.gap');
    this.el = h('details.choice', { open }, h('summary', h('h2', name), this.now, this.hand), this.body);
    this.el.addEventListener('toggle', () => this.draw());
  }

  /* what is chosen: a title, a reason, optionally a picture before and a remark after */
  say(title, why, { picture, note } = {}) {
    this.ready = true;
    this.el.classList.toggle('pictured', !!picture);
    clear(this.now, picture, h('div', h('b', title), note && [' ', note], why && h('p', ang(why))));
  }

  /* the same, and build the choices again */
  show(...now) {
    this.say(...now);
    this.draw();
  }

  draw() {
    this.hand.textContent = this.el.open ? 'Done' : 'Change';
    clear(this.body, this.el.open && (this.ready ? this.build() : h('p.muted.small.wait', 'Working…')));
  }

  close() {
    this.el.open = false;
  }

  /* closed, and not to be built before the next say() */
  wait() {
    this.ready = false;
    this.close();
  }
}

const BUILDER = {
  slab: 'interfaces?one=',
  stm: 'interfaces?tip=',
  adsorb: 'interfaces?land=',
  interface: 'interfaces?a=',
  defect: 'defects?m=',
  barrier: 'hops?m=',
  ribbon: 'interfaces?ribbon=',
  dots: 'interfaces?dot=',
};

/* ---- a new calculation goes in three steps, each on a page of its own */
const STEPS = {
  material: ['Material', 'Choose one'],
  question: ['Question', 'Choose one'],
  settings: ['Settings', 'Check, then start'],
};
/* the address of the settings: with the material and the question where a link can name both */
const settingsOf = d =>
  d.material.link && d.mode === 'single' && !d.build && !d.base
    ? `new?m=${encodeURIComponent(d.material.link)}&goal=${d.goal}`
    : 'new/settings';

/* where one is, what was chosen before, and the way back to it */
function stepper(now) {
  const m = S.mem.structure;
  const d = S.mem.draft;
  const asked = !!d && d.asked;
  const said = {
    material: m && formulaOr(m.name),
    question: asked && (d.mode === 'recipe' ? recipe(d.recipe).name : goal(d.goal).name),
  };
  const way = {
    material: d?.build ? m.from || BUILDER[d.goal] + (m.id || '') : 'new/material', // a surface, a defect …: back to where it was made
    question: m && !d?.build && 'new/question',
    settings: asked && settingsOf(d),
  };
  return h(
    'ol.steps',
    Object.entries(STEPS).map(([id, [name, later_]], i) => {
      const inside = [h('small', `${i + 1}. ${name}`), h('b', said[id] || later_)];
      return h(
        'li',
        id === now
          ? h('span.step', { 'aria-current': 'step', 'data-step': id }, inside)
          : way[id]
            ? h('a.step', { href: '#/' + way[id] }, inside)
            : h('span.step.shut', inside),
      );
    }),
  );
}

/* first step: a few to begin with, a search over all */
const FIRST_CHOICE = [
  'cur-Si-diamond',
  'cur-GaAs-zincblende',
  'prj-SrSn2As2',
  'cur-MoS2-2H',
  'cur-Al-fcc',
  'cur-MgO-rocksalt',
  'por-irmof-1',
  'mol-naphthalene',
];
function materialStep(box, asked) {
  const take = guard(async m => {
    const before = S.mem.draft;
    await chooseMaterial(m.id);
    const d = (S.mem.draft = new Draft(S.mem.structure));
    /* another material for the question that was asked already */
    if (asked) Object.assign(d, { goal: asked, asked: true });
    else if (before?.asked && !before.build) {
      if (before.mode === 'single') Object.assign(d, { goal: before.goal, asked: true });
      else if (recipesFor(S.mem.structure).some(x => x.id === before.recipe))
        Object.assign(d, { mode: 'recipe', recipe: before.recipe, asked: true });
    }
    go(d.asked ? settingsOf(d) : 'new/question');
  });
  const card = m => {
    const c = matCard(m, '#/new/question', 'all');
    c.addEventListener('click', e => {
      e.preventDefault();
      take(m);
    });
    return c;
  };
  const lately = [...new Set((S.jobs || []).map(j => j.material_id))]
    .map(materialOf)
    .filter(Boolean)
    .slice(0, 5);
  const first = FIRST_CHOICE.map(materialOf).filter(m => m && !lately.includes(m));
  add(box, [
    stepper('material'),
    head(asked ? [goal(asked).name, ': of which material?'] : 'Choose a material'),
    h(
      'div.gap',
      findMaterial(take),
      h(
        'div.row',
        h(
          'button',
          { onclick: () => pickDialog('Choose a material', take) },
          `Browse all ${S.boot.materials.filter(m => m.source !== 'prototype').length}`,
        ),
        !S.snapshot &&
          h('button', { onclick: () => addDialog('', take) }, 'Use a file, a formula or a database'),
      ),
    ),
    lately.length > 0 && h('section.shelf_.row_', h('h2', 'Used lately'), h('div.mats', lately.map(card))),
    h('section.shelf_', h('h2', 'Good to start with'), h('div.mats', first.map(card))),
  ]);
}

const MOST_ASKED = ['bands', 'scf', 'dos', 'optics', 'relax', 'phonons', 'eos', 'converge'];
/* every question there is, in groups: [{title, open, rows}]; a row: {name, text, goal, on, pressed, href}. take(mode, key, value) gives what happens
   when it is chosen */
function questionsFor(d, take) {
  const several = d.mode === 'recipe';
  const now = several ? recipe(d.recipe) : goal(d.goal);
  const id = d.material.id || '';
  const asked = g => ({
    goal: g,
    name: g.name,
    text: g.q,
    what: g.what,
    on: take('single', 'goal', g.id),
    pressed: d.asked && !several && g.id === d.goal,
  });
  const elsewhere = (path, name, text) => ({ href: '#/' + path, name, text });
  const builder = (g, name, text) => elsewhere(BUILDER[g] + id, name, text);
  const often = MOST_ASKED.map(goal);
  const known = SECTIONS.map(([group, title]) => {
    const L = S.boot.goals.filter(g => g.group === group);
    const rows = L.map(g => (g.earlier ? elsewhere('own/start/' + g.id, g.name, g.short) : asked(g)));
    if (group === 'own')
      rows.push(
        elsewhere(
          'own/hamiltonian',
          'Own Hamiltonian',
          'Write a lattice, or add terms to the bands of a run.',
        ),
        elsewhere(
          'own/calculation',
          'Own calculation',
          'Use a ready one, on a finished run or with new DFT, or write one.',
        ),
      );
    return { title, rows, open: !several && now.group === group };
  });
  const groups = [
    { title: 'Most asked', rows: often.map(asked), open: !several && MOST_ASKED.includes(d.goal) },
    ...known,
  ];
  const sets = recipesFor(d.material).map(x => ({
    name: x.name,
    text: x.what,
    on: take('recipe', 'recipe', x.id),
    pressed: d.asked && several && x.id === d.recipe,
  }));
  groups.push({ title: 'Several at once', rows: sets, open: several });
  if (d.material.character !== 'molecule')
    groups.push({
      title: 'Build something first',
      open: now.group === 'built',
      rows: [
        builder('slab', 'Surface', 'Cut it open and measure its bands against vacuum.'),
        d.material.info.flat
          ? asked(goal('stm'))
          : builder('stm', 'Microscope picture', 'Cut it open and see what a tunnelling microscope shows.'),
        builder(
          'adsorb',
          'Atom or molecule on it',
          'Let hydrogen, water or something else land on it and see whether it sticks.',
        ),
        builder('interface', 'Interface', 'Join it to another crystal and find the band offset.'),
        d.material.character === 'layered' &&
          builder('ribbon', 'Ribbon', 'Cut a strip out of one layer and look at its edges.'),
        builder(
          'dots',
          'Quantum dots',
          'Cut a dot a few nanometres wide, alone or in a film, and see what the size does.',
        ),
        builder('defect', 'Defect or dopant', 'Exchange, remove or add an atom.'),
        builder('barrier', 'Hop', 'Lead an atom to its next place and find the barrier.'),
      ].filter(Boolean),
    });
  return groups.filter(g => g.rows.length);
}

/* second step: one group of questions at a time, or all that match the search */
function questionStep(box, d) {
  const take = (mode, key, value) => () => {
    if (!d.asked || d.mode !== mode || d[key] !== value) S.mem.draft = d.ask(mode, key, value);
    go(settingsOf(S.mem.draft));
  };
  const groups = questionsFor(d, take);
  let now = (d.asked && groups.find(g => g.open)) || groups[0];
  let text = '';
  const card = q => {
    if (q.goal) return askButton(q.goal, q.on, q.pressed);
    const inside = h('div', h('b', q.name), h('small', q.text));
    return q.href
      ? h('a.pick.ask.plain_', { href: q.href }, inside)
      : h(
          'button.pick.ask.plain_',
          { type: 'button', 'aria-pressed': String(q.pressed), onclick: q.on },
          inside,
        );
  };
  const chips = h('div.chips');
  const body = h('div.asks');
  const draw = () => {
    const fits = q => words(text).every(w => `${q.name} ${q.text} ${q.what || ''}`.toLowerCase().includes(w));
    const seen = new Set();
    const rows = text
      ? groups.flatMap(g => g.rows).filter(q => fits(q) && !seen.has(q.name) && seen.add(q.name))
      : now.rows;
    clear(
      chips,
      groups.map(g =>
        h(
          'button.chip',
          {
            type: 'button',
            'aria-pressed': String(!text && g === now),
            onclick: () => {
              now = g;
              text = search.value = '';
              draw();
            },
          },
          g.title,
        ),
      ),
    );
    clear(
      body,
      rows.map(card),
      !rows.length && h('p.muted', 'No question matches. Try another word, for example gap, heat or light.'),
    );
  };
  const search = listSearch('Search: gap, heat, stiffness, magnet, dark matter', '', v => {
    text = v;
    draw();
  });
  draw();
  add(box, [
    stepper('question'),
    head(['What do you want to know about ', formulaOr(d.material.name), '?']),
    h('div.gap', h('div', search), chips, body),
  ]);
}

page('new', async (box, r) => {
  const [step] = r.args;
  const { m: named, goal: asked } = r.q;
  if (asked && !knownGoal(asked)) {
    toast('The calculation in this link does not exist here. Choose another question.'); // an added one that was removed
    return go('new' + (named ? '?m=' + encodeURIComponent(named) : ''));
  }
  if (asked && goal(asked).earlier && !S.mem.after && !S.mem.reuse && !(S.mem.draft && S.mem.draft.base))
    return go('own/start/' + asked); // it needs a finished run first
  /* a link names a material as it is in the library, not one that was changed or relaxed since */
  if (named && S.mem.structure?.link !== named) await chooseMaterial(named);
  if (!S.mem.structure || step === 'material') return materialStep(box, asked);
  if (!S.mem.draft || S.mem.draft.material !== S.mem.structure || S.mem.reuse)
    S.mem.draft = new Draft(S.mem.structure, S.mem.reuse);
  S.mem.reuse = null;
  if (asked && (S.mem.draft.goal !== asked || S.mem.draft.mode !== 'single'))
    S.mem.draft = S.mem.draft.ask('single', 'goal', asked);
  if (r.q.functional) {
    const { goal: g, asked: chosen } = S.mem.draft;
    const touched = { functional: r.q.functional, engine: 'gpaw' };
    S.mem.draft = Object.assign(S.mem.draft.ask('single', 'goal', g), { touched, asked: chosen });
  }
  const d = S.mem.draft;
  if (asked) d.asked = true;
  if (S.mem.after && S.mem.after.goal === asked) d.base = S.mem.after.base; // the finished run it builds on
  S.mem.after = null;
  /* a surface, junction or defect has to be built from the crystal first */
  if (d.asked && BUILDER[d.goal] && d.mode === 'single' && !d.build) {
    S.mem.draft = null;
    return go(BUILDER[d.goal] + (d.material.id || ''));
  }
  if (!d.build && (!d.asked || step === 'question')) return questionStep(box, d);
  return new CalcPage(box, d).start();
});

/* load a library entry as the material of the next calculation, in its smallest cell */
async function chooseMaterial(id) {
  const d = await api('structure', { id, ops: [{ op: 'primitive' }] });
  const m = S.boot.materials.find(x => x.id === id) || {};
  S.mem.structure = {
    structure: d.structure,
    info: d.info,
    view: d.view,
    character: d.character,
    name: m.name || d.info.formula,
    id,
    link: id,
    gap: m.gap_exp,
    unpaired: m.unpaired,
  };
  S.mem.draft = null;
  return S.mem.structure;
}

const CORES = n => `${n} ${n === 1 ? 'core' : 'cores'}`;
/* recipes that make sense for this kind of material */
const recipe = id => S.boot.recipes.find(x => x.id === id);
const recipesFor = m =>
  S.boot.recipes.filter(x => (x.for ? x.for.includes(m.character) : m.character !== 'molecule'));

/* the calculation in words; only a name that is a formula gets subscripts */
const formulaOr = name => (/[a-z]{4}/.test(name) ? name : chem(name));
const PHRASE = { relax: 'Relax', converge: 'Convergence test for', scf: 'Ground state of' };
const phrase = (g, m) => [BUILT[g.id] ? '' : (PHRASE[g.id] || g.name + ' of') + ' ', formulaOr(m.name)];
/* what a functional gets wrong in the quantity that is asked for */
const GEOMETRY = ['relax', 'eos', 'elastic', 'phonons', 'heat', 'conduct', 'dfpt', 'tc', 'dynamics'];
const FIRM = 'On transition metals: guests held about 0.4 eV too firmly.';
const FAIR = 'On transition metals: energies of guests right to about 0.2 eV.';
/* questions about differences of energies: band gaps say nothing about them */
const ENERGIES = {
  stability: { PBE: 'Against the elements: compounds 0.1 to 0.3 eV per atom too weakly bound.' },
  adsorb: { PBE: FIRM, 'PBE+D3': FIRM, RPBE: FAIR, 'BEEF-vdW': FAIR },
  facets: { PBE: 'Surface energies of metals: about a quarter too low.' },
  barrier: {},
  magnetic: {},
};
const weakness = (f, g) =>
  f.id === 'libxc' || f.own
    ? ''
    : ENERGIES[g]
      ? ENERGIES[g][f.id]
      : GEOMETRY.includes(g)
        ? f.lattice && `Lattice constants: ${f.lattice}.`
        : f.gap && f.gap !== '-' && `Band gaps: ${f.gap}.`;

class CalcPage {
  constructor(box, draft) {
    this.box = box;
    this.d = draft;
    this.title = h('div');
    this.remarks = h('div.remarks');
    this.bar = h('div.startbar');
    this.side = h('div.gap');
    const soon = later(() => {
      this.review();
      this.drawAccuracy();
    }, 350);
    /* after a change of any setting; files edited by hand do not know about it and are written again */
    this.preview = () => {
      if (this.d.files) toast('The input files are written again. Your own changes in them are gone.');
      this.d.files = null;
      soon();
    };
  }

  async start() {
    this.accuracy = h('div');
    this.grid = new Choice('Grid', () => this.gridBody());
    this.functional = new Choice('Functional', () => this.functionalBody());
    this.program = new Choice('Program', () => this.programBody());
    this.settings = new Choice('Settings', () => this.settingsBody());
    this.method = new Choice('Method', () => [this.functional.el, this.program.el, this.settings.el]);
    this.method.el.classList.add('outer');
    this.plan = new Choice('Steps', () => this.planBody());
    this.options = new Choice('Options', () => this.optionFields(this.d.params));
    this.options.el.hidden = true;
    add(this.box, [
      stepper('settings'),
      this.title,
      h(
        'div.grid.side.deal',
        h(
          'div',
          this.remarks,
          h('div.choices', this.accuracy, this.method.el, this.options.el, this.grid.el, this.plan.el),
        ),
        h('div.start_.stick', this.bar, this.side),
      ),
    ]);
    await this.update();
  }

  /* new question or accuracy: ask for advice, then bring every line up to date */
  async update() {
    const d = this.d;
    const single = d.mode === 'single';
    d.files = null;
    this.token = (this.token || 0) + 1; // answers to earlier settings are no longer wanted
    this.method.el.hidden = this.grid.el.hidden = !single;
    this.plan.el.hidden = single;
    if (!single) this.options.el.hidden = true;
    if (!single) d.also = [];
    this.drawTitle();
    this.drawRemarks();
    if (single) {
      if (!(await d.advise())) return;
      this.drawChosen();
    } else await this.makePlan();
    this.drawAccuracy();
    this.review();
  }

  /* the lines that depend on the parameters */
  drawChosen() {
    this.drawOptions();
    this.drawFunctional();
    this.drawProgram();
    this.drawGrid();
    this.drawSettings();
  }

  /* the closed line above functional, program and settings: what they are, and the one thing to know about the result */
  drawMethod() {
    const d = this.d;
    const p = d.params;
    const mine = Object.keys(d.touched).some(k => !['kpts', 'ecut'].includes(k));
    this.method[this.method.ready ? 'say' : 'show'](
      `${xcName(p)} in ${p.engine === 'builtin' ? 'the built-in engine' : engine(p.engine).name}`,
      weakness(fn(p.functional), d.goal),
      { note: h('span.tag' + (mine ? '' : '.ok'), mine ? 'Changed by you' : 'Suggested') },
    );
  }

  changed() {
    this.drawChosen();
    this.preview();
  }

  drawTitle() {
    const d = this.d;
    const m = d.material;
    if (d.mode === 'recipe') {
      const x = recipe(d.recipe);
      clear(this.title, head([formulaOr(m.name), ': ', sentence(x.name)], x.what));
      return;
    }
    const g = goal(d.goal);
    const { also } = d;
    const several = () =>
      pickMany('More materials for the same calculation', also, L => {
        d.also = L.filter(x => x.id !== m.id);
        this.drawTitle();
        this.drawAccuracy();
        this.review();
      });
    clear(
      this.title,
      head(
        also.length ? `${g.name} of ${also.length + 1} materials` : phrase(g, m),
        also.length ? [m, ...also].map(x => x.name).join(', ') : g.what,
        !d.build &&
          !S.snapshot &&
          h(
            'button',
            { type: 'button', onclick: several },
            also.length ? 'Change the materials' : 'Add materials',
          ),
      ),
    );
  }

  /* what to know about the crystal before anything is computed */
  drawRemarks() {
    const d = this.d;
    const m = d.material;
    const { build } = d;
    const from = goal(d.goal).earlier && d.base && allRuns().find(j => j.id === d.base);
    /* the same question for the same crystal in another cell */
    const changed = op =>
      guard(async () => {
        const s = await api('structure', { structure: m.structure, ops: [{ op }] });
        const { structure, info, view, character } = s;
        S.mem.structure = { ...m, link: null, structure, info, view, character };
        const { goal: g, mode, recipe: r } = d;
        S.mem.draft = Object.assign(new Draft(S.mem.structure), { mode, goal: g, recipe: r, asked: true });
        history.replaceState(null, '', '#/new/settings'); // the old address names the material as it was
        return show();
      });
    clear(
      this.remarks,
      from && h('p.muted', `Starts from the finished run "${from.name}".`),
      d.note && h('p.muted', d.note),
      m.info.reducible > 1 &&
        !build &&
        h(
          'div.msg',
          'The same crystal can be described with fewer atoms, which is faster. ',
          h('button.sm', { onclick: changed('primitive') }, `Use ${ATOMS(m.info.natoms_primitive)}`),
        ),
      !build && nearlySymmetric(m.info, changed('symmetrise')),
      m.info.warnings.map(w => h('div.msg.warn', ang(w))),
    );
  }

  /* ---- accuracy: always open, because it decides between seconds and hours */
  async drawAccuracy() {
    const d = this.d;
    const time = {};
    const tile = ([k, v]) =>
      h(
        'button.pick',
        {
          type: 'button',
          'aria-pressed': String(d.quality === k),
          onclick: guard(async () => {
            d.quality = k;
            keep.set('quality', k);
            for (const key of ['ecut', 'kpts', 'conv', 'fmax']) delete d.touched[key];
            await this.update();
          }),
        },
        h('b', v.name),
        d.mode === 'single' && !d.also.length && (time[k] = h('span.time', '\u00a0')),
      );
    const row = h(
      'div.choice.plain',
      h(
        'div.line',
        h('h2', 'Accuracy'),
        h(
          'div.picks.three',
          { role: 'group', 'aria-label': 'Accuracy' },
          Object.entries(S.boot.quality).map(tile),
          h('p.muted', S.boot.quality[d.quality].note),
        ),
      ),
    );
    clear(this.accuracy, row);
    if (d.mode !== 'single' || !d.params || d.also.length) return;
    const { structure, goal: asked, params, extra, cores } = d.request();
    const { times } = await api('times', {
      structure,
      goal: asked,
      extra,
      cores,
      options: params.options,
      fixed: d.fixed(),
      gap: d.material.gap,
      computed: d.material.computed,
      unpaired: d.material.unpaired,
    });
    for (const [k, t] of Object.entries(times)) if (time[k]) time[k].textContent = `about ${dur(t)}`;
  }

  /* ---- functional */
  drawFunctional(typing) {
    const d = this.d;
    const f = fn(d.params.functional);
    const fit = d.advice.functionals[f.id] || {};
    const text = [fit.why || f.short, weakness(f, d.goal)].filter(Boolean).join(' ');
    this.functional[typing ? 'say' : 'show'](xcName(d.params), text, {
      note: FIT[fit.fit] && h('span.tag.' + fit.fit, FIT[fit.fit]),
    });
    this.drawMethod();
  }

  functionalBody() {
    const d = this.d;
    const fits = d.advice.functionals;
    const fit = f => (fits[f.id] || {}).fit || 'ok';
    const all = [...S.boot.functionals].sort((a, b) => FIT_ORDER[fit(a)] - FIT_ORDER[fit(b)]);
    const short = all.filter(f => ['best', 'good'].includes(fit(f))).slice(0, 6);
    const current = fn(d.params.functional);
    if (!short.some(f => f.id === current.id)) short.push(current);
    const choose = f => {
      d.set('functional', f.id);
      for (const kept of [d.params, d.touched]) delete kept.own; // the definition that a repeated run brought along
      if (!f.needs_U) d.set('U', {});
      else if (!Object.keys(d.params.U || {}).length) d.set('U', this.defaultU());
      if (f.id === 'libxc') d.params.xc = d.xc;
      if (!this.runsWith(f, d.params.engine)) {
        const e = S.boot.engines.find(x => this.runsWith(f, x.id) && x.goals.includes(d.goal));
        if (e) d.set('engine', e.id);
      }
      d.suitProgram();
      this.changed();
    };
    return [
      h(
        'p.muted',
        'The recipe for how electrons avoid each other. It decides what the result can be trusted for.',
      ),
      h(
        'div.picks',
        short.map(f => functionalPick(f, fits[f.id], f.id === current.id, () => choose(f))),
      ),
      this.functionalDetail(current),
      h(
        'div.stack',
        more(
          'All functionals',
          `${S.boot.functionals.length} selected ones, or your own choice from ${S.boot.libxc_usable} in libxc`,
          () => functionalList(all, fits, current.id, choose),
        ),
      ),
    ];
  }

  /* ---- program */
  drawProgram() {
    const d = this.d;
    const e = engine(d.params.engine);
    const why = d.advice.reasons.find(x => x.key === 'engine');
    const ready = (S.boot.status[e.id] || {}).ok;
    this.program.show(
      e.name,
      why && !d.touched.engine
        ? why.text.replace(/^[^:]*: /, '').replace(/^./, c => c.toUpperCase())
        : e.short,
      {
        note: ready ? null : h('span.tag.warn', 'Not installed here'),
      },
    );
  }

  programBody() {
    const current = fn(this.d.params.functional);
    return h(
      'div.picks',
      S.boot.engines.map(e => this.enginePick(e, current)),
    );
  }

  /* whether a program can use a functional for the question at hand; why it cannot is in this.refusal() */
  runsWith(f, engineId) {
    return !!f[engineId] && !this.refusal(f, engineId);
  }

  refusal(f, engineId) {
    return ((this.d.advice.functionals[f.id] || {}).engines || {})[engineId];
  }

  enginePick(e, f) {
    const d = this.d;
    const status = S.boot.status[e.id] || {};
    const can = this.runsWith(f, e.id) && e.goals.includes(d.goal);
    const state = !can
      ? h('span.tag', f[e.id] ? 'Not for this question' : `No ${f.name}`)
      : status.ok
        ? h('span.tag.ok', e.runs ? 'Ready' : 'Writes input files')
        : h('span.tag.warn', 'Not installed here');
    return h(
      'button.pick',
      {
        type: 'button',
        'aria-pressed': String(d.params.engine === e.id),
        'aria-disabled': String(!can),
        onclick: () => {
          if (!can) return toast(this.refusal(f, e.id) || `${e.name} cannot do this combination in Studio.`);
          d.set('engine', e.id);
          delete d.touched.ecut;
          d.suitProgram();
          this.program.close();
          return this.changed();
        },
      },
      h('div.row.between', h('b', e.name), state),
      h('small', ang(e.short)),
    );
  }

  functionalDetail(f) {
    const d = this.d;
    const parts = [functionalFacts(f, true)];
    if (f.id === 'libxc')
      parts.unshift(
        libxcPicker(d.xc, () => {
          d.params.xc = d.xc;
          const { only } = S.libxc.find(x => x.only && d.xc.includes(x.id)) || {};
          if (
            only &&
            d.params.engine !== only &&
            S.boot.engines.find(e => e.id === only).goals.includes(d.goal)
          ) {
            d.set('engine', only);
            toast('Exact exchange from libxc needs the built-in engine. The program was changed to it.');
            this.drawProgram();
          }
          d.suitProgram();
          this.drawGrid();
          this.drawFunctional(true);
          this.preview();
        }),
      );
    return h('div.note', parts);
  }

  defaultU() {
    const { U, known } = S.boot.hubbard;
    const all = this.d.material.info.elements.filter(e => U[e]);
    const usual = all.filter(e => known.includes(e));
    const els = usual.length ? usual : all;
    return Object.fromEntries(els.map(e => [e, U[e]]));
  }

  /* ---- grid: how finely momentum and space are sampled */
  drawGrid(typing) {
    const d = this.d;
    const p = d.params;
    const mine = ['kpts', 'ecut'].some(k => k in d.touched);
    this.grid[typing ? 'say' : 'show'](
      `${p.kpts.join(' × ')} k-points, cutoff ${fmt(p.ecut, 5)} eV`,
      d.also.length
        ? 'For this material. The others get grids that fit their cells.'
        : mine
          ? 'Changed by you.'
          : 'Suggested for this material, this question and this accuracy.',
    );
    this.drawMethod();
  }

  gridBody() {
    const d = this.d;
    const p = d.params;
    const { lengths, flat, one } = d.advice.grid;
    const why = Object.fromEntries(d.advice.reasons.map(x => [x.key, x.text]));
    const distance = h('span.muted');
    const changed = (key, value) => {
      d.set(key, value);
      this.preview();
      this.drawGrid(true);
      tell();
    };
    const widest = () => Math.max(...lengths.map((b, i) => (flat.includes(i) ? 0 : b / p.kpts[i])));
    const tell = () => {
      distance.textContent = p.kpts.every(n => n > 0)
        ? `At most ${fmt(widest(), 2)} per Å between points.`
        : 'Each direction needs at least one point.';
    };
    const boxes = [0, 1, 2].map(i =>
      h('input', {
        type: 'number',
        min: 1,
        max: 60,
        value: p.kpts[i],
        'aria-label': `k-points along vector ${i + 1}`,
        oninput: e => {
          const k = [...p.kpts];
          k[i] = +e.target.value;
          changed('kpts', k);
        },
      }),
    );
    const step = factor => () => {
      const all = otherGrid(d.advice.grid, p.kpts, factor);
      all.forEach((n, i) => (boxes[i].value = n));
      changed('kpts', all);
    };
    const own = optionsOf(d.goal).filter(([key]) => (GRIDS[d.goal] || []).includes(key));
    const reset = guard(async () => {
      delete d.touched.kpts;
      delete d.touched.ecut;
      d.params = null;
      await this.update();
    });
    tell();
    return [
      h(
        'div.fields',
        field(
          'k-points along each direction',
          h('div.tri', boxes),
          ang((d.ownGrid() || { text: why.kpts }).text),
        ),
        numField(
          'Plane-wave cutoff (eV)',
          p.ecut,
          v => changed('ecut', v),
          { min: 100, step: 50 },
          ang(
            d.cutoff().text ||
              (p.engine === 'gpaw'
                ? 'A higher cutoff also makes the grid in space finer.'
                : `${fmt(p.ecut / 13.6057, 3)} Ry. Norm-conserving pseudopotentials need more than PAW.`),
          ),
        ),
      ),
      !one &&
        h(
          'div.row',
          h('button.sm', { type: 'button', onclick: step(1.25) }, 'Coarser'),
          h('button.sm', { type: 'button', onclick: step(0.8) }, 'Finer'),
          distance,
        ),
      own.length > 0 && this.optionGroup(p, own),
      h(
        'div.row',
        h('button.sm', { type: 'button', onclick: reset }, 'Back to the suggested grid'),
        d.goal !== 'converge' &&
          !d.build &&
          h(
            'button.sm',
            {
              type: 'button',
              title: 'Repeats the calculation with finer and finer grids until the answer stops moving',
              onclick: () => {
                S.mem.draft = d.ask('single', 'goal', 'converge');
                go(settingsOf(S.mem.draft));
              },
            },
            'Test which grid is enough',
          ),
      ),
    ];
  }

  /* typing: the fields must stay as they are while one of them has the cursor */
  drawSettings(typing) {
    const d = this.d;
    const p = d.params;
    const extra = [
      p.soc && 'spin-orbit coupling',
      p.spin && 'magnetic',
      p.relax_cell && d.goal === 'relax' && 'cell relaxed too',
    ].filter(Boolean);
    const mine = Object.keys(d.touched).filter(k => !['functional', 'engine', 'kpts', 'ecut'].includes(k));
    this.settings[typing ? 'say' : 'show'](
      [`Smearing ${fmt(p.smearing, 3)} eV`, ...extra].join(', '),
      mine.length ? 'Changed by you.' : 'Suggested for this material, this question and this accuracy.',
    );
    this.drawMethod();
  }

  settingsBody() {
    const d = this.d;
    const p = d.params;
    const why = Object.fromEntries(d.advice.reasons.map(x => [x.key, x.text]));
    const changed = (k, v) => {
      d.set(k, v);
      this.preview();
      this.drawSettings(true);
    };
    const f = fn(p.functional);
    const main = h(
      'div.fields',
      numField(
        'Smearing (eV)',
        p.smearing,
        v => changed('smearing', v),
        { min: 0.001, step: 0.01 },
        ang(why.smearing),
      ),
    );
    const flags = h(
      'div.gap',
      d.canCouple() &&
        field(
          'Spin-orbit coupling',
          seg(
            [['off', 'Without'], ['on', 'With'], ...(d.canPair() ? [['both', 'Both, to compare']] : [])],
            d.pair && d.canPair() ? 'both' : p.soc ? 'on' : 'off',
            v => {
              d.pair = v === 'both';
              changed('soc', v !== 'off');
              this.drawSettings();
            },
            'Spin-orbit coupling',
          ),
          ang(
            (why.soc || 'Matters for elements from about silver onwards.') +
              (d.canPair()
                ? ' "Both" starts two runs with otherwise equal settings.'
                : ' With it, one run shows the bands both ways.'),
          ),
        ),
      /* a program that cannot do it shows the switch only to turn it off again */
      !goal(d.goal).spinless &&
        (p.spin || !engine(p.engine).spinless) &&
        check(
          'Magnetic (spin-polarised)',
          p.spin,
          v => changed('spin', v),
          engine(p.engine).spinless
            ? 'This program treats both spin directions alike. Switch this off, or choose another one.'
            : ang(
                why.spin || 'For open shells: Cr, Mn, Fe, Co, Ni, rare earths, radicals. Doubles the time.',
              ),
        ),
      d.goal === 'relax' &&
        check(
          'Also relax the cell',
          p.relax_cell,
          v => changed('relax_cell', v),
          'On when the lattice constants are guessed or computed; off when they are measured.',
        ),
    );
    const reset = guard(async () => {
      d.touched = Object.fromEntries(
        ['functional', 'engine', 'kpts', 'ecut'].filter(k => k in d.touched).map(k => [k, d.touched[k]]),
      );
      d.params = null;
      await this.update();
    });
    return [
      main,
      flags,
      f.needs_U && this.hubbardFields(p, changed),
      h(
        'div.stack',
        more('Expert settings', 'convergence limits, cores, extra files', () =>
          this.expertFields(p, changed),
        ),
      ),
      h('div', h('button.sm', { onclick: reset }, 'Back to the suggested settings')),
    ];
  }

  hubbardFields(p, changed) {
    const els = this.d.material.info.elements;
    return h(
      'div',
      h('h3', 'Hubbard U (eV)'),
      h(
        'div.fields',
        els
          .filter(e => S.boot.hubbard.L[e])
          .map(e =>
            numField(
              `${e}, ${S.boot.hubbard.L[e]} shell`,
              (p.U || {})[e],
              v => {
                const U = { ...p.U };
                if (v == null) delete U[e];
                else U[e] = v;
                changed('U', U);
              },
              { min: 0, step: 0.5 },
              `${S.boot.hubbard.known.includes(e) ? 'Common value' : 'A value to start from'}: ${S.boot.hubbard.U[e]} eV`,
            ),
          ),
      ),
    );
  }

  /* the options of this question that these settings allow: the common ones, and those for a closer look */
  optionLists(p) {
    const { goal: id, material, build } = this.d;
    const rules = APPLIES[id] || {};
    const fine = new Set(FINE[id] || []);
    const grids = GRIDS[id] || [];
    const list = optionsOf(id).filter(
      ([key]) => !grids.includes(key) && (!rules[key] || rules[key](p, material, build)),
    );
    return { common: list.filter(([key]) => !fine.has(key)), rest: list.filter(([key]) => fine.has(key)) };
  }

  /* the closed line: what is switched on or changed, the numbers taken otherwise, and what else there is to choose */
  optionWords(p) {
    const { common, rest } = this.optionLists(p);
    const chosen = [];
    const numbers = [];
    const others = [];
    for (const [key, label, standard, , kind, picks] of [...common, ...rest]) {
      const value = p.options[key] ?? standard;
      const [, name, unit] = label.match(/^(.*?)(?: \(([^)]*)\))?$/);
      const full = v => `${name} ${v}${unit ? ' ' + unit : ''}`;
      const word = v => picks.find(q => q[0] === v)?.[1];
      const same = String(value) === String(standard);
      if (kind === 'check' && value) chosen.push(name);
      else if (kind === 'pick' && value.length) chosen.push(`${name}: ${value.map(word).join(', ')}`);
      else if (kind === 'check' || value === '' || (same && kind)) others.push(name);
      else if (same) numbers.push(full(value));
      else chosen.push(picks ? `${name}: ${sentence(word(value))}` : full(value));
    }
    const short = L => (L.length > 3 ? [...L.slice(0, 2), 'and more'] : L).map(sentence).join(', ');
    const more_ = others.filter(x => !x.startsWith('Or'));
    return [
      chosen.length ? sentenceCase(chosen.map(sentence).join(', ')) : 'As suggested',
      [
        numbers.length && `${sentenceCase(short(numbers))}.`,
        more_.length &&
          `${chosen.length || numbers.length ? 'Also to choose' : 'To choose'}: ${short(more_)}.`,
      ]
        .filter(Boolean)
        .join(' '),
    ];
  }

  /* an added calculation asks for things that nobody can suggest, so its options start open */
  drawOptions(typing) {
    const { goal: id, params } = this.d;
    const { common, rest } = this.optionLists(params);
    const some = common.length + rest.length > 0;
    const own = some && !GOAL_OPTIONS[id];
    if (this.optionsFor !== id) {
      this.options.el.open = own;
      this.compared = null;
    }
    this.optionsFor = id;
    this.options.el.hidden = !some;
    if (!some) return;
    const words = own ? ['What this calculation asks for'] : this.optionWords(params);
    this.options[typing ? 'say' : 'show'](...words);
  }

  optionFields(p) {
    const { common, rest } = this.optionLists(p);
    this.orders = ['magnetic', 'stability', 'facets'].includes(this.d.goal) && h('div.orders');
    this.showOrders(this.compared);
    return h(
      'div.gap',
      this.orders,
      common.length > 0 && this.optionGroup(p, common),
      rest.length > 0 &&
        (common.length > 0
          ? h(
              'div.stack',
              more('More options', '', () => this.optionGroup(p, rest)),
            )
          : this.optionGroup(p, rest)),
    );
  }

  /* what this run will compare: arrangements of moments, or crystals */
  showOrders(list) {
    this.compared = list;
    if (!this.orders || !list) return;
    clear(
      this.orders,
      list.map(o =>
        h(
          'div',
          h('b', o.name),
          h(
            'span.muted.small',
            `${o.note} ${o.atoms} atom${o.atoms > 1 ? 's' : ''}, k-points ${o.kpts.join(' × ')}`,
          ),
        ),
      ),
    );
  }

  optionGroup(p, list) {
    const o = p.options;
    const put = (k, v) => {
      o[k] = v;
      this.drawOptions(true);
      this.preview();
    };
    const fields = [];
    const choices = [];
    const checks = [];
    for (const option of list) {
      const [key, label, standard, hint, kind, picks] = option;
      const value = o[key] ?? standard;
      const set = v => put(key, v);
      if (kind === 'check') checks.push(check(label, value, set, hint));
      else if (kind === 'choice') choices.push(this.optionChoice(label, value, picks, set));
      else if (kind === 'menu') fields.push(field(label, select(picks, value, set), hint));
      else if (kind === 'pick') choices.push(this.optionPick(p, option, value, set));
      else if (kind === 'sci') fields.push(sciField(label, value, set, hint));
      else if (kind === 'text' || kind === 'list') {
        const read = x =>
          kind === 'text' || !x.trim()
            ? x.trim()
            : x
                .trim()
                .split(/[\s,x×]+/)
                .map(Number);
        const shown = Array.isArray(value) ? value.join(' ') : value;
        fields.push(
          field(label, h('input', { value: shown, oninput: e => set(read(e.target.value)) }), hint),
        );
      } else fields.push(numField(label, value, set, {}, hint));
    }
    return h('div.gap', choices, fields.length > 0 && h('div.fields', fields), checks);
  }

  /* one of a few */
  optionChoice(label, value, picks, set) {
    const reason = v => (picks.find(q => q[0] === v) || [])[2];
    const why = h('span.hint', reason(value));
    return h(
      'div.f',
      h('span', label),
      seg(
        picks.map(q => [q[0], q[1]]),
        value,
        v => {
          why.textContent = reason(v);
          set(v);
        },
        label,
      ),
      why,
    );
  }

  /* any of a few; other options can depend on them */
  optionPick(p, [, label, , hint, , picks], value, set) {
    const on = new Set(value);
    const flip = (id, v) => {
      if (v) on.add(id);
      else on.delete(id);
      set(picks.map(q => q[0]).filter(q => on.has(q)));
      this.drawOptions();
    };
    return h(
      'div.gap',
      h('div', h('b', label), h('p.muted.small', hint)),
      picks
        .filter(q => KERNEL_APPLIES(q[0], p, this.d.material))
        .map(([id, name, why]) => check(name, on.has(id), v => flip(id, v), why)),
    );
  }

  expertFields(p, changed) {
    const d = this.d;
    return h(
      'div.gap',
      h(
        'div.fields',
        sciField(
          'Convergence limit',
          p.conv,
          v => changed('conv', v),
          'Relative energy change at which the electron cycle stops.',
        ),
        numField(
          'Largest force left (eV/Å)',
          p.fmax,
          v => changed('fmax', v),
          { step: 0.005 },
          'For relaxations.',
        ),
        numField(
          'Processor cores',
          d.cores ?? S.boot.cores,
          v => {
            d.cores = v;
            this.preview();
          },
          { min: 1 },
          `This computer has ${S.boot.cores} free for Studio. A cluster uses the number set in Settings.`,
        ),
      ),
      ['gpaw', 'qe', 'abinit'].includes(p.engine) &&
        check(
          'Smaller steps towards the answer',
          !!p.careful,
          v => changed('careful', v),
          'For a run that did not settle. The result is the same; it takes up to about twice as long.',
        ),
      check(
        'Keep wavefunctions and scratch files',
        !!p.options.keep_files,
        v => {
          p.options.keep_files = v;
          this.preview();
        },
        'They can take many gigabytes. Needed only to continue by hand.',
      ),
    );
  }

  /* ---- a set of calculations */
  async makePlan(again) {
    const d = this.d;
    const { structure, gap, unpaired } = d.material;
    const about = { structure, gap, unpaired, quality: d.quality, cores: d.coreCount() };
    const { steps } = await api('recipe', { ...about, recipe: d.recipe });
    const off = again ? d.plan.filter(s => !s.on).map(s => s.id) : [];
    d.plan = steps.map(s => ({ ...s, on: !s.skip && !off.includes(s.id) }));
    this.plan.el.open = true;
    this.drawPlan();
  }

  drawPlan() {
    const L = this.d.plan;
    const n = L.filter(s => s.on).length;
    this.plan.show(
      `${n} ${n === 1 ? 'calculation' : 'calculations'}`,
      L[0] && L[0].id === 'relax'
        ? 'Each gets the settings that suit it. The relaxation runs first, and all later steps use the relaxed crystal.'
        : 'Each gets the settings that suit it.',
    );
  }

  planBody() {
    const describe = ({ params: p }) =>
      `${fn(p.functional).name}, ${p.ecut} eV, ${p.kpts.join(' × ')} k-points${p.soc ? ', spin-orbit' : ''}`;
    return h(
      'div.gap',
      this.d.plan.map(s =>
        h(
          'label.c.timed',
          h('input', {
            type: 'checkbox',
            checked: s.on,
            disabled: !!s.skip,
            onchange: e => {
              s.on = e.target.checked;
              this.drawPlan();
              this.review();
            },
          }),
          h('span', h('b', s.label), h('span.hint', s.skip ? ang(s.skip) : describe(s))),
          !s.skip && h('span.time', dur(s.seconds)),
        ),
      ),
    );
  }

  /* above the button: this computer or a cluster */
  where() {
    const d = this.d;
    return whereToRun(d.place, v => {
      d.place = v;
      keep.set('cluster', v);
      this.drawAccuracy().catch(() => null);
      (d.mode === 'recipe' ? this.makePlan(true) : Promise.resolve()).then(() => this.review());
    });
  }
  /* can the chosen program be started where the run will go? What a cluster has is not known here. */
  startable() {
    const { runs, id } = engine(this.d.params.engine);
    return runs && (!!this.d.cluster() || !!(S.boot.status[id] || {}).ok);
  }

  /* time and button, always in sight; below them what else there is to know. Without a time something is still wrong */
  settle(cost, button, ...rest) {
    const why = () => this.side.scrollIntoView({ block: 'center', behavior: 'smooth' });
    clear(
      this.bar,
      cost ||
        h(
          'div.cost',
          h('b', 'Not ready yet'),
          h('button.quiet.why', { type: 'button', onclick: why }, 'See what is missing'),
        ),
      button,
    );
    clear(this.side, rest);
  }

  /* ---- right column: what will happen, problems, start */
  async review() {
    const d = this.d;
    if (d.mode === 'recipe') return this.reviewRecipe();
    if (!d.params) return undefined; // the advice is still on its way
    if (d.also.length) return this.reviewMany();
    const request = d.request();
    const token = (this.token = (this.token || 0) + 1);
    const pair = d.pair && d.canPair();
    let v;
    let other = 0; // seconds of the second run of a pair
    try {
      v = await api('preview', request);
      if (pair) {
        const without = await api('preview', { ...request, params: { ...request.params, soc: false } });
        other = without.estimate ? without.estimate.seconds : 0;
      }
    } catch (e) {
      v = { problems: [{ level: 'error', text: e.message }], files: {}, steps: [] };
    }
    if (token !== this.token) return undefined;
    const e = v.estimate;
    const blocked = v.problems.some(x => x.level === 'error');
    const engineInfo = engine(d.params.engine);
    const ready = this.startable();
    const start = (startNow, label, cls) =>
      h(
        'button' + cls,
        {
          disabled: blocked || (startNow && !ready),
          onclick: guard(async () => {
            if (startNow && pair) return this.startPair();
            const { id } = await api('launch', {
              ...d.request(),
              start: startNow,
              files: d.files || undefined,
            });
            S.mem.draft = null;
            return go('run/' + id);
          }),
        },
        label,
      );
    this.showOrders(v.orders);
    return this.settle(
      e && !blocked && h('div.cost', h('span.muted', 'Takes about'), h('b', dur(e.seconds + other))),
      start(true, pair ? 'Start both' : 'Start', '.primary.big'),
      v.problems.map(x =>
        h(
          'div.msg.' + (x.level === 'error' ? 'bad' : 'warn'),
          ang(x.text),
          x.fix === 'pseudos' &&
            h(
              'div',
              { style: { marginTop: '8px' } },
              getPseudos(() => this.review()),
            ),
        ),
      ),
      this.where(),
      !ready &&
        !blocked &&
        h(
          'p.muted.small',
          engineInfo.runs
            ? `${engineInfo.name} was not found on this computer. Save a draft and download it for another machine, or set its location in `
            : `${engineInfo.name} needs a licence, so Studio writes its input files but does not start it. Save a draft and download it. Locations are in `,
          link('#/settings', 'Settings'),
          '.',
        ),
      h('div.stack', this.beforeStart(v, request, start(false, 'Save as draft', '.sm'), !ready)),
    );
  }

  /* name, input files and size of the problem, for those who want to look before they start */
  beforeStart({ estimate: e, files }, request, draft, open) {
    const d = this.d;
    return more(
      'Name, input files, size',
      '',
      () =>
        h(
          'div.gap',
          field(
            'Name',
            h('input', { value: d.name ?? request.name, oninput: x => (d.name = x.target.value) }),
          ),
          h(
            'div.row',
            Object.keys(files).length > 0 &&
              h(
                'button.sm',
                { onclick: () => this.editFiles({ files }) },
                d.files ? 'Input files (edited)' : 'See the input files',
              ),
            draft,
          ),
          e &&
            kv([
              ['Time', `${dur(e.low)} to ${dur(e.high)} on ${CORES(d.coreCount())}`],
              ['Memory', e.memory_GB < 0.1 ? 'under 0.1 GB' : `about ${fmt(e.memory_GB, 2)} GB`],
              ['Different k-points', e.k_points],
              ['Plane waves', Math.round(e.plane_waves).toLocaleString('en')],
              ['Bands', e.bands],
            ]),
        ),
      open,
    );
  }

  /* the same calculation without and with spin-orbit coupling, as one set */
  async startPair() {
    const r = this.d.request();
    const group = `${r.goal}-soc-${Date.now().toString(36)}`;
    for (const soc of [false, true]) {
      const label = soc ? 'With spin-orbit coupling' : 'Without spin-orbit coupling';
      await api('launch', {
        ...r,
        name: `${r.name}, ${sentence(label)}`,
        params: { ...r.params, soc },
        group,
        group_name: `${r.name}, with and without spin-orbit coupling`,
        step_label: label,
      });
    }
    S.mem.draft = null;
    go('sheet/' + group);
  }

  /* the same calculation for several materials */
  async reviewMany() {
    const d = this.d;
    const token = (this.token = (this.token || 0) + 1);
    const request = d.requestMany();
    let plan;
    try {
      ({ plan } = await api('screen', request));
    } catch (e) {
      if (token === this.token) this.settle(null, null, errorBox(e));
      return undefined;
    }
    if (token !== this.token) return undefined;
    const on = plan.filter(s => !s.skip);
    const off = plan.filter(s => s.skip);
    const ready = this.startable();
    return this.settle(
      h(
        'div.cost',
        h('span.muted', `${on.length} materials, together about`),
        h('b', dur(on.reduce((t, s) => t + s.seconds, 0))),
      ),
      h(
        'button.primary.big',
        {
          disabled: !on.length || !ready,
          onclick: guard(async () => {
            const { group } = await api('launch_screen', request);
            S.mem.draft = null;
            go('sheet/' + encodeURIComponent(group));
          }),
        },
        'Start all',
      ),
      off.length > 0 &&
        h(
          'div.msg.warn',
          h('b', 'Left out: '),
          off.map(s => `${s.name} (${s.skip.replace(/\.$/, '')})`).join('; '),
        ),
      this.where(),
      !ready &&
        h(
          'p.muted.small',
          `${engine(d.params.engine).name} cannot be started here. Choose another program under Method.`,
        ),
      check('Relax each crystal first', d.relaxed, v => {
        d.relaxed = v;
        this.review();
      }),
      h(
        'div.stack',
        more('Each material', 'settings and time', () =>
          h(
            'div.gap',
            h(
              'p.muted.small',
              'All use the same functional and program, so that the results can be compared. The k-point grid follows the size of each cell.',
            ),
            table(
              ['Material', 'k-points', 'Time'],
              on.map(s => [formulaOr(s.name), s.params.kpts.join('×'), dur(s.seconds)]),
            ),
          ),
        ),
      ),
    );
  }

  reviewRecipe() {
    const d = this.d;
    if (!d.plan) return undefined;
    const on = d.plan.filter(s => s.on);
    return this.settle(
      h(
        'div.cost',
        h(
          'span.muted',
          on.length === 1 ? 'One calculation, about' : `${on.length} calculations, together about`,
        ),
        h('b', dur(on.reduce((t, s) => t + s.seconds, 0))),
      ),
      h(
        'button.primary.big',
        {
          disabled: !on.length,
          onclick: guard(async () => {
            const m = d.material;
            const { group } = await api('launch_recipe', {
              recipe: d.recipe,
              steps: on.map(s => s.id),
              structure: m.structure,
              quality: d.quality,
              gap: m.gap,
              unpaired: m.unpaired,
              gap_exp: m.gap,
              name: m.name,
              material_id: m.id,
              ...d.target(),
            });
            S.mem.draft = null;
            go('sheet/' + encodeURIComponent(group));
          }),
        },
        on.length === 1 ? 'Start' : 'Start all',
      ),
      h(
        'p.muted.small',
        `A rough estimate for ${CORES(d.coreCount())}${d.cluster() ? '' : '. They run one after the other'}; at the end one property sheet collects every number.`,
      ),
      this.where(),
    );
  }

  editFiles(v) {
    const d = this.d;
    const files = { ...v.files, ...(d.files || {}) };
    const names = Object.keys(files);
    const area = h('textarea.mono', {
      rows: 26,
      spellcheck: 'false',
      wrap: 'off',
      style: { fontSize: '.8rem' },
    });
    let current = names[0];
    const open = n => {
      current = n;
      area.value = files[n];
    };
    area.addEventListener('input', () => (files[current] = area.value));
    open(current);
    const box = dialog(
      'Input files',
      h(
        'div.gap',
        h(
          'p.muted.small',
          'This is exactly what will run. You can edit it. If you change a setting on the page afterwards, the files are written again.',
        ),
        names.length > 1 &&
          (names.length < 7 ? seg(names, current, open, 'File') : select(names, current, open)),
        area,
        h(
          'div.row',
          h(
            'button.primary',
            {
              onclick: () => {
                d.files = names.some(n => files[n] !== v.files[n]) ? files : null; // looked at is not changed
                box.close();
                this.review();
              },
            },
            'Use these files',
          ),
          h('button', { onclick: () => copy(area.value) }, 'Copy'),
          h('button', { onclick: () => save(current, area.value) }, 'Download'),
          h(
            'button.quiet',
            {
              onclick: () => {
                d.files = null;
                box.close();
                this.review();
              },
            },
            'Discard changes',
          ),
        ),
        v.script && more('Shell script', 'how to run it on another machine', h('div.code', v.script)),
      ),
      true,
    );
  }
}

/* ---- functionals, also used on the Methods page */

function functionalPick(f, fit, pressed, on) {
  const tag = fit && FIT[fit.fit];
  return h(
    'button.pick',
    {
      type: 'button',
      'aria-pressed': String(pressed),
      'aria-disabled': String(!!fit && fit.fit === 'no'),
      onclick: on,
    },
    h('div.row.between', h('b', f.name), tag && h('span.tag.' + fit.fit, tag)),
    h('small', ang(f.short)),
  );
}

/* brief: one sentence, the rest folded */
function functionalFacts(f, brief) {
  const test = S.boot.tests[f.id] || {};
  const ran = Object.entries(test).filter(([, t]) => t.ok);
  const gaps = Object.entries(S.boot.accuracy).filter(([, a]) => a[f.id] != null);
  const list = (title, L) =>
    h(
      'div',
      h('h4', title),
      h(
        'ul.tight',
        L.map(t => h('li', t)),
      ),
    );
  const uses = h('div.grid.fit', list('Use it for', f.use), list('Avoid it for', f.avoid));
  const data = [
    kv([
      ['Band gaps', f.gap],
      ['Lattice constants', f.lattice],
      ['Time', COST[f.cost]],
      ['Reference', doi(f.ref)],
      [
        'Tested on Si',
        ran.length ? ran.map(([e, t]) => `${engine(e).name}: gap ${fmt(t.gap, 3)} eV`).join('; ') : null,
      ],
    ]),
    gaps.length > 0 &&
      more('Gaps computed in this project', `${gaps.length} crystals, against experiment`, () =>
        table(
          ['Crystal', `${f.name} (eV)`, 'Measured (eV)', 'Difference'],
          gaps.map(([m, a]) => [
            m.replace('_', ' '),
            a[f.id].toFixed(2),
            a.expt.toFixed(2),
            (a[f.id] - a.expt >= 0 ? '+' : '−') + Math.abs(a[f.id] - a.expt).toFixed(2),
          ]),
          { num: [1, 2, 3] },
        ),
      ),
  ];
  return h(
    'div.gap',
    h('p', h('b', f.name + '. '), ang(f.short)),
    !brief && uses,
    h(
      'div.stack',
      brief
        ? more('When to use it', 'strengths, weaknesses, accuracy, reference', () => h('div.gap', uses, data))
        : more('Accuracy, cost and reference', '', () => h('div.gap', data)),
    ),
  );
}

/* all functionals by family, with a filter */
function functionalList(all, fits, current, choose) {
  const out = h('div.stack');
  const draw = q => {
    const groups = {};
    for (const f of all) {
      const text = `${f.name} ${f.short} ${f.group} ${f.year || ''}`.toLowerCase();
      if (!q || text.includes(q.toLowerCase())) (groups[f.group] = groups[f.group] || []).push(f);
    }
    clear(
      out,
      Object.entries(groups).map(([g, L]) =>
        more(
          g,
          L.map(f => f.name).join(', '),
          () =>
            h(
              'div.picks',
              L.map(f => functionalPick(f, fits && fits[f.id], f.id === current, () => choose(f))),
            ),
          q ? 'always' : L.some(f => f.id === current),
        ),
      ),
      more(
        'Expert',
        `combine any of ${S.boot.libxc_usable} parts from the libxc library`,
        () =>
          h(
            'div.picks',
            functionalPick(S.boot.custom, null, current === 'libxc', () => choose(S.boot.custom)),
          ),
        current === 'libxc',
      ),
    );
  };
  draw('');
  return h(
    'div.gap',
    h('input', {
      type: 'search',
      placeholder: 'Filter, for example: van der Waals, hybrid, 2020',
      oninput: e => draw(e.target.value),
    }),
    out,
  );
}

/* choose one XC, or one X and one C, from the full libxc list */
const PART = { X: 'exchange', C: 'correlation', XC: 'both' };
const words = q => (q || '').toLowerCase().split(/\s+/).filter(Boolean);
const about = x => `${x.id} ${x.name} ${PART[x.kind]} ${x.refs.map(r => r[0]).join(' ')}`.toLowerCase();
function libxcPicker(chosen, changed) {
  const out = h('div');
  const list = h('div');
  const show_ = () =>
    clear(
      list,
      chosen.length
        ? chosen.map(n =>
            h(
              'button.chip',
              {
                type: 'button',
                'aria-pressed': 'true',
                title: 'Remove',
                onclick: () => {
                  chosen.splice(chosen.indexOf(n), 1);
                  show_();
                  changed();
                },
              },
              n,
              ' ×',
            ),
          )
        : h('span.muted.small', 'Nothing chosen yet.'),
    );
  const draw = later(q => {
    const hits = S.libxc.filter(x => x.usable && words(q).every(w => about(x).includes(w))).slice(0, 40);
    clear(
      out,
      table(
        ['Name', 'Kind', 'Part', 'Description', 'Gap of Si (eV)', ''],
        hits.map(x => [
          h('code', x.id),
          x.family.replace('HYB_', 'hybrid ').replace('MGGA', 'meta-GGA'),
          PART[x.kind],
          x.name,
          x.si_gap,
          h(
            'button.sm',
            {
              type: 'button',
              onclick: () => {
                const same = chosen.findIndex(
                  n => n.includes('_XC_') || x.kind === 'XC' || n.includes(`_${x.kind}_`),
                );
                if (x.kind === 'XC') chosen.length = 0;
                else if (same >= 0) chosen.splice(same, 1);
                chosen.push(x.id);
                show_();
                changed();
              },
            },
            'Use',
          ),
        ]),
        { scroll: true },
      ),
    );
  }, 120);
  const box = h(
    'div.gap',
    h(
      'p',
      h('b', 'Any libxc functional. '),
      'Choose one combined functional, or one exchange and one correlation part. Hybrids (names with HYB) run in the built-in engine only.',
    ),
    h('div.row', list),
    h('input', {
      type: 'search',
      placeholder: `Search ${S.boot.libxc_usable} functionals by name, author or year`,
      'aria-label': 'Search libxc',
      oninput: e => draw(e.target.value),
    }),
    out,
  );
  show_();
  into(
    out,
    async () => {
      await loadLibxc();
      draw('');
      return null;
    },
    'Loading the list…',
  );
  return box;
}
