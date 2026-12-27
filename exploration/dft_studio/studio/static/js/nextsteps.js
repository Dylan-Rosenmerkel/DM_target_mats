/* What to do with a finished run: the calculations that follow from it, and the pages that go on with its results. */
import { calcList, suits } from './calculations.js';
import { guard } from './dialogs.js';
import { h } from './dom.js';
import { go } from './route.js';
import { S } from './state.js';
import { repeat, structureFromRun } from './status.js';

/* {goal of the run: [[what the button says, the goal that it opens with the crystal of the run, why]…]} */
const LOSS = ['Loss function', 'optics', 'What the crystal absorbs, and the start of a rate estimate.'];
const ELASTIC = ['Elastic constants', 'elastic', 'Checks the sound speeds.'];
const CONDUCT = ['Heat conduction', 'conduct', 'How vibrations collide, and how much heat they carry.'];
const FOLLOWS = {
  relax: [
    [
      'Compute with this structure',
      'bands',
      'Bands, optics and phonons should start from the relaxed crystal.',
    ],
  ],
  scf: [['Draw the bands', 'bands', 'Shows where in momentum the gap lies and how heavy the carriers are.']],
  bands: [LOSS],
  wannier: [LOSS],
  edges: [LOSS],
  berry: [LOSS],
  topology: [['GW gap', 'gw', 'Shows whether the order of the levels at the gap survives a better theory.']],
  gw: [
    [
      'Loss function',
      'optics',
      'Give the GW gap as the true gap there, and the absorption starts at the right energy.',
    ],
  ],
  magnetic: [
    [
      'Bands in this order',
      'bands',
      'Starts from the arrangement that came out lowest. The gap of a magnet depends on its order.',
    ],
  ],
  stability: [
    [
      'Phonons',
      'phonons',
      'Low energy is one half of stability; the crystal must not fall apart by vibrating either.',
    ],
  ],
  facets: [
    [
      'Relax the cell first',
      'relax',
      'A crystal at the lattice constant of its own functional has no strain that a slab could release.',
    ],
  ],
  adsorb: [
    [
      'Bonds and charges',
      'scf',
      'The guest at its best place: how much charge it takes or gives, and what holds it.',
    ],
  ],
  stm: [['Levels against vacuum', 'slab', 'The same surface: its work function, and where its bands lie.']],
  eos: [['Relax the atoms', 'relax', 'The equation of state only scales the cell.']],
  tc: [['Density of states', 'dos', 'Shows which orbitals carry the electrons at the Fermi level.']],
  phonons: [
    [
      'Heat and expansion',
      'heat',
      'Vibrations at several sizes: the length at room temperature, and why it grows.',
    ],
    CONDUCT,
    ELASTIC,
  ],
  heat: [CONDUCT],
  dfpt: [ELASTIC],
};

const page = (href, label) => h('a.btn', { href }, label);
const runOf = d => encodeURIComponent(d.job.id);
const ordered = d => d.job.goal === 'magnetic' && d.extra.magnetic && d.extra.magnetic.kind !== 'none';

/* Each step is [button or link, why], or nothing where it does not fit the run */
function rates(d) {
  const { optics, momentum, migdal, dots, phonons } = d.extra;
  const vibrates = phonons && !['tc', 'dynamics'].includes(d.job.goal);
  return (
    (optics || momentum || migdal || dots?.momentum || vibrates) && [
      page('#/rates?m=' + encodeURIComponent('job:' + d.job.id), 'Dark-matter rates'),
      'Uses this response in the Rate Lab.',
    ]
  );
}
const making = d =>
  d.job.goal === 'stability' &&
  d.extra.stability?.elements.length > 1 && [
    page('#/synthesis?run=' + runOf(d), 'Can it be made?'),
    'Adds heat, gases, starting materials and the first small crystals to these energies.',
  ];
function calculations(d) {
  const { id, goal } = d.job;
  if ((goal === 'scf' && d.results?.bands) || (goal === 'magnetic' && !ordered(d))) return [];
  return (FOLLOWS[goal] || []).map(([label, next, why]) => {
    const start = guard(async () => {
      await structureFromRun(id);
      go('new?goal=' + next);
    });
    return [h('button', { onclick: start }, label), why];
  });
}
/* needs the orbitals of a Wannier model, which a run of the built-in engine does not have */
const terms = d =>
  ['wannier', 'edges', 'berry', 'hamiltonian'].includes(d.job.goal) &&
  !d.results?.patches &&
  !S.snapshot && [
    page('#/own/hamiltonian?base=' + runOf(d), 'Add terms to these bands'),
    'A field, strain, magnetism, pairing or your own: see at once what it does.',
  ];
function settingsFound(d) {
  const found = Object.entries(d.extra.recommend || {}).filter(([, v]) => v.converged);
  if (d.job.goal !== 'converge' || !found.length) return null;
  const params = Object.fromEntries(found.map(([k, v]) => [k, v.value]));
  const said = found.map(([k, v]) =>
    k === 'ecut' ? `Cutoff ${v.value} eV` : `${v.value.join(' × ')} k-points`,
  );
  return [
    h('button', { onclick: () => repeat(d.job, { goal: 'scf', params }) }, 'Run with the settings found'),
    said.join(', ') + '.',
  ];
}
const neutrons = d =>
  (ordered(d) || ['phonons', 'heat', 'conduct', 'dfpt', 'dynamics'].includes(d.job.goal)) && [
    page('#/neutrons?run=' + runOf(d), 'Neutrons'),
    'What a spectrometer or a diffractometer would record.',
  ];
function ownCalculations(d) {
  const fits = calcList().filter(x => suits(x, d.holds || []));
  if (!fits.length || ['own', 'hamiltonian'].includes(d.job.engine)) return null;
  return [
    page('#/own/calculation?base=' + runOf(d), 'Own calculation'),
    `${fits.length > 1 ? `${fits.length} ready ones fit` : 'One ready one fits'} this run.`,
  ];
}

export function nextSteps(d) {
  if (d.state.collect_error) return null; // first its own results
  const L = [
    rates(d),
    making(d),
    ...calculations(d),
    terms(d),
    settingsFound(d),
    neutrons(d),
    ownCalculations(d),
  ].filter(Boolean);
  if (!L.length) return null;
  return [
    h('h2', 'What next'),
    h(
      'div.next',
      L.map(([button, why]) => h('div', button, h('p.muted.small', why))),
    ),
  ];
}
