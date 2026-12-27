/* The page of the special tools: what each of them is for. */
'use strict';
const WORKPLACES = [
  [
    'interfaces',
    'Interfaces',
    'Join two crystals, cut a surface, let a molecule land on it, or build a quantum dot.',
  ],
  ['defects', 'Defects and doping', 'Exchange, remove or add an atom, and see what it does to the crystal.'],
  ['hops', 'Hops and barriers', 'How easily an atom gets to its next place.'],
  ['synthesis', 'Can it be made?', 'Which starting materials react to it, at which temperature.'],
  ['rates', 'Rate Lab', 'From a Lagrangian to dark-matter events per kilogram and year.'],
  ['neutrons', 'Neutrons', 'Diffraction, vibrations and spin waves as a spectrometer records them.'],
  ['toolbox', 'Toolbox', 'Units, carriers, junctions, solar cells: quick answers without a calculation.'],
  ['own', 'Add your own', 'Functionals, Lagrangians, Hamiltonians and calculations written by you.'],
];
const workplace = ([id, name, text]) =>
  h('a.bench_', { href: '#/' + id }, icon(ICON[id]), h('span', h('b', name), h('small', text)));

page('tools', box => {
  add(box, [
    head('Tools', 'For everything that goes beyond one crystal and one question.'),
    h('div.benches', WORKPLACES.map(workplace)),
  ]);
});
