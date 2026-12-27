/* The pages: their names, drawings and places in the menu. */
import { h, icon } from './dom.js';

export const WORKPLACES = [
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

export const workplace = ([id, name, text]) =>
  h('a.bench_', { href: '#/' + id }, icon(ICON[id]), h('span', h('b', name), h('small', text)));

export const ICON = {
  home: '<path d="M4 20V10l8-6 8 6v10h-6v-6h-4v6z"/>',
  gallery: '<path d="M3 5h18v14H3z"/><path d="M3 16l5-5 4 4 3-3 6 5"/><circle cx="15.5" cy="9" r="1.4"/>',
  materials: '<path d="M12 3l8 4.5v9L12 21l-8-4.5v-9z"/><path d="M4 7.5l8 4.5 8-4.5M12 12v9"/>',
  new: '<path d="M12 5v14M5 12h14"/>',
  runs: '<path d="M4 19V9M10 19V5M16 19v-7M21 19H3"/>',
  interfaces: '<path d="M3 5h8v14H3zM13 5h8v14h-8z"/>',
  defects:
    '<circle cx="6" cy="6" r="2"/><circle cx="18" cy="6" r="2"/><circle cx="6" cy="18" r="2"/><circle cx="18" cy="18" r="2"/><circle cx="12" cy="12" r="3.2" fill="currentColor"/>',
  hops: '<circle cx="5" cy="17" r="2.4"/><circle cx="19" cy="17" r="2.4"/><path d="M5 11c2-8 12-8 14 0M19 11l-3-1M19 11l1-3"/>',
  synthesis:
    '<path d="M9 3h6M10 3v6L4.8 18a2 2 0 0 0 1.8 3h10.8a2 2 0 0 0 1.8-3L14 9V3"/><path d="M7.5 15h9"/>',
  rates: '<path d="M3 19c4 0 5-13 9-13s4 13 9 13"/><path d="M3 21h18"/>',
  tools: '<path d="M4 9h16v11H4zM9 9V5h6v4M4 14h16"/>',
  neutrons: '<circle cx="12" cy="12" r="2.6"/><path d="M2 12h5M17 7l4-4M17 17l4 4M15.5 12H22"/>',
  toolbox: '<path d="M14 7a4 4 0 0 1 5-4l-2.5 2.5 2 2L21 5a4 4 0 0 1-5 5L8 18a2 2 0 0 1-3-3z"/>',
  own: '<path d="M4 4h7v7H4zM13 13h7v7h-7zM4 13h7v7H4z"/><path d="M16.5 4v7M13 7.5h7"/>',
  methods: '<path d="M4 5h16M4 10h16M4 15h10M4 20h7"/>',
  speed: '<path d="M4 17a8 8 0 1 1 16 0"/><path d="M12 17l4-6"/>',
  guide: '<path d="M5 4h10a4 4 0 0 1 4 4v12H9a4 4 0 0 1-4-4z"/><path d="M9 9h6M9 13h6"/>',
  help: '<circle cx="12" cy="12" r="9"/><path d="M9.4 9.4a2.7 2.7 0 1 1 3.9 2.6c-.9.5-1.3 1-1.3 2M12 17v.1"/>',
  settings:
    '<circle cx="12" cy="12" r="3"/><path d="M12 3v3M12 18v3M3 12h3M18 12h3M5.6 5.6l2.1 2.1M16.3 16.3l2.1 2.1M5.6 18.4l2.1-2.1M16.3 7.7l2.1-2.1"/>',
};

/* the menu: [page, name, pages inside it]. Those are listed while one of them is open; before that the page itself introduces them */
export const MENU = [
  ['home', 'Start'],
  ['new', 'New calculation'],
  ['runs', 'Runs'],
  ['materials', 'Materials'],
  ['gallery', 'Gallery'],
  ['tools', 'Tools', WORKPLACES.map(([id, name]) => [id, name])],
  [
    'guide',
    'Guide',
    [
      ['methods', 'Functionals, programs'],
      ['speed', 'Speed'],
    ],
  ],
  ['settings', 'Settings'],
];

export const PAGES = MENU.flatMap(([id, name, inside = []]) => [[id, name], ...inside]);

/* always in sight at the top of a narrow window */
export const ALWAYS = {
  home: 'Start',
  new: 'New',
  runs: 'Runs',
  materials: 'Materials',
  gallery: 'Gallery',
  tools: 'Tools',
};

export const PARENT = { material: 'materials', run: 'runs', sheet: 'runs', compare: 'runs', report: 'runs' };
