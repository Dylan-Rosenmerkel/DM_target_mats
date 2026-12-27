/* Help on the page that is open: what one can do there, what comes next, and where the guide says more */
import { dialog } from './dialogs.js';
import { h } from './dom.js';
import { ARTICLES } from './guide.js';
import { link } from './pieces.js';
import { route } from './route.js';
import { allRuns, S } from './state.js';
import { active } from './status.js';

/* the article of the guide about each question */
const ABOUT = {
  scf: 'dft',
  relax: 'structures',
  bands: 'gaps',
  dos: 'dft',
  converge: 'settings',
  eos: 'structures',
  optics: 'optics',
  phonons: 'phonons',
  dynamics: 'motion',
  heat: 'heat',
  conduct: 'conduct',
  elastic: 'dft',
  slab: 'interfaces',
  stm: 'stm',
  adsorb: 'adsorb',
  ribbon: 'edges',
  dots: 'dots',
  interface: 'interfaces',
  defect: 'doping',
  barrier: 'hops',
  dfpt: 'phonons',
  tc: 'superconductors',
  tddft: 'optics',
  plasmon: 'plasmons',
  wannier: 'wannier',
  edges: 'edges',
  berry: 'berry',
  gw: 'gaps',
  topology: 'topology',
  magnetic: 'magnets',
  stability: 'stability',
  facets: 'facets',
  transport: 'transport',
  migdal: 'dm',
  hamiltonian: 'hamiltonian',
};
const aboutGoal = g => ABOUT[g] || 'own';

export const STEP_HELP = {
  material: {
    title: 'Choose a material',
    can: [
      'Type a formula or a name, or press one of the crystals below.',
      '"Browse all" shows the library with filters: metals, layers, molecules, porous crystals and more.',
      'Not in the library? "Use a file, a formula or a database" opens a CIF or POSCAR file, searches the online databases, or guesses the structure from the formula alone.',
    ],
    next: 'Then you choose what you want to know about it.',
    guide: ['structures'],
  },
  question: {
    title: 'Choose a question',
    can: [
      'Press the question that you want answered. Studio finds the method and all settings.',
      'Every group has its own questions. The search looks through all of them: try gap, heat, stiffness or magnet.',
      'New to a material? "Ground state and gap" is the quickest look at it.',
      '"Several at once" runs a whole set and collects the numbers on one page.',
    ],
    next: 'Then you see the settings and the time it takes. Nothing starts before you press Start.',
    guide: ['start', 'dft'],
  },
  settings: {
    title: 'Check the settings, then start',
    can: [
      'All settings are filled in for this material and this question. You can press Start at once.',
      'Accuracy: "Quick look" for a first try, "Standard" for most conclusions, "Tight" for a paper.',
      'Method, Options and Grid say what was chosen. "Change" opens each of them, with the reason for the suggestion.',
      'A coloured message says when something does not fit, and what to do about it.',
    ],
    next: 'After Start you see the progress, then the result. You can close the page: the run goes on, and you find it under Runs.',
  },
};
export const HELP = {
  home: {
    title: 'Start here',
    can: [
      'Type a material, look at it in 3D, and press a question about it.',
      'Below you find your latest runs, or finished examples as long as you have none.',
    ],
    next: 'A question leads to its settings, which are filled in already. There you press Start.',
    guide: ['start', 'dft'],
  },
  runs: {
    title: 'Your runs',
    can: [
      'Every calculation is one line: what was asked, the answer, the method, and when. Press a line to open it.',
      'The buttons above the table show only the running, the finished or the failed ones, or those with a star.',
      'Runs that were started together stand in one line. Press it to see them one by one.',
      '"Open results" reads a calculation that was made somewhere else.',
    ],
    next: 'To lay several results over each other, open one of them and press Compare.',
    guide: ['start', 'elsewhere'],
  },
  sheet: {
    title: 'Property sheet',
    can: [
      'All numbers of the runs that were started together, in one table.',
      'Each number leads to the run it comes from.',
    ],
    next: 'Open the runs whose checks want a look before you use their numbers.',
    guide: ['start'],
  },
  compare: {
    title: 'Compare runs',
    can: [
      'Tick up to eight runs. Their curves are drawn over each other.',
      'Studio says which settings differ. If more than one does, you cannot tell which of them caused the change.',
    ],
    next: 'Repeat one of the runs with a single setting changed, and compare again.',
    guide: ['start', 'functionals'],
  },
  report: {
    title: 'Report',
    can: [
      'The whole result on pages for paper, with a methods paragraph and the works to cite.',
      'Print it, or save it as PDF from the print dialog of the browser.',
    ],
    next: 'The numbers behind the pictures are under Export on the page of the run.',
  },
  materials: {
    title: 'Materials',
    can: [
      'Type a formula, a name or a property, such as "layered" or "gap<0.5".',
      'Press a crystal to see it in 3D, with its facts and everything your runs found.',
      '"Add a material" takes a file, an entry of an online database, or only a formula.',
    ],
    next: 'On the page of a material press Calculate.',
    guide: ['structures'],
  },
  material: {
    title: 'A material',
    can: [
      'Drag the crystal to turn it. Click one atom for its place, two for the distance, three for the angle.',
      'Under Properties stands every number that your finished runs found, next to the measured one.',
      '"Change the structure" at the end makes a larger cell, a single layer, a strained crystal or an alloy of it.',
    ],
    next: 'Press Calculate to ask something about it.',
    guide: ['structures', 'bonds'],
  },
  gallery: {
    title: 'Gallery',
    can: [
      'Finished results, one for each kind of question. All of them were computed with Studio.',
      'The 3D pictures turn when you drag them.',
      'Press a title to open the whole result with its settings.',
    ],
    next: 'On the page of a result, "Repeat with changes" asks the same of your own material.',
    guide: ['start'],
  },
  tools: {
    title: 'Tools',
    can: [
      'Workplaces for what one crystal and one question do not cover: joining, cutting, exchanging atoms, detectors and neutrons.',
      'Each says in one sentence what it is for.',
    ],
    next: 'Those that build a structure lead on to a normal calculation at the end.',
    guide: ['start'],
  },
  interfaces: {
    title: 'Interfaces, surfaces, ribbons and dots',
    can: [
      'Choose above what to build: two crystals joined, one surface, a guest on it, a ribbon or quantum dots.',
      'The picture changes as you change the crystal, the face or the thickness.',
      'Studio looks for the match of two lattices with the least strain, and lists the others.',
    ],
    next: 'The blue button takes the structure to a calculation, where you see the time before anything starts.',
    guide: ['interfaces', 'edges', 'dots', 'adsorb'],
  },
  defects: {
    title: 'Defects and doping',
    can: [
      'Choose the crystal, then replace, remove or add one atom.',
      'The cell must be large, so that the defect does not feel its own copies. 10 Å is a start; larger is better and slower.',
    ],
    next: '"Calculate the levels" compares the charge states and shows whether the defect gives or takes electrons.',
    guide: ['doping'],
  },
  hops: {
    title: 'Hops and barriers',
    can: [
      'Choose the crystal and what moves: a gap, an extra atom, or a start and an end of your own.',
      'Press Play below the picture to see the way.',
    ],
    next: '"Calculate the barrier" finds the easiest way and how often the atom takes it at each temperature.',
    guide: ['hops'],
  },
  synthesis: {
    title: 'Can it be made?',
    can: [
      'It needs a finished run of the question "Will it exist?". Choose one at the side.',
      'Move the temperature and see which other phases come closer.',
      'Below stand the reactions that would make it, with the energy each sets free.',
    ],
    next: 'If its vibrations are not known yet, compute them: only they tell whether it holds its shape.',
    guide: ['synthesis', 'stability'],
  },
  rates: {
    title: 'Rate Lab',
    can: [
      'Choose the material and how dark matter interacts with it. The formula of the interaction stands above.',
      'Read off the events per kilogram and year, and the lightest particle the material can see.',
      '"Compare with another" adds a second material to the same chart.',
    ],
    next: 'For a material that is not in the list, compute its optical properties. Its run then appears here.',
    guide: ['dm'],
  },
  neutrons: {
    title: 'Neutrons',
    can: [
      'Choose a finished run of the vibrations or of the magnetic order, and the kind of experiment.',
      'Set the energy and the width of your instrument, and put measured data next to the calculation.',
    ],
    next: 'For another crystal compute its phonons first.',
    guide: ['neutrons', 'phonons'],
  },
  toolbox: {
    title: 'Toolbox',
    can: ['Small calculators that answer at once. Press a line to open one, and change its numbers.'],
    next: 'Where a number depends on the material, a DFT run gives a better one.',
    guide: ['doping', 'optics'],
  },
  own: {
    title: 'Add your own',
    can: [
      'Add a functional, an interaction of dark matter, a calculation or a Hamiltonian. Each begins from an example that works.',
      'Studio tries it out and says in which line something is wrong.',
    ],
    next: 'What you add appears in the same menus as everything else.',
    guide: ['own', 'hamiltonian'],
  },
  guide: {
    title: 'Guide',
    can: [
      'Short articles, from the first calculation to the details of each method.',
      'The search looks through all of them. "Words explained" is a small dictionary.',
    ],
    next: 'New here? Read "Your first calculation".',
    guide: ['start', 'words'],
  },
  methods: {
    title: 'Functionals and programs',
    can: [
      'Open a group and press a functional: what it is good for, where it fails, and how far off its band gaps are.',
      'Below stand the programs and what each of them can do.',
    ],
    next: 'Studio suggests a functional for each question. You change it under Method, in a new calculation.',
    guide: ['functionals', 'engines'],
  },
  speed: {
    title: 'Speed',
    can: [
      'Move the sliders and see where the time of a calculation goes.',
      'Below stand the ways to make it faster.',
    ],
    next: 'A new calculation says how long it takes before you start it.',
    guide: ['settings', 'builtin'],
  },
  settings: {
    title: 'Settings',
    can: [
      'See which programs were found. A program without the word "Ready" says what it lacks.',
      'Choose how many cores a calculation may use, and add a cluster.',
      'Back up all your work into one file.',
    ],
    next: 'After a change press "Save and check".',
    guide: ['engines', 'elsewhere'],
  },
};

/* what fits the page that is open, down to the step of a new calculation and the question of a run */
export function helpOf(r) {
  if (r.name === 'new') {
    const d = S.mem.draft;
    const now = document.querySelector('#main .steps [aria-current]')?.dataset.step || 'material';
    const x = STEP_HELP[now];
    return now === 'settings' && d ? { ...x, guide: [aboutGoal(d.goal), 'settings', 'functionals'] } : x;
  }
  if (r.name === 'run') {
    const job = allRuns().find(j => j.id === r.args[0]);
    const s = job?.status;
    const about = job ? [aboutGoal(job.goal)] : [];
    if (s === 'failed' || s === 'stopped')
      return {
        title: s === 'failed' ? 'A run that failed' : 'A run that was stopped',
        can: [
          'The page says in plain words what happened. Below it, a button does what usually helps.',
          '"Start again" repeats the run as it is. "Repeat with changes" opens its settings first.',
          'Files holds everything the program wrote.',
        ],
        next: 'If the same happens again, try the question "Ground state and gap" with a quick look: it shows whether the structure or the settings are the reason.',
        guide: ['trouble', ...about],
      };
    if (active(s))
      return {
        title: 'A run at work',
        can: [
          'You see what it does now, how far it is, and about how long it still takes.',
          'You can go to other pages or close this one: the run goes on.',
        ],
        next: 'When it ends, the result takes the place of the progress.',
        guide: about,
      };
    return {
      title: 'A finished run',
      can: [
        'The list of contents has one entry for each result. The answer to your question comes first.',
        '"How to read this" under a chart explains it. Its buttons save the picture or the numbers.',
        'Checks says whether the numbers can be trusted, and offers to repeat the run where they cannot.',
        'Export gives tables, the structure or the whole run. Report makes pages to print.',
      ],
      next: '"Repeat with changes" opens the same calculation with its settings, to change one of them.',
      guide: about,
    };
  }
  return HELP[r.name] || HELP.home;
}

export function showHelp() {
  const r = route();
  const x = helpOf(r);
  const word = id => (id === 'words' ? 'Words explained' : ARTICLES.find(a => a.id === id).title);
  dialog(
    x.title,
    h(
      'div.aid',
      h(
        'ul',
        x.can.map(t => h('li', t)),
      ),
      h('p', h('b', 'Next: '), x.next),
      h(
        'p.more_',
        x.guide?.length > 0 && [
          'In the guide: ',
          [...new Set(x.guide)].map((id, i) => [i > 0 && ', ', link('#/guide/' + id, word(id))]),
          '. ',
        ],
        r.name !== 'guide' && link('#/guide/words', 'Words explained'),
      ),
    ),
  );
}
window.addEventListener('keydown', e => {
  if (e.key !== '?' || e.ctrlKey || e.metaKey || e.target.matches('input, textarea, select')) return;
  if (!document.querySelector('dialog[open]')) showHelp();
});
