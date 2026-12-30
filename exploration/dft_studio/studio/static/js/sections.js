/* The parts of a result in the order in which a page shows them, and the settings as a table. */
import { errorBox } from './dialogs.js';
import { DRAW } from './drawings.js';
import { optionsOf } from './options.js';
import { kv } from './pieces.js';
import { fromNothing, xcName } from './state.js';
import { active, program } from './status.js';
import { ang, fmt } from './text.js';

/* every setting of a run, for the table of its page and of a report */
export function settingsTable(job) {
  const p = job.params;
  const skip = new Set([
    'options',
    'functional',
    'engine',
    'quality',
    '_disp',
    'own',
    '_strain',
    '_cubic',
    'ecut_nc',
    fromNothing(p) && 'kpts',
  ]);
  const moves = optionsOf(job.goal).find(o => o[0] === 'relax');
  if (job.goal !== 'relax') {
    skip.add('relax_cell');
    if (!((p.options || {}).relax ?? (moves && moves[2]))) skip.add('fmax');
  }
  const NAME = {
    ecut: 'Cutoff (eV)',
    kpts: 'k-points',
    smearing: 'Smearing (eV)',
    conv: 'Convergence',
    fmax: 'Force target (eV/Å)',
    soc: 'Spin-orbit',
    spin: 'Magnetic',
    U: 'Hubbard U',
    relax_cell: 'Relax the cell',
    xc: 'libxc parts',
    unpaired: 'Unpaired electrons',
    careful: 'Smaller steps',
  };
  const show = v =>
    v === true
      ? 'yes'
      : v === false
        ? 'no'
        : Array.isArray(v)
          ? v.join(' × ')
          : v && typeof v === 'object'
            ? Object.entries(v)
                .map(([k, x]) => `${k} ${x}`)
                .join(', ') || 'none'
            : fmt(v);
  return kv([
    ['Functional', xcName(p)],
    ['Program', program(job, true)],
    ...Object.entries(p)
      .filter(([k, v]) => !skip.has(k) && v != null)
      .map(([k, v]) => [NAME[k] || k, show(v)]),
    ...Object.entries(p.options || {}).map(([k, v]) => {
      /* the words of the form in which it was chosen */
      const [, label, , , , choices] = optionsOf(job.goal).find(o => o[0] === k) || [];
      const word = x => (choices.find(c => c[0] === x) || [x, x])[1];
      return [
        label || ang((job.extra.labels || {})[k] || k.replace(/_/g, ' ')),
        choices ? [v].flat().map(word).join(', ') : show(v),
      ];
    }),
  ]);
}

/* what a run is asked for; it stands first on its page */
const FIRST = {
  scf: ['gap', 'dm'],
  bands: ['gap', 'dm'],
  dos: ['dos'],
  relax: ['relax'],
  eos: ['eos'],
  optics: ['optics-x', 'momentum'],
  phonons: ['phonons'],
  heat: ['heat', 'phonons'],
  conduct: ['conduct', 'widths', 'phonons'],
  elastic: ['elastic'],
  slab: ['slab'],
  interface: ['interface'],
  defect: ['defect'],
  converge: ['converge'],
  tddft: ['excitations', 'states', 'excitons', 'kernels', 'momentum', 'loss_line'],
  dfpt: ['dfpt', 'phonons'],
  wannier: ['wannier', 'gap'],
  gw: ['gap', 'gw'],
  topology: ['topology'],
  magnetic: ['magnetic', 'exchange', 'axis', 'gap'],
  tc: ['coupling', 'phonons'],
  stability: ['stability'],
  facets: ['facets'],
  stm: ['stm'],
  adsorb: ['adsorb'],
  migdal: ['migdal'],
  transport: ['transport'],
  barrier: ['barrier'],
  dynamics: ['dynamics'],
  plasmon: ['plasmon'],
  edges: ['edges', 'gap', 'wannier'],
  berry: ['berry', 'gap', 'wannier'],
  hamiltonian: ['hamiltonian', 'vary', 'own', 'levels', 'gap'],
  ribbon: ['ribbon'],
  dots: ['dots'],
};

const firstOf = goal => (goal.startsWith('own_') ? ['own'] : FIRST[goal] || []);

/* the sections of a run in reading order: {list, first(section): is it the answer?, draw(id): its charts, each set only once} */
export function sectionsOf(d) {
  const { results: r } = d;
  /* the live panel shows a relaxation while it runs */
  const list = (d.sections || []).filter(s => !(active(d.state.status) && s.id === 'relax'));
  if (r.dos && !list.some(s => s.id === 'dos'))
    list.push({ id: 'dos', title: 'Density of states', items: [] });
  if (r.converge && !list.some(s => s.id === 'converge'))
    list.push({ id: 'converge', title: 'Convergence', items: [] });
  const order = firstOf(d.job.goal);
  const first = s => order.includes(s.id);
  const rank = s => (first(s) ? order.indexOf(s.id) : order.length);
  list.sort((a, b) => rank(a) - rank(b));
  /* some sections share a picture: the first of them shows it, in whatever order they are opened */
  const pictureOf = id => {
    const key = id.startsWith('optics')
      ? 'optics'
      : id === 'hamiltonian'
        ? r.bands
          ? 'bands'
          : 'levels'
        : id;
    return DRAW[key] === DRAW.bands ? 'bands' : key;
  };
  const owner = new Map();
  for (const { id } of list) if (!owner.has(pictureOf(id))) owner.set(pictureOf(id), id);
  const draw = id => {
    const f = DRAW[pictureOf(id)];
    if (!f || owner.get(pictureOf(id)) !== id) return null;
    try {
      return f(r, d);
    } catch (e) {
      console.error(e);
      return errorBox(e);
    }
  };
  return { list, first, draw };
}
