/* The page of one run: progress, results, checks, settings, files, and what to do next. Shown by RunPage. */
import { api, every } from './api.js';
import { calcList, suits } from './calculations.js';
import { compareWith } from './compare.js';
import { densityBox } from './density.js';
import { ask, copy, dialog, folderButtons, guard, into, toast } from './dialogs.js';
import { add, clear, h, icon } from './dom.js';
import { field } from './fields.js';
import { Live } from './live.js';
import { openResults } from './open.js';
import { gist, head, headline, items, link, meaning, more, table, tag } from './pieces.js';
import { methodsBox } from './report.js';
import { go, page, show } from './route.js';
import { sectionsOf, settingsTable } from './sections.js';
import { engine, fromNothing, goal, grid, isExample, S, xcName } from './state.js';
import { active, LEVEL, program, repeat, STATUS, statusTag, structureFromRun } from './status.js';
import { ang, chem, fmt, formulas } from './text.js';
import { notifies, setNotify, watch } from './watch.js';

const jobFile = (id, name) => `/api/file?id=${encodeURIComponent(id)}&name=${encodeURIComponent(name)}`;

/* deletes runs; the message offers them back */
export const remove = guard(async L => {
  for (const { id } of L) await api('job', { id, action: 'delete' });
  toast(L.length === 1 ? 'Run deleted' : `${L.length} runs deleted`, {
    label: 'Undo',
    act: async () => {
      for (const { id } of L) await api('job', { id, action: 'restore' });
      show();
    },
  });
});

/* ---- effective masses */
function massBox(d) {
  const M = d.extra.masses;
  const P = d.extra.path_masses;
  const EDGE = { vbm: 'Holes (valence band)', cbm: 'Electrons (conduction band)' };
  if (M)
    return h(
      'div.gap',
      Object.entries(EDGE).map(([k, t]) => {
        const m = M[k];
        if (!m) return null;
        const f = x => (x == null ? '–' : fmt(x, 3));
        return h(
          'div',
          h('h3', t),
          m.principal
            ? items([
                { label: 'Along the three main axes', value: m.principal.map(f).join(' / ') },
                { label: 'For the density of states', value: m.m_dos },
                { label: 'For conduction', value: m.m_cond },
              ])
            : table(
                ['Band', 'x', 'y', 'z', 'xy', 'xz', 'yz'],
                m.bands.map(b => [String(b.band), ...['x', 'y', 'z', 'xy', 'xz', 'yz'].map(n => f(b[n]))]),
                { num: [1, 2, 3, 4, 5, 6] },
              ),
          m.degeneracy > 1 &&
            h(
              'p.muted.small',
              `${m.degeneracy} bands touch here, so the mass depends on the band and the direction.`,
            ),
          m.slope_warning &&
            h(
              'div.msg.warn',
              'The band edge is not exactly at this k-point, so treat these masses as rough.',
            ),
        );
      }),
      h(
        'p.muted.small',
        'In units of the free electron mass. Light masses mean mobile carriers and a small density of states at the edge.',
      ),
    );
  const rows = Object.entries(P || {}).flatMap(([k, r]) =>
    r.map(x => [EDGE[k], x.direction.map(v => fmt(v, 2)).join(' '), fmt(x.mass, 3)]),
  );
  return rows.length
    ? h(
        'div',
        table(['', 'Along (fractions)', 'Mass'], rows, { num: [2] }),
        h(
          'p.muted.small',
          'From the curvature along the path. A dedicated fit runs in the "Band structure" goal with GPAW.',
        ),
      )
    : null;
}

/* ---- checks */
/* run: the page of the run, whose settings are repeated with one thing changed */
const trustList = (T, run) =>
  h(
    'div.trust',
    T.map(t =>
      h(
        'div',
        tag(LEVEL[t.level][1], LEVEL[t.level][0]),
        h(
          'div',
          h('b', t.title),
          h('div.small.muted', ang(t.text)),
          t.fix && h('button.sm', { onclick: () => repeat(run.job, t.fix) }, t.fix.label),
        ),
      ),
    ),
  );
/* ---- what to do with a finished run */
function nextSteps(d) {
  if (d.state.collect_error) return null; // first its own results
  const { job } = d;
  const id = job.id;
  const L = [];
  const use = (label, g, why) =>
    L.push([
      h(
        'button',
        {
          onclick: guard(async () => {
            await structureFromRun(id);
            go('new?goal=' + g);
          }),
        },
        label,
      ),
      why,
    ]);
  const g = job.goal;
  if (g === 'relax')
    use(
      'Compute with this structure',
      'bands',
      'Bands, optics and phonons should start from the relaxed crystal.',
    );
  if (g === 'scf' && !(d.results || {}).bands)
    use('Draw the bands', 'bands', 'Shows where in momentum the gap lies and how heavy the carriers are.');
  if (['bands', 'wannier', 'edges', 'berry'].includes(g))
    use('Loss function', 'optics', 'What the crystal absorbs, and the start of a rate estimate.');
  if (['wannier', 'edges', 'berry', 'hamiltonian'].includes(g) && !S.snapshot)
    L.push([
      h('a.btn', { href: '#/own/hamiltonian?base=' + encodeURIComponent(id) }, 'Add terms to these bands'),
      'A field, strain, magnetism, pairing or your own: see at once what it does.',
    ]);
  if (g === 'topology')
    use('GW gap', 'gw', 'Shows whether the order of the levels at the gap survives a better theory.');
  if (g === 'gw')
    use(
      'Loss function',
      'optics',
      'Give the GW gap as the true gap there, and the absorption starts at the right energy.',
    );
  if (g === 'magnetic' && d.extra.magnetic && d.extra.magnetic.kind !== 'none')
    use(
      'Bands in this order',
      'bands',
      'Starts from the arrangement that came out lowest. The gap of a magnet depends on its order.',
    );
  if (g === 'stability' && d.extra.stability && d.extra.stability.elements.length > 1)
    L.push([
      h('a.btn', { href: '#/synthesis?run=' + encodeURIComponent(id) }, 'Can it be made?'),
      'Adds heat, gases, starting materials and the first small crystals to these energies.',
    ]);
  if (g === 'stability')
    use(
      'Phonons',
      'phonons',
      'Low energy is one half of stability; the crystal must not fall apart by vibrating either.',
    );
  if (g === 'facets')
    use(
      'Relax the cell first',
      'relax',
      'A crystal at the lattice constant of its own functional has no strain that a slab could release.',
    );
  if (g === 'adsorb')
    use(
      'Bonds and charges',
      'scf',
      'The guest at its best place: how much charge it takes or gives, and what holds it.',
    );
  if (g === 'stm')
    use('Levels against vacuum', 'slab', 'The same surface: its work function, and where its bands lie.');
  if (g === 'eos') use('Relax the atoms', 'relax', 'The equation of state only scales the cell.');
  if (g === 'tc')
    use('Density of states', 'dos', 'Shows which orbitals carry the electrons at the Fermi level.');
  if (g === 'phonons')
    use(
      'Heat and expansion',
      'heat',
      'Vibrations at several sizes: the length at room temperature, and why it grows.',
    );
  if (['phonons', 'heat'].includes(g))
    use('Heat conduction', 'conduct', 'How vibrations collide, and how much heat they carry.');
  if (g === 'phonons' || g === 'dfpt') use('Elastic constants', 'elastic', 'Checks the sound speeds.');
  if (g === 'converge') {
    const found = Object.entries(d.extra.recommend || {}).filter(([, v]) => v.converged);
    if (found.length)
      L.push([
        h(
          'button',
          {
            onclick: () =>
              repeat(job, { goal: 'scf', params: Object.fromEntries(found.map(([k, v]) => [k, v.value])) }),
          },
          'Run with the settings found',
        ),
        found
          .map(([k, v]) => (k === 'ecut' ? `Cutoff ${v.value} eV` : `${v.value.join(' × ')} k-points`))
          .join(', ') + '.',
      ]);
  }
  if (
    d.extra.optics ||
    d.extra.momentum ||
    d.extra.migdal ||
    (d.extra.dots || {}).momentum ||
    (d.extra.phonons && g !== 'tc' && g !== 'dynamics')
  )
    L.unshift([
      h('a.btn', { href: '#/rates?m=' + encodeURIComponent('job:' + id) }, 'Dark-matter rates'),
      'Uses this response in the Rate Lab.',
    ]);
  if (
    ['phonons', 'heat', 'conduct', 'dfpt', 'dynamics'].includes(g) ||
    (g === 'magnetic' && (d.extra.magnetic || {}).kind !== 'none')
  )
    L.push([
      h('a.btn', { href: '#/neutrons?run=' + encodeURIComponent(id) }, 'Neutrons'),
      'What a spectrometer or a diffractometer would record.',
    ]);
  const fits = calcList().filter(x => suits(x, d.holds || []));
  if (fits.length && !['own', 'hamiltonian'].includes(job.engine))
    L.push([
      h('a.btn', { href: '#/own/calculation?base=' + encodeURIComponent(id) }, 'Own calculation'),
      `${fits.length > 1 ? `${fits.length} ready ones fit` : 'One ready one fits'} this run.`,
    ]);
  return L.length
    ? [
        h('h2', 'What next'),
        h(
          'div.next',
          L.map(([b, t]) => h('div', b, h('p.muted.small', t))),
        ),
      ]
    : null;
}
/* ---- page of one run */
page('run', async (box, r) => {
  const id = r.args[0];
  const body = h('div');
  add(box, body);
  const kept = { part: r.args[1], live: null }; // what stays when the page is drawn again after a step of a running calculation
  let was = null;
  const load = async () => {
    const d = await api('job?id=' + encodeURIComponent(id));
    const key = `${d.state.status}/${(d.sections || []).length}`;
    if (key !== was || !active(d.state.status)) {
      was = key;
      if (!d.view) d.view = (await api('structure', { structure: d.job.structure })).view;
      new RunPage(body, d, load, kept).draw();
    } else if (kept.live) kept.live.look(d);
    return d;
  };
  let last = await load();
  every(2500, async () => {
    if (!active(last.state.status)) return;
    last = await load().catch(() => last);
    if (!active(last.state.status)) watch();
  });
});

/* how many checks want a look */
export const openChecks = ({ open }) =>
  open?.length > 0 &&
  h('span.count', { class: open.some(x => x.level === 'bad') ? 'bad' : null }, open.length);

/* One part of the run is on the page at a time. The list of the parts stands next to the page, in a narrow window above the part. */
class RunPage {
  constructor(box, d, reload, kept) {
    this.box = box;
    this.d = d;
    this.reload = reload;
    this.kept = kept;
    this.part = kept.part;
  }

  act(action, text) {
    return guard(async () => {
      await api('job', { id: this.d.job.id, action, text });
      return this.reload();
    });
  }

  buttons() {
    const { job, state } = this.d;
    const s = state.status;
    const B = [];
    if (active(s)) {
      B.push(h('button.danger', { onclick: this.act('stop') }, 'Stop'));
      if (!notifies() && 'Notification' in window)
        B.push(
          h(
            'button',
            { onclick: guard(async () => (await setNotify(true)) && this.reload()) },
            'Tell me when it ends',
          ),
        );
    }
    if (['failed', 'stopped', 'draft'].includes(s) && engine(job.engine).runs && !job.imported)
      B.push(
        h(
          'button',
          { class: this.d.state.error?.do?.length ? null : 'primary', onclick: this.act('start') },
          s === 'draft' ? 'Start' : 'Start again',
        ),
      );
    B.push(
      h(
        'button',
        {
          onclick: () => repeat(job),
        },
        'Repeat with changes',
      ),
      s === 'done' && h('button', { onclick: () => compareWith({ ...job, status: s }) }, 'Compare'),
      s === 'done' && h('a.btn', { href: '#/report/' + encodeURIComponent(job.id) }, 'Report'),
      s !== 'draft' && !S.snapshot && h('button', { onclick: () => this.exporting() }, 'Export'),
    );
    return B;
  }

  link(what, text, more_ = '', style = '') {
    const href = `/api/${what}?id=${encodeURIComponent(this.d.job.id)}${more_}`;
    return h('a.btn' + style, { href, download: '' }, text);
  }

  bundle() {
    return this.link('bundle', 'Download bundle');
  }

  /* everything that can leave the page, in one place */
  exporting() {
    const { d } = this;
    const L = d.tables || [];
    const line = (title, text, ...actions) =>
      h('div.export', h('div', h('b', title), h('p.muted.small', text)), h('div.row', actions));
    dialog(
      'Export',
      h(
        'div',
        L.length > 0 &&
          line(
            'Numbers',
            `${L.length > 1 ? L.length + ' tables' : 'One table'} as CSV for Excel, Origin or Python`,
            this.link('tables', 'Download'),
          ),
        line(
          'Crystal structure',
          'As it is at the end of the run',
          [
            ['cif', 'CIF'],
            ['vasp', 'POSCAR'],
            ['xyz', 'XYZ'],
          ].map(([k, t]) => this.link('crystal', t, '&format=' + k)),
        ),
        line(
          'Whole run',
          'All inputs, outputs and results in one .zip, with the script that repeats it elsewhere',
          this.link('bundle', 'Download'),
        ),
        !isExample(d.job.id) &&
          line(
            'Folder on this computer',
            h('span.mono', d.folder),
            folderButtons(d.folder, { id: d.job.id }),
          ),
        L.length > 1 &&
          more('Single tables', L.length + ' files', () =>
            h(
              'div.row',
              L.map(t => this.link('csv', t.replace(/_/g, ' '), '&table=' + encodeURIComponent(t), '.sm')),
            ),
          ),
        h(
          'p.muted.small',
          { style: { marginTop: '14px' } },
          'Every chart and map on the page has buttons of its own for CSV, SVG or PNG. "Report" gives a page to print or to save as PDF.',
        ),
      ),
    );
  }

  /* notes, name, removal */
  own() {
    const { job, state } = this.d;
    return h(
      'div.gap',
      field(
        'Notes',
        h('textarea', {
          rows: 3,
          value: job.note || '',
          onchange: e => this.act('note', e.target.value)(),
        }),
      ),
      state.status !== 'running' &&
        h('div', h('button.danger', { onclick: () => remove([job]).then(() => go('runs')) }, 'Delete')),
    );
  }

  /* the name, with a star and a pen */
  title() {
    const { job } = this.d;
    if (isExample(job.id) || S.snapshot) return formulas(job.name);
    const starred = !!job.star;
    return [
      ...formulas(job.name),
      h(
        'span.marks',
        h(
          'button.quiet',
          {
            'aria-pressed': String(starred),
            title: starred ? 'Remove the star' : 'Star: keep it at hand under Runs, Starred',
            onclick: this.act('star', !starred),
          },
          icon(
            `<path d="M12 4l2.5 5.2 5.5.8-4 4 1 5.7-5-2.7-5 2.7 1-5.7-4-4 5.5-.8z"${starred ? ' fill="currentColor"' : ''}/>`,
          ),
        ),
        h(
          'button.quiet',
          {
            title: 'Rename',
            onclick: async () => {
              const t = await ask('Name of this run', job.name);
              if (t) this.act('rename', t)();
            },
          },
          icon('<path d="M5 19l1-4L16 5l3 3L9 18z"/>'),
        ),
      ),
    ];
  }

  draw() {
    const { d } = this;
    const { job, state } = d;
    const sum = [
      goal(job.goal).name,
      xcName(job.params),
      program(job),
      job.params.ecut && `${fmt(job.params.ecut, 5)} eV`,
      grid(job.params) && `${grid(job.params)} k-points`,
    ].filter(Boolean);
    if (job.params.soc && !fromNothing(job.params)) sum.push('spin-orbit');
    if (job.params.spin) sum.push('magnetic');
    const live = active(state.status) ? new Live() : null;
    this.kept.live = live;
    this.parts = this.contents(live);
    if (!this.parts.some(p => p.id === this.part)) this.part = 'results';
    this.strip = h('div.parts', { role: 'group', 'aria-label': 'Parts of this run' });
    this.shown = h('div.part');
    this.made = {};
    clear(
      this.box,
      h(
        'p.crumb',
        { class: job.group ? null : 'narrow' },
        link('#/runs', 'Runs'),
        job.group && [
          ' / ',
          link('#/sheet/' + encodeURIComponent(job.group), formulas(job.group_name || 'Property sheet')),
        ],
      ),
      head(
        this.title(),
        h(
          'span',
          this.material(),
          sum.map(t => [' · ', h('span.whole', t)]),
          ' ',
          statusTag(state.status),
        ),
        this.buttons(),
      ),
      job.note && h('p.remark', job.note),
      this.strip,
      this.shown,
    );
    this.show();
    if (live) live.look(d);
  }

  address(id) {
    return '#/run/' + encodeURIComponent(this.d.job.id) + (id === 'results' ? '' : '/' + id);
  }

  /* goes to another part; what was open once is kept as it was left */
  open(id) {
    this.part = id;
    history.replaceState(null, '', this.address(id));
    this.show();
    const { top } = this.strip.getBoundingClientRect();
    if (top < 0) window.scrollBy(0, top - 12);
  }

  show() {
    const { parts, part } = this;
    const at = parts.findIndex(p => p.id === part);
    const next = parts[at + 1];
    this.kept.part = part;
    clear(
      this.strip,
      parts.map(p =>
        h(
          'button',
          {
            type: 'button',
            'aria-pressed': String(p.id === part),
            'data-id': p.id,
            onclick: () => this.open(p.id),
          },
          p.title,
          openChecks(p),
        ),
      ),
    );
    clear(
      this.shown,
      (this.made[part] ??= h('div', parts[at].make())),
      next &&
        !(this.d.state.error && part === parts[0].id) &&
        h(
          'p.onward',
          h('span.muted', 'Next: '),
          h('button.quiet', { type: 'button', onclick: () => this.open(next.id) }, next.title, ' ›'),
        ),
    );
    if (S.list?.name === 'contents') S.list.show(this);
  }

  /* the parts [{id, title, say, make, open, about}], open: the checks that want a look: the answer first, then what else was found, then the run itself (about) */
  contents(live) {
    const { d } = this;
    const { status, error } = d.state;
    const { list, first, draw } = sectionsOf(d);
    const L = [];
    const lead = list.length > 0 && (!live || first(list[0])) ? list.shift() : null;
    const T = d.trust || [];
    const open = T.filter(x => ['bad', 'warn'].includes(x.level));
    const waiting = live
      ? 'Progress'
      : error
        ? 'What went wrong'
        : ['draft', 'exported'].includes(status)
          ? 'Before it runs'
          : 'Results';
    L.push({
      id: 'results',
      title: lead && !live && !error ? lead.title : waiting,
      say: d.state.error ? d.state.error.title : lead ? gist([lead]) : (STATUS[status] || [status])[0],
      make: () => this.answers(live, open, lead && this.lead(lead, draw)),
    });
    const card = (title, ...inside) => h('div.card.gap.lead', h('h2', title), inside);
    for (const s of list)
      L.push({
        id: s.id,
        title: s.title,
        say: gist([s]),
        make: () =>
          card(
            s.title,
            s.items.length > 0 && items(s.items),
            draw(s.id),
            s.table && sectionTable(s.table),
            s.note && h('p.note', ang(s.note)),
          ),
      });
    const mass = list.length + !!lead > 0 && (d.extra.masses || d.extra.path_masses) && massBox(d);
    if (mass)
      L.push({
        id: 'masses',
        title: 'Effective masses',
        say: 'how electrons and holes respond to a push',
        make: () => card('Effective masses', mass),
      });
    if (d.has_charges || (d.has_grids && !d.results.wannier)) {
      const title = d.has_charges ? 'Bonds and charges' : 'Electron density in 3D';
      const say = d.has_charges
        ? 'where the electrons are, and what each atom holds'
        : 'and the states at the band edges';
      L.push({ id: 'density', title, say, make: () => card(title, densityBox(d)) });
    }
    if (T.length)
      L.push({
        id: 'checks',
        about: true,
        title: 'Checks',
        say: open.length ? 'can it be trusted?' : 'all passed',
        open,
        make: () => this.checks(T),
      });
    L.push(
      {
        id: 'settings',
        about: true,
        title: 'Settings',
        say: 'and a methods paragraph for your paper',
        make: () => this.settings(),
      },
      {
        id: 'files',
        about: true,
        title: 'Files',
        say: `${d.files.length} files, or all in one`,
        make: () => card('Files', this.files()),
      },
    );
    if (!isExample(d.job.id) && !S.snapshot)
      L.push({
        id: 'notes',
        about: true,
        title: 'Notes, delete',
        say: '',
        make: () => card('Notes', this.own()),
      });
    return L;
  }

  /* the formula, which leads to the page of the material where the library has it */
  material() {
    const { job } = this.d;
    const known = S.boot.materials.some(m => m.id === job.material_id);
    return known ? link('#/material/' + job.material_id, chem(job.formula)) : chem(job.formula);
  }

  answers(live, open, lead) {
    const { d } = this;
    const next = d.state.status === 'done' && nextSteps(d);
    const names = open.map((x, i) =>
      i ? x.title.replace(/^[A-Z](?=[a-z])/, c => c.toLowerCase()) : x.title,
    );
    return h(
      'div.gap',
      open.length > 0 &&
        !d.state.error &&
        h(
          'p.verdict',
          open.some(x => x.level === 'bad')
            ? tag('bad', 'Not to be trusted yet: ')
            : tag('warn', 'Look at this first: '),
          names.join(', '),
          h('button.quiet', { onclick: () => this.open('checks') }, 'Why, and what to do'),
        ),
      live && h('div.grid.live', live.el, live.crystal),
      d.state.error && this.error(d.state.error),
      lead || (!live && !d.state.error && this.empty()),
      next && h('div.card.gap', next),
    );
  }

  error(e) {
    return h(
      'div.card',
      h('div.msg.bad', h('b', e.title), h('p', { style: { margin: '4px 0 0' } }, ang(e.text))),
      e.fix && h('p', { style: { margin: '12px 0 0' } }, h('b', 'What to try: '), e.fix),
      h(
        'div.row',
        { style: { margin: '14px 0 6px' } },
        !S.snapshot && (e.do || []).map((x, i) => this.remedy(x, !i)),
        h('a.small', { href: '#/guide/trouble' }, 'When something goes wrong'),
      ),
      e.raw && more('What the program said', '', () => h('pre.code', e.raw)),
    );
  }

  /* a button that puts it right, or leads to where one can. x: {label, params, cores} repeats the run with these, {label, to} opens a place */
  remedy({ to, ...change }, first) {
    const { label } = change;
    const { job } = this.d;
    const open = {
      files: () => this.open('files'),
      structure: guard(async () => {
        const known = S.boot.materials.some(m => m.id === job.material_id);
        if (known) return go('material/' + job.material_id);
        await structureFromRun(job.id);
        return go('new/question');
      }),
    };
    const act = to ? open[to] || (() => go(to)) : () => repeat(job, change);
    return h('button', { class: first ? 'primary' : null, onclick: act }, label);
  }

  empty() {
    const { job, state } = this.d;
    if (state.collect_error)
      return h(
        'div.card.gap',
        h('h2', 'The results could not be read'),
        h(
          'p',
          'The calculation ended normally, but Studio failed to read its output: ',
          h('code', state.collect_error),
        ),
        h(
          'p',
          'This is an error in Studio, not in your calculation. Nothing is lost: all files of the run are kept. After an update of Studio, read them again.',
        ),
        h('div.row', h('button.primary', { onclick: this.act('read') }, 'Read again')),
      );
    if (this.d.analysis_error)
      return h(
        'div.card.gap',
        h('h2', 'The results could not be read'),
        h(
          'p',
          'The run ended and its files are complete, but Studio failed to evaluate them: ',
          h('code', this.d.analysis_error),
        ),
        h('p.muted.small', 'The numbers are in results.json, under Files.'),
      );
    if (!['draft', 'exported'].includes(state.status))
      return h('div.card', h('p.muted', 'No results were written.'));
    return h(
      'div.card.gap',
      h('h2', 'Nothing has run yet'),
      h(
        'p.muted',
        state.status === 'draft'
          ? 'Start it here, or run it elsewhere:'
          : 'Studio cannot run this program itself.',
      ),
      h(
        'ol',
        h('li', 'Download the bundle and copy it to the computer or cluster where it should run.'),
        state.status === 'draft'
          ? h(
              'li',
              'Unpack it, add the lines your cluster needs to ',
              h('span.mono', 'run.sh'),
              ' and submit that script.',
            )
          : h('li', 'Unpack it, add the POTCAR and run VASP. README.txt lists the steps.'),
        h(
          'li',
          'Bring back ',
          h('span.mono', state.status === 'draft' ? 'results.tgz' : 'vasprun.xml'),
          ' and open it here.',
        ),
      ),
      h(
        'div.row',
        this.bundle(),
        !S.snapshot && h('button', { onclick: () => openResults(job) }, 'Open its results'),
      ),
    );
  }

  /* the answer: up to three numbers, the picture, and the rest folded away */
  lead(s, draw) {
    const n = s.id === 'gap' ? 2 : 3;
    return h(
      'div.card.gap.lead',
      h('h2', s.title),
      s.items.length > 0 && s.id !== 'edges' && headline(s.items, n), // its picture comes with the numbers of the cut chosen there
      draw(s.id),
      s.table && !s.folded && sectionTable(s.table),
      h(
        'div.stack',
        s.folded && more('Table', s.folded, () => sectionTable(s.table, true)),
        meaning(s.items, s.note, n),
      ),
    );
  }

  settings() {
    const { d } = this;
    return h(
      'div.gap',
      h('div.card.gap.lead', h('h2', 'Settings'), settingsTable(d.job)),
      h(
        'div.card.stack',
        more('Methods and references', 'a paragraph for your paper', async () =>
          methodsBox(await api('report?id=' + encodeURIComponent(d.job.id))),
        ),
      ),
    );
  }

  files() {
    const { d } = this;
    const text = h('div');
    const size = n => (n > 1e6 ? fmt(n / 1e6, 3) + ' MB' : n > 1e3 ? fmt(n / 1e3, 3) + ' kB' : n + ' B');
    const open = n => () =>
      into(text, async () => {
        const t = await (await fetch(jobFile(d.job.id, n))).text();
        return h(
          'div',
          h('div.row.between', h('b', n), h('button.sm', { onclick: () => copy(t) }, 'Copy')),
          h('pre.code', { style: { maxHeight: '460px' } }, t.length > 60000 ? '…\n' + t.slice(-60000) : t),
        );
      });
    const readable = n => /\.(txt|out|in|py|json|cif|sh|win|wout|csv|xyz|yaml|nnkp|eig|dyn\d*|fc)$/.test(n);
    return h(
      'div.gap',
      h(
        'div.row',
        this.bundle(),
        h('span.muted.small', 'Everything in one file, with the script that runs it elsewhere.'),
      ),
      table(
        ['File', 'Size', ''],
        d.files.map(f => [
          h('span.mono', f.name),
          size(f.size),
          h(
            'span.row',
            readable(f.name) && f.size < 4e6 && h('button.sm.quiet', { onclick: open(f.name) }, 'Read'),
            h('a.small', { href: jobFile(d.job.id, f.name) + '&download=1', download: '' }, 'Download'),
          ),
        ]),
        { scroll: true, num: [1] },
      ),
      text,
    );
  }

  /* the verdict in one line, then every check and its remedy */
  checks(T) {
    const RANK = ['bad', 'warn', 'info', 'ok'];
    const L = [...T].sort((a, b) => RANK.indexOf(a.level) - RANK.indexOf(b.level));
    const n = level => L.filter(x => x.level === level).length;
    return h(
      'div.gap',
      h('h2', 'Can I trust it?'),
      h(
        'p',
        n('bad')
          ? 'Not yet. The first points below change the result.'
          : n('warn')
            ? 'With care. The first points below can change the result.'
            : 'All checks passed.',
      ),
      trustList(L, this.d),
    );
  }
}
const sectionTable = (t, opened) =>
  t.rows.length > 12 && !opened
    ? more('Full table', `${t.rows.length} rows`, () => table(t.cols.map(ang), t.rows, { scroll: true }))
    : table(
        t.cols.map(ang),
        t.rows.map(r => r.map(x => (x == null ? '–' : x))),
        { scroll: t.rows.length > 12 },
      );
