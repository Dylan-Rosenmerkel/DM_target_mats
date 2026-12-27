/* Own Hamiltonians: the models to start from, and the workbench where one is written, turned with sliders and looked at. */
import { api, follower, later } from './api.js';
import { bandChart, gapWindow } from './bands.js';
import { chart } from './charts.js';
import { rgb } from './colors.js';
import { guard, into } from './dialogs.js';
import { add, clear, css, h } from './dom.js';
import { ownButtons } from './entries.js';
import { check, codeArea, field, numField, seg, select, slider, textField } from './fields.js';
import { heat } from './maps.js';
import { miniature } from './picture.js';
import { head, items, link, more, table } from './pieces.js';
import { go } from './route.js';
import { goal, S } from './state.js';
import { ang, fmt, formulas, math } from './text.js';
import { viewer } from './viewer.js';

const modelLink = (id, base) =>
  `#/own/hamiltonian/${encodeURIComponent(id)}${base ? '?base=' + encodeURIComponent(base) : ''}`;

/* #/own/hamiltonian: every model there is. ?base=RUN: those that change a run */
export async function modelShelf(box, base) {
  const { gallery, bases } = await api('hamiltonians');
  const run = base && bases.find(b => b.id === base);
  const card = m =>
    h(
      'a.mat',
      { href: modelLink(m.id, m.base ? base : null) },
      h('div.shot', m.picture ? miniature(m.picture) : h('div.blank', '{ }')),
      h('b', m.name),
      h('small', (m.tags || []).join(', ') || (m.base ? 'any run' : 'from nothing')),
    );
  const blank = change => ({
    id: change ? 'change' : 'new',
    name: 'Empty file',
    base: change,
    tags: ['start with the basics'],
  });
  const shelf = (title, text, L) =>
    L.length > 0 &&
    h('section.gap', h('div', h('h2', title), h('p.muted', text)), h('div.mats', L.map(card)));
  const own = S.boot.hamiltonians.filter(m => !run || m.base);
  add(box, [
    head(
      run ? 'Change this model' : 'Own Hamiltonians',
      run
        ? ['The bands of ', formulas(run.name), ' as a model whose terms you can change.']
        : 'Write the orbitals and the energies between them, or add your own terms to the bands of a finished run.',
    ),
    h(
      'div.shelves',
      shelf('Yours', 'Files in your own folder.', own),
      shelf(
        run ? 'What to change' : 'Change the bands of a run',
        bases.length
          ? 'Add a field, strain, magnetism or pairing to a model made by DFT, and compare before and after.'
          : `This needs a finished run with atomic orbitals: ask for ${['wannier', 'edges', 'berry'].map(g => `“${goal(g).name}”`).join(' or ')}.`,
        [...gallery.filter(m => m.base), blank(true)],
      ),
      !run &&
        shelf('Start from nothing', 'A lattice of your own, with as many orbitals as you like.', [
          ...gallery.filter(m => !m.base),
          blank(false),
        ]),
      h('p.muted.small', link('#/guide/hamiltonian', 'How to write one'), ' takes five minutes to read.'),
    ),
  ]);
}

/* what the workbench starts with. id: own_NAME, one of the gallery, new, change, or run:JOB; base: the run whose bands are changed */
async function startingPoint(id, base) {
  if (id.startsWith('run:')) {
    const { job } = await api('job?id=' + encodeURIComponent(id.slice(4)));
    const { source, options, base: from, vary } = job.extra;
    return { text: source, options: { ...options }, base: from, vary: vary || [] };
  }
  const change = +(id === 'change');
  const { text } = await api(
    change || id === 'new'
      ? `own_template?kind=hamiltonian&base=${change}`
      : `own_source?kind=hamiltonian&id=${encodeURIComponent(id)}`,
  );
  return { text, options: {}, base: base || null, vary: [] };
}

/* the workbench: #/own/hamiltonian/ID?base=RUN */
export async function modelBench(box, id, base) {
  const { bases } = await api('hamiltonians');
  const q = await startingPoint(id, base);
  q.base ||= bases[0]?.id || null;
  const bench = new Bench(id, q, bases);
  add(box, bench.build());
  into(bench.picture, () => bench.ask().then(() => (bench.r ? undefined : null)), 'Working out the bands…');
}

/* q: the file (text), its options, the run it changes (base) and the options to go through (vary). bases: the runs that can be changed */
class Bench {
  constructor(id, q, bases) {
    this.id = id;
    this.q = q;
    this.bases = bases;
    this.r = null; // the last answer that worked
    this.whole = true; // all bands near the gap, or the gap alone
    this.limits = null; // the energies on the chart stay where they are while a slider moves
    this.knobs = new Knobs(this);
    this.title = h('h1', ' ');
    this.about = h('p');
    this.picture = h('div.modelplot');
    this.facts = h('div', { 'aria-live': 'polite' });
    this.trouble = h('div', { 'aria-live': 'polite' });
    this.details = h('div.stack');
    this.area = codeArea(q.text, text => {
      q.text = text;
      this.limits = null;
      this.typed();
    });
    /* deep: also what takes a second or two, asked for once the sliders rest */
    this.ask = follower(
      deep => {
        const { text, options, base } = q;
        return api('hamiltonian', { entry: text, options, base, deep: deep === true || undefined });
      },
      (answer, deep) => this.take(answer, deep === true),
    );
    this.settle = later(() => this.picture.isConnected && this.ask(true), 500);
    this.change = later(() => this.ask(), 60);
    this.typed = later(() => this.ask(), 500);
  }

  /* ---- the page */
  build() {
    return [
      h(
        'div.head',
        h('div', this.title, this.about),
        h('div.row', h('a.btn', { href: '#/own/hamiltonian' }, 'Other models')),
      ),
      h(
        'div.grid.side.bench',
        h('div.gap', this.bandsCard(), h('div.card.stack', this.fileFold(), this.details)),
        h(
          'div.stick.gap',
          h('div.card.gap', h('h2', 'Turn the knobs'), this.knobs.controls),
          this.launchCard(),
        ),
      ),
    ];
  }
  bandsCard() {
    const parts = [
      [true, 'All'],
      [false, 'The gap'],
    ];
    const zoom = whole => {
      Object.assign(this, { whole, limits: null });
      if (this.r) this.drawBands();
    };
    return h(
      'div.card.gap',
      h('div.row.between', h('h2', 'Bands'), seg(parts, true, zoom, 'Energies shown')),
      this.trouble,
      this.picture,
      this.facts,
    );
  }
  fileFold() {
    const written = S.boot.hamiltonians.some(m => m.id === this.id);
    this.file = more(
      'The file',
      'Python; every change shows at once',
      () =>
        h(
          'div.gap',
          this.area,
          h(
            'p.small.muted',
            link('#/guide/hamiltonian', 'Everything a Hamiltonian can do'),
            '. The file runs with your rights on this computer. Only use files whose code you have read.',
          ),
        ),
      written || ['new', 'change'].includes(this.id),
    );
    return this.file;
  }
  launchCard() {
    const { q } = this;
    const old = S.boot.hamiltonians.find(m => m.id === this.id);
    const launch = guard(async () => {
      const { id: job } = await api('launch', {
        goal: 'hamiltonian',
        params: { options: q.options },
        extra: { source: q.text, base: q.base, vary: q.vary },
        start: true,
      });
      go('run/' + job);
    });
    return h(
      'div.card.gap',
      h('div.stack', this.knobs.varied),
      h('button.primary', { onclick: launch }, 'Calculate everything'),
      h(
        'p.small.muted',
        'Keeps a run with the bands, the states per energy, the topological number, the edges and the curvature.',
      ),
      ownButtons('hamiltonian', old, () => q.text, []),
    );
  }

  /* ---- the answer */
  take(answer, deep) {
    if (answer.about) this.header(answer.about);
    this.picture.classList.toggle('stale', !!answer.broken);
    if (answer.broken) {
      this.complain(answer.broken);
      return;
    }
    clear(this.trouble);
    this.r = answer;
    this.drawBands();
    clear(this.facts, modelFacts(answer));
    if (deep) clear(this.details, modelDetails(answer));
    else this.settle();
  }
  header(about) {
    this.title.textContent = about.name;
    clear(this.about, math(ang(about.what)));
    this.knobs.take(about);
  }
  drawBands() {
    const { r } = this;
    this.limits = this.window();
    clear(this.picture, r.axes.length ? this.bandsChart() : modelLevels(r.levels, r.gap, r.zero));
  }
  bandsChart() {
    const { r } = this;
    const g = r.gap;
    return bandChart({
      x: r.bands.x,
      ticks: r.bands.ticks,
      e: [r.bands.e],
      lim: this.limits,
      unit: r.paired ? 'Energy of an excitation (eV)' : 'Energy (eV)',
      ...(g.metal ? { lines: [{ y: 0, label: 'Fermi level' }] } : gapWindow(g, r.zero)),
      ref: 0,
      names: r.before ? ['With the change'] : undefined,
      over: r.before && { name: 'Before', x: r.bands.x, e: r.before },
      read: r.before && READ_BEFORE,
      file: 'model-bands',
      height: 420,
    });
  }
  /* the energies to show: the old ones as long as they nearly fit */
  window() {
    const { r, limits } = this;
    const g = r.gap;
    if (!this.whole && !g.metal) return [g.vbm, g.cbm].map((y, i) => y - r.zero + (i ? 1.6 : -1.6) * g.gap);
    const [low, high] = r.window;
    const moved = limits && Math.abs(limits[0] - low) + Math.abs(limits[1] - high);
    return limits && moved < 0.35 * (limits[1] - limits[0]) ? limits : [low, high];
  }

  /* ---- a mistake in the file */
  complain(text) {
    const line = +(text.match(/^Line (\d+)/) || [])[1];
    const show = () => this.goTo(line);
    clear(
      this.trouble,
      h(
        'div.msg.warn',
        ang(text),
        line > 0 && [' ', h('button.quiet.sm', { onclick: show }, 'Show the line')],
      ),
    );
  }
  goTo(line) {
    const { area } = this;
    this.file.open = true;
    const L = this.q.text.split('\n');
    const start = L.slice(0, line - 1).join('\n').length + (line > 1);
    area.focus();
    area.setSelectionRange(start, start + (L[line - 1] || '').length);
    area.scrollTop = Math.max(0, (area.scrollHeight * (line - 8)) / L.length);
  }
}
function modelFacts(r) {
  const g = r.gap;
  const small = g.gap < 0.01;
  const kind = g.direct ? 'Direct' : `Indirect; ${fmt(g.direct_gap, 4)} eV at one momentum`;
  const gap = g.metal
    ? { label: 'Gap', value: 'none', note: 'Filled and empty bands touch or overlap' }
    : {
        label: 'Gap',
        value: small ? 1000 * g.gap : g.gap,
        unit: small ? 'meV' : 'eV',
        note: r.paired ? 'To break a pair takes twice the smallest energy' : kind,
      };
  const filled = `${fmt(r.filled, 4)} ${r.filled === 1 ? 'band' : 'bands'} filled`;
  return [
    items([
      gap,
      ...(r.invariants || []).map(v => ({ ...v, label: v.name })),
      {
        label: 'Orbitals in the cell',
        value: r.number,
        note: filled + (r.double ? ', two electrons in each' : ''),
      },
    ]),
    r.notes.length > 0 &&
      h(
        'div.gap.small',
        r.notes.map(t => h('p.note', ang(t))),
      ),
    r.said && more('What the file printed', '', () => h('pre.small', r.said)),
  ];
}
const modelDetails = r => [
  r.couplings?.length > 0 &&
    more('Energies between the orbitals', 'the strongest ones', () =>
      table(
        ['Between', 'and', 'Distance (Å)', 'Strength (eV)'],
        r.couplings.map(([a, b, d, v]) => [formulas(a), formulas(b), fmt(d, 3), fmt(v, 4)]),
        { num: [2, 3], scroll: true },
      ),
    ),
  more('Names of the orbitals', 'to use in the file and in the options', () =>
    h('p.small.mono', r.orbitals.join(', '), r.number > r.orbitals.length && ', …'),
  ),
  more('The lattice in 3D', `${r.structure.atoms.length} places in the cell`, async () => {
    const d = await api('structure', { structure: r.structure });
    return viewer(d.view, { height: 360, cells: { 1: 'c', 2: 'l' }[r.axes.length] }).el;
  }),
];

/* The options that a file declares, {key: {name, value, help, range, choices, whole}}: a control for each, and a range for one or two to go through */
class Knobs {
  constructor(bench) {
    this.bench = bench;
    this.q = bench.q;
    this.known = {};
    this.shown = ''; // what the controls were drawn for
    this.controls = h('div.gap');
    this.varied = h('div');
  }
  take(about) {
    this.known = about.options;
    const key = JSON.stringify([about.options, about.base]);
    if (key === this.shown) return;
    this.shown = key;
    const { q, known } = this;
    for (const k of Object.keys(q.options)) if (!(k in known)) delete q.options[k];
    q.vary = q.vary.filter(v => v.key in known);
    this.drawControls(about.base);
    this.drawVary();
  }
  /* change: whether the file changes the bands of a run */
  drawControls(change) {
    const L = Object.entries(this.known);
    const reset = () => {
      this.q.options = {};
      this.drawControls(change);
      this.bench.change();
    };
    clear(
      this.controls,
      change && this.baseField(),
      L.map(([k, o]) => this.control(k, o)),
      L.length > 0 && h('button.quiet', { onclick: reset }, 'Back to the values of the file'),
    );
  }
  baseField() {
    const { bench, q } = this;
    if (!bench.bases.length)
      return h(
        'div.msg.warn',
        'There is no finished run with atomic orbitals yet. ',
        link('#/new?goal=wannier', 'Start one'),
        ', then come back.',
      );
    const choose = base => {
      q.base = base;
      bench.limits = null;
      bench.ask();
    };
    const names = bench.bases.map(b => [b.id, `${b.name}${b.spin ? ', with spin-orbit' : ''}`]);
    return field('Bands of this run', select(names, q.base, choose));
  }
  /* what fits the kind of the value: a tick, a choice, a text, or a number with a slider where its range is known */
  control(key, o) {
    const v = this.q.options[key] ?? o.value;
    const [name, help] = [ang(o.name), o.help && ang(o.help)];
    const set = x => {
      this.q.options[key] = x;
      this.bench.change();
    };
    if (typeof o.value === 'boolean') return check(name, v, set, help);
    if (o.choices) {
      const choices = o.choices.map(c => [c, ang(String(c))]);
      return field(
        name,
        select(choices, v, c => set(o.choices.find(w => String(w) === c))),
        help,
      );
    }
    return typeof o.value === 'string' ? textField(name, v, set, help, { class: 'mono' }) : dial(o, v, set);
  }

  /* ---- going through values */
  drawVary() {
    const { q, known } = this;
    const L = Object.entries(known).filter(([, o]) => typeof o.value === 'number');
    const chosen = q.vary.map(v => ang(known[v.key].name)).join(' and ');
    clear(
      this.varied,
      L.length > 0 &&
        more(
          'Vary an option',
          chosen || 'the gap and the phases on the way',
          () =>
            h(
              'div.gap',
              h(
                'p.small',
                'One option gives curves, two give a map. The run then shows how the gap opens and closes, and which phase lies on either side.',
              ),
              this.varyFields(L, 0),
              q.vary.length > 0 && L.length > 1 && this.varyFields(L, 1),
            ),
          q.vary.length > 0,
        ),
    );
  }
  /* L: the options that are numbers; i: the first or the second one to go through */
  varyFields(L, i) {
    const { q } = this;
    const v = q.vary[i];
    const free = L.filter(([k]) => k === v?.key || !q.vary.some(w => w.key === k));
    const names = [['', i ? 'nothing else' : 'nothing'], ...free.map(([k, o]) => [k, ang(o.name)])];
    const choose = k => {
      if (!k) q.vary.splice(i, i ? 1 : 2);
      else q.vary[i] = this.range(k, L.length > 1);
      if (q.vary.length === 2) for (const w of q.vary) w.points = Math.min(w.points, 41);
      this.drawVary();
    };
    return h(
      'div.gap',
      field(i ? 'and' : 'Go through', select(names, v?.key || '', choose)),
      v &&
        h(
          'div.inrow',
          numField('From', v.from, x => x != null && (v.from = x)),
          numField('To', v.to, x => x != null && (v.to = x)),
          numField('Values', v.points, x => x > 1 && (v.points = Math.round(x)), { min: 2, step: 1 }),
        ),
    );
  }
  range(key, several) {
    const { range, value } = this.known[key];
    const [from, to] = range || [0, 2 * (value || 1)];
    return { key, from, to, points: this.q.vary.length || several ? 41 : 81 };
  }
}
/* a number to type, with a slider below it where the range is known */
function dial(o, v, set) {
  const [low, high] = o.range || [];
  const typed = h('input.short', {
    type: 'number',
    step: o.whole ? 1 : 'any',
    value: v,
    'aria-label': o.name,
    oninput: () => {
      if (typed.value === '' || !isFinite(typed.value)) return;
      if (bar) bar.value = typed.value;
      set(+typed.value);
    },
  });
  const slide = x => {
    typed.value = x;
    set(x);
  };
  const step = o.whole ? 1 : (high - low) / 200;
  const bar = o.range && slider(v, slide, { min: low, max: high, step, 'aria-label': o.name });
  return h(
    'div.dial',
    h('div.row.between', h('span', math(ang(o.name))), typed),
    bar,
    o.help && h('span.hint', math(ang(o.help))),
  );
}

export const READ_BEFORE =
  'Dashed: the bands before the change. Solid: with it. Both on the same scale of energies, so that a shift is a shift. A colour stands for before or after here, not for filled or empty; the grey strip is the gap after the change.';

/* a piece with ends, or a single molecule: levels instead of bands. m: {e, low, high: share of a state in the outer tenth on either side, first, cells} */
export function modelLevels(m, gap, zero) {
  const n = m.e.map((_, i) => m.first + i + 1);
  /* the gap and as much again of the bands on both sides is what matters; a small gap is told in meV */
  const [lo, hi] = gap.metal
    ? [-1e9, 1e9]
    : [gap.vbm, gap.cbm].map((y, i) => y - zero + (i ? 2 : -2) * gap.gap);
  const small = !gap.metal && gap.gap < 0.01;
  const E = m.e.map(e => (small ? 1000 * e : e));
  const seen = m.cells ? m.e.map(e => e >= lo && e <= hi) : m.e.map(() => true);
  const side = m.e.map((_, i) => m.low[i] + m.high[i]);
  const dots = (name, slot, test) => ({
    name,
    slot,
    points: true,
    line: false,
    x: n.filter((_, i) => seen[i] && test(side[i])),
    y: E.filter((_, i) => seen[i] && test(side[i])),
  });
  const parts = m.cells
    ? [dots('Spread over the piece', 0, s => s <= 0.5), dots('At its ends', 1, s => s > 0.5)]
    : [dots('Levels', 0, () => true)];
  return h(
    'div.gap',
    chart({
      series: parts.filter(s => s.x.length),
      x: { label: 'Level, counted from the lowest' },
      y: { label: `Energy (${small ? 'meV' : 'eV'})` },
      bands:
        m.cells && !gap.metal
          ? [
              {
                y0: (small ? 1000 : 1) * (gap.vbm - zero),
                y1: (small ? 1000 : 1) * (gap.cbm - zero),
                color: 'var(--ink)',
                opacity: 0.05,
              },
            ]
          : [],
      read: 'Every dot is one state. The grey strip is the gap of the endless model. Dots inside it can only sit where the model ends; two that lie on each other are one state at each end.',
      file: 'model-levels',
      height: 340,
    }),
    h(
      'p.muted.small',
      m.cells ? `${m.cells} cells in a row, cut off at both ends. ` : '',
      m.filled > m.first && `The lowest ${m.filled} levels are filled.`,
    ),
  );
}

/* ---- the gap and the phases while options change. v: {axes, names, gap, number, kind: what the number is} */
const PHASE_OF_MODEL = {
  chern: n => `Chern number ${fmt(n)}`,
  z2: n => (n ? 'Topological insulator' : 'Ordinary insulator'),
  strong: n => (n ? 'Strong topological insulator' : 'Not a strong topological insulator'),
  ends: n => (n ? 'Majorana states at both ends' : 'Ordinary superconductor'),
  centre: n => `Electrons centred at ${fmt(n, 2)}`,
};
/* the phase at every point and the colour each keeps: the ordinary one is grey. No list: too many numbers to be phases */
function phasesOf(v) {
  const at = v.number.map((n, i) => {
    if (n == null) return null;
    const x = +n.toFixed(2) + 0;
    return x === 0 && v.kind[i] !== 'centre' ? 'plain' : `${v.kind[i]} ${x}`;
  });
  const order = k => (k === 'plain' ? -1e6 : +k.split(' ')[1]);
  const all = [...new Set(at.filter(Boolean))].sort((a, b) => order(a) - order(b));
  if (!all.length || all.length > 7) return { at: at.map(() => null), list: [] };
  const zeros = new Set(v.kind.filter((k, i) => at[i] === 'plain'));
  let slot = 0;
  return {
    at,
    list: all.map(n => {
      const [kind, x] = n.split(' ');
      return n === 'plain'
        ? { n, name: [...zeros].map(k => PHASE_OF_MODEL[k](0)).join(', or '), color: 'var(--ink3)' }
        : { n, name: PHASE_OF_MODEL[kind](+x), color: `var(--s${++slot})` };
    }),
  };
}
export function modelPhases(v, id) {
  const { at, list } = phasesOf(v);
  const open = v.gap.map(g => Math.max(0, g ?? 0));
  const top = Math.max(...open);
  const small = top < 0.01;
  const unit = small ? 'meV' : 'eV';
  const size = open.map(g => (small ? 1000 * g : g));
  const file = id + '-options';
  const names = v.names.map(ang);
  if (v.axes.length === 1) {
    const [x] = v.axes;
    const parts = list.length
      ? [
          ...list,
          ...(at.some((n, i) => n == null && open[i] > 0)
            ? [{ n: null, name: 'Gap', color: 'var(--ink)' }]
            : []),
        ]
      : [{ n: null, name: 'Gap', color: 'var(--s1)' }];
    /* a point where the phase changes belongs to both sides, so that the curves meet */
    const mine = (p, i) => at[i] === p.n || (at[i] == null && (at[i - 1] === p.n || at[i + 1] === p.n));
    return chart({
      series: parts.map(p => ({
        name: p.name,
        color: p.color,
        area: true,
        x,
        y: size.map((g, i) => (mine(p, i) ? g : null)),
      })),
      x: { label: names[0] },
      y: { label: `Gap (${unit})`, zero: true },
      read: 'How the gap changes with the option. Where the curve touches zero the gap closes, and only there can the model go over into another phase. The colour tells which phase it is in.',
      file,
      height: 320,
    });
  }
  const [x, y] = v.axes;
  const cell = (a, b) => {
    const near = (A, u) =>
      Math.max(
        0,
        Math.min(A.length - 1, Math.round(((u - A[0]) / (A[A.length - 1] - A[0])) * (A.length - 1))),
      );
    return near(x, a) * y.length + near(y, b);
  };
  const by = new Map(list.map(p => [p.n, p]));
  const paint = () => {
    const ink = n => rgb(css(n).replace(/^#(.)(.)(.)$/, '#$1$1$2$2$3$3'));
    const ground = ink('--surface');
    const full = new Map(list.map(p => [p.n, ink(p.color.slice(4, -1))]));
    return (a, b) => {
      const i = cell(a, b);
      const c = full.get(at[i]);
      const t = c && top ? 0.15 + 0.85 * Math.sqrt(open[i] / top) : 0;
      return ground.map((g, k) => 255 * (t ? t * c[k] + (1 - t) * g : g));
    };
  };
  const map = {
    x,
    y,
    z: x.map((_, i) => size.slice(i * y.length, (i + 1) * y.length)),
    xlabel: names[0],
    ylabel: names[1],
    zlabel: `Gap (${unit})`,
    height: 420,
    file,
  };
  if (!list.length)
    return heat({
      ...map,
      read: 'A strong colour means a wide gap, a faint one a small gap. The faintest lines are where the gap closes.',
    });
  return heat({
    ...map,
    paint,
    numbers: () => [
      [...names, `Gap (${unit})`, 'Phase'],
      ...size.map((g, i) => [
        x[Math.floor(i / y.length)],
        y[i % y.length],
        g,
        by.get(at[i])?.name || (open[i] > 0 ? 'not known' : 'no gap'),
      ]),
    ],
    tell: (a, b) => {
      const i = cell(a, b);
      return `${by.get(at[i])?.name || (open[i] > 0 ? 'Not known' : 'No gap')}: ${fmt(size[i], 3)} ${unit}`;
    },
    key: h(
      'div.leg',
      list.map(p => h('span', h('i.sq', { style: { background: p.color } }), p.name)),
    ),
    read: 'Each colour is a phase, and the stronger the colour, the wider the gap. The faint lines between two colours are where the gap closes: a model cannot change its phase without that.',
  });
}
