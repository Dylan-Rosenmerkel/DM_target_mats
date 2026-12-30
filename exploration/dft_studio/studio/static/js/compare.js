/* Several runs over each other: the same curve of each, what differs in their settings, and their numbers side by side. */
import { api } from './api.js';
import { bandWindow, joined, TICK } from './bands.js';
import { chart, slot } from './charts.js';
import { dialog, toast } from './dialogs.js';
import { add, clear, h } from './dom.js';
import { READ_OPTICS, READ_VIBRATIONS } from './drawings.js';
import { seg } from './fields.js';
import { ROOM } from './frame.js';
import { gist, head, link, more, plusMinus, table, tag } from './pieces.js';
import { go, page } from './route.js';
import { allRuns, goal, grid, S, xcName } from './state.js';
import { program } from './status.js';
import { ago, ang, chem, dur, fmt, formulas, unit } from './text.js';

export const MOST = 8; // as many as there are colours

/* compare a run with others: ticked in the list next to the page, or in a window where there is no room for the list */
export const compareWith = j => (ROOM.matches ? go('compare/' + encodeURIComponent(j.id)) : pickRuns(j));

/* choose the runs; first: a run that is already chosen, whose kind is offered first */
function pickRuns(first) {
  const done = allRuns().filter(j => j.status === 'done');
  const chosen = new Set(first ? [first.id] : []);
  const use = h('button.primary', {
    onclick: () => {
      box.close();
      go('compare/' + [...chosen].map(encodeURIComponent).join('/'));
    },
  });
  const say = () => {
    use.disabled = chosen.size < 2;
    use.textContent = chosen.size < 2 ? 'Choose at least two' : `Compare these ${chosen.size}`;
  };
  const row = j =>
    h(
      'label.c.timed',
      h('input', {
        type: 'checkbox',
        checked: chosen.has(j.id),
        onchange: e => {
          if (e.target.checked && chosen.size >= MOST) {
            e.target.checked = false;
            toast(`At most ${MOST} runs fit into one chart.`);
          } else if (e.target.checked) chosen.add(j.id);
          else chosen.delete(j.id);
          say();
        },
      }),
      h(
        'span',
        h('b', formulas(j.name)),
        h('span.hint', [xcName(j), program(j), ang(j.headline || '')].filter(Boolean).join(', ')),
      ),
      h('span.time', ago(j.created)),
    );
  const alike = first ? done.filter(j => j.goal === first.goal) : done;
  const others = done.filter(j => !alike.includes(j));
  say();
  const box = dialog(
    'Compare runs',
    h(
      'div.gap',
      h('div', use),
      alike.map(row),
      h(
        'div.stack',
        others.length > 0 &&
          more('Other kinds of run', 'only what they share can be compared', () =>
            h('div.gap', others.map(row)),
          ),
      ),
    ),
  );
}

/* the corners of a path without its lengths: two crystals of the same lattice type agree in these */
const corners = b => b.ticks.map(t => TICK[t[1]] || t[1]).join(' ');
/* stretch the path of `b` piece by piece so that its corners fall on those of `to` */
function alongPath(b, to) {
  const [from, onto] = [b.ticks, to.ticks].map(L => L.map(t => t[0]));
  return b.x.map(x => {
    const i = Math.max(
      0,
      from.findIndex((a, k) => x >= a - 1e-9 && x <= from[k + 1] + 1e-9 && from[k + 1] > a),
    );
    const t = (x - from[i]) / (from[i + 1] - from[i]);
    return onto[i] + t * (onto[i + 1] - onto[i]);
  });
}

/* one entry per kind of curve. get(run) -> null, or [{name, x, y | ys}]; path: the k-points that go with it */
const bandsOf = d => d.results.bands_soc || d.results.bands;
export const CURVES = [
  {
    name: 'Bands',
    y: 'Energy (eV)',
    path: d => {
      const b = bandsOf(d);
      const base = d.results.bands || b;
      return b && { x: b.x || base.x, ticks: b.ticks || base.ticks };
    },
    get: d => {
      const { ref } = bandWindow(d.results);
      return bandsOf(d).e.map((e, s, all) => ({
        name: all.length > 1 ? ['spin up', 'spin down'][s] : '',
        ys: e[0].map((_, n) => e.map(k => k[n] - ref)),
      }));
    },
    lim: [-8, 8],
    read: 'Each line is a band: the energies an electron can have at each momentum. One colour for each run. Where the lines lie on each other, the methods agree.',
    zero: 'Zero is the top of the filled bands of each run, or its Fermi level.',
  },
  {
    name: 'Density of states',
    x: { label: 'Energy (eV)', lim: [-14, 10] },
    y: 'States per eV and cell',
    get: d =>
      d.results.dos && [
        {
          name: '',
          x: d.results.dos.e,
          y: d.results.dos.total[0].map((_, i) => d.results.dos.total.reduce((a, s) => a + s[i], 0)),
        },
      ],
    zero: 'Zero is the top of the filled bands of each run, or its Fermi level.',
  },
  ...[
    ['Loss function', 'Im(−1/ε)', 'elf', 40, READ_OPTICS.elf],
    ['Absorption', 'Imaginary part of ε', 'eps2', 12, READ_OPTICS.eps],
  ].map(([name, y, key, end, read]) => ({
    name,
    read,
    x: { label: 'Photon energy (eV)', lim: [0, end] },
    y,
    get: d => {
      const O = d.extra.optics;
      return (
        O &&
        Object.entries(O.dirs).map(([a, D], i, all) => ({
          name: all.length > 1 ? `along ${a}` : '',
          x: O.w,
          y: D[key],
          dash: ['', '5 3', '2 3'][i],
        }))
      );
    },
  })),
  {
    name: 'Vibrations',
    read: READ_VIBRATIONS,
    y: 'Energy (meV)',
    path: d => d.extra.phonons && { x: d.extra.phonons.x, ticks: d.extra.phonons.ticks },
    get: d => {
      const f = d.extra.phonons.freq_meV;
      return [{ name: '', ys: f[0].map((_, n) => f.map(k => k[n])) }];
    },
  },
  {
    name: 'Density of vibrations',
    x: { label: 'Energy (meV)' },
    y: 'Modes per meV and cell',
    get: d => d.extra.phonons && [{ name: '', x: d.extra.phonons.dos.e_meV, y: d.extra.phonons.dos.dos }],
  },
  {
    name: 'Eliashberg function',
    x: { label: 'Energy of the vibration (meV)' },
    y: 'α²F',
    get: d => d.extra.coupling && [{ name: '', x: d.extra.coupling.curve.w, y: d.extra.coupling.curve.a2f }],
  },
];

/* the shortest name that tells runs apart: run => text */
export function labelled(runs) {
  const unique = f => new Set(runs.map(f)).size === runs.length;
  const short = [
    d => d.job.formula,
    d => methodOf(d.job),
    d => program(d.job),
    d => `${methodOf(d.job)}, ${program(d.job)}`,
    d => `${goal(d.job.goal).name}, ${methodOf(d.job)}`,
    d => d.job.name,
  ];
  return (runs.length > 1 && short.find(unique)) || (d => `${methodOf(d.job)} (${runs.indexOf(d) + 1})`);
}

/* a finished run with its results, kept while the page is open: they do not change any more */
const DONE = new Map();
export async function finished(id) {
  if (!DONE.has(id)) {
    const d = await api('job?id=' + encodeURIComponent(id));
    if (d.state.status !== 'done') return d;
    if (DONE.size > 24) DONE.delete(DONE.keys().next().value);
    DONE.set(id, d);
  }
  return DONE.get(id);
}

/* {name, draw(near)} for a kind of curve that at least `least` of the runs have, else null. near: only the bands around the gap */
export function overlay(curve, runs, label, least = 2) {
  const own = runs.map(d => (curve.path ? curve.path(d) : null));
  const has = runs.filter((d, i) => (curve.path ? own[i] : curve.get(d)));
  if (has.length < least) return null;
  const first = own.find(Boolean);
  const other = curve.path ? has.filter(d => corners(own[runs.indexOf(d)]) !== corners(first)) : [];
  const shown = has.filter(d => !other.includes(d));
  if (shown.length < least) return null;
  const draw = near => {
    const series = shown.flatMap(d => {
      const i = runs.indexOf(d);
      return curve.get(d).map((s, k) => ({
        ...s,
        ...(first && { x: alongPath(own[i], first), dash: k ? '5 3' : null }),
        name: [runs.length > 1 && label(d), s.name].filter(Boolean).join(', '),
        slot: i,
        width: 1.7,
      }));
    });
    const said = [
      first &&
        shown.some(d => d.job.formula !== shown[0].job.formula) &&
        'The paths are stretched so that their corners meet.',
      other.length > 0 &&
        `Not shown, because the path through the Brillouin zone is another one: ${other.map(label).join(', ')}.`,
    ].filter(Boolean);
    return h(
      'div',
      chart({
        series,
        legend: true,
        x: first
          ? {
              label: 'Path through the Brillouin zone',
              ticks: joined(first.ticks),
              lim: [first.x[0], first.x[first.x.length - 1]],
            }
          : curve.x,
        y: { label: curve.y, lim: near ? near : curve.lim, zero: !first },
        read: [curve.read || 'The same quantity from each run, one colour for each.', curve.zero]
          .filter(Boolean)
          .join(' '),
        file: 'compare',
        height: 400,
        ...(first && { tipx: () => '' }),
      }),
      said.length > 0 && h('p.muted.small', said.join(' ')),
    );
  };
  return { name: curve.name, draw };
}

/* the settings that differ, and what that means for the comparison */
function differences(runs) {
  const settings = d => {
    const { job } = d;
    const p = job.params;
    const yes = v => (v ? 'yes' : 'no');
    return {
      Material: job.formula,
      Functional: xcName(p),
      Program: program(job),
      'Cutoff (eV)': p.ecut,
      'k-points': grid(p),
      'Smearing (eV)': p.smearing,
      'Spin-orbit coupling': yes(p.soc),
      Magnetic: yes(p.spin),
      'Hubbard U (eV)':
        Object.entries(p.U || {})
          .map(([e, u]) => `${e} ${u}`)
          .join(', ') || 'none',
    };
  };
  const all = runs.map(settings);
  const keys = Object.keys(all[0]).filter(k => new Set(all.map(s => String(s[k] ?? '–'))).size > 1);
  /* the grid follows the size of the cell: with other materials it is no difference in method */
  const method = keys.filter(k => k !== 'Material' && !(k === 'k-points' && keys.includes('Material')));
  const names = method.map(k =>
    k.replace(/ \(.*/, '').replace(/^(?!Hubbard)[A-Z](?=[a-z])/, c => c.toLowerCase()),
  );
  const listed = names.join(', ').replace(/, ([^,]*)$/, ' and $1');
  const text = keys.includes('Material')
    ? method.length
      ? `Different materials, and also another ${listed}. A difference can come from either.`
      : 'Different materials, the same method.'
    : !method.length
      ? 'The same material with the same settings.'
      : method.length === 1
        ? `Only the ${listed} ${listed === 'k-points' ? 'differ' : 'differs'}.`
        : `The ${listed} differ. A change in the result has more than one possible cause.`;
  return {
    keys,
    all,
    text,
    clean: method.length === 0 || (method.length === 1 && !keys.includes('Material')),
  };
}

const gapOf = (d, name = 'Band gap') =>
  d.sections.find(s => s.id === 'gap')?.items.find(i => i.label === name);

/* the gap of every run as a number and as a bar, with a line at the measured value */
function gapTable(runs, label) {
  const known = S.boot.materials.find(m => m.id === runs[0].job.material_id)?.gap_exp ?? runs[0].job.gap_exp;
  const value = d => {
    const v = gapOf(d)?.value;
    return typeof v === 'number' ? v : gapOf(d) ? 0 : null;
  };
  const most = 1.08 * Math.max(known || 0, ...runs.map(value));
  const share = v => `${(100 * v) / most}%`;
  const time = d => {
    const { started, finished: end } = d.state;
    return started && end ? dur(end - started) : '–';
  };
  return h(
    'div.card.gap',
    h('h2', known > 0 ? 'Band gap against the measured value' : 'Band gap'),
    table(
      ['Method', 'Gap', '', 'Direct gap', 'k-points', 'Time'],
      runs.map((d, i) => {
        const v = value(d);
        const direct = gapOf(d, 'Smallest direct gap')?.value;
        return [
          link('#/run/' + d.job.id, label(d)),
          v == null ? '–' : v ? `${fmt(v, 3)} eV` : 'none',
          v != null &&
            most > 0 &&
            h(
              'div.gapbar',
              h('i', { style: { width: share(v), background: slot(i) } }),
              known > 0 && h('em', { style: { left: share(known) } }),
            ),
          typeof direct === 'number' ? `${fmt(direct, 3)} eV` : '–',
          grid(d.job.params) || '–',
          time(d),
        ];
      }),
      { num: [1, 3] },
    ),
    known > 0 &&
      h(
        'p.muted.small',
        `The line marks the measured gap, ${fmt(known, 4)} eV. LDA and PBE give gaps that are too small. Hybrids and GW correct that, at a far higher cost.`,
      ),
  );
}

page('compare', async (box, r) => {
  const ids = r.args.slice(0, MOST);
  /* where the list stands next to the page, the runs are ticked there */
  const again =
    !ROOM.matches &&
    h('button', { onclick: () => pickRuns(allRuns().find(j => j.id === ids[0])) }, 'Choose other runs');
  if (ids.length < 2) {
    const how = 'Lays the results of several runs over each other.';
    add(box, [
      head(
        'Compare runs',
        again ? how : `${how} Tick ${ids.length ? 'another one' : 'at least two'} in the list.`,
        again,
      ),
    ]);
    return;
  }
  const runs = await Promise.all(ids.map(finished));
  const D = differences(runs);
  const label = labelled(runs);
  const same = runs.every(d => d.job.formula === runs[0].job.formula);
  const L = CURVES.map(c => overlay(c, runs, label)).filter(Boolean);
  const picture = h('div');
  const gaps = runs.map(d => gapOf(d)?.value).filter(v => typeof v === 'number');
  const view = { name: L[0]?.name, near: false };
  const draw = change => {
    Object.assign(view, change);
    const near = view.near && [-1.5, Math.max(0, ...gaps) + 1.5];
    range.hidden = view.name !== 'Bands' || !gaps.length;
    clear(picture, L.find(c => c.name === view.name).draw(near));
  };
  const range = seg(
    ['All bands', 'Around the gap'],
    'All bands',
    v => draw({ near: v === 'Around the gap' }),
    'Range',
  );
  if (L.length) draw({});

  /* numbers: every section that at least two runs have */
  const by = new Map();
  for (const d of runs)
    for (const s of d.sections || []) {
      if (!s.items.length || (s.id === 'energy' && D.keys.includes('Material'))) continue; // no common zero
      if (!by.has(s.title)) by.set(s.title, []);
      const p = d.job.params;
      const how = [xcName(p), p.ecut && `${p.ecut} eV`, grid(p) && `${grid(p).replace(/ /g, '')} k`]
        .filter(Boolean)
        .join(', ');
      by.get(s.title).push({ ...s, job: d.job.id, step: label(d), by: how });
    }
  const shared = [...by].filter(([, S_]) => S_.length > 1);
  add(box, [
    head(
      same ? ['Compare runs of ', chem(runs[0].job.formula)] : 'Compare runs',
      runs.map(label).join(' · '),
      again,
    ),
    h(
      'div.card.gap.lead',
      h('div', tag(D.clean ? 'ok long' : 'warn long', D.text)),
      L.length > 0 &&
        h(
          'div.row.between',
          L.length > 1 &&
            seg(
              L.map(c => c.name),
              L[0].name,
              name => draw({ name }),
              'Curve',
            ),
          range,
        ),
      L.length ? picture : h('p.muted', 'These runs share no curve. Their numbers are below.'),
    ),
    same && gaps.length > 1 && gapTable(runs, label),
    h(
      'div.card.stack',
      shared.map(([title, S_]) =>
        more(title, gist(S_), () => compared(S_), !L.length && title === shared[0][0]),
      ),
      D.keys.length > 0 &&
        more('Settings that differ', D.keys.map(k => k.replace(/ \(.*/, '')).join(', '), () =>
          table(
            ['Run', ...D.keys],
            runs.map((d, i) => [link('#/run/' + d.job.id, label(d)), ...D.keys.map(k => D.all[i][k] ?? '–')]),
          ),
        ),
    ),
  ]);
});

/* the same quantities from several runs: one row per run */
export function compared(L) {
  const labels = [...new Set(L.flatMap(s => s.items.map(i => i.label)))];
  const of = (s, l) => s.items.find(i => i.label === l);
  const unitOf = l => unit((L.map(s => of(s, l)).find(i => i && i.unit) || {}).unit);
  const box = h('div');
  /* a press on a column sorts by it, a second one turns the order round; runs without the number stay at the end */
  const draw = (by, up) => {
    const key = s => (of(s, by) || {}).value;
    const order = (a, b) => {
      const [x, y] = [key(a), key(b)];
      if (x == null || y == null) return (x == null) - (y == null);
      return (
        (up ? 1 : -1) * (typeof x === 'number' && typeof y === 'number' ? x - y : String(x).localeCompare(y))
      );
    };
    const header = l =>
      h(
        'button.sort',
        { type: 'button', title: 'Sort by this column', onclick: () => draw(l, by === l ? !up : true) },
        l + (unitOf(l) ? ` (${unitOf(l)})` : ''),
        by === l && (up ? ' ↑' : ' ↓'),
      );
    clear(
      box,
      table(
        [
          'Run',
          ...labels.map(L.length > 2 ? header : l => l + (unitOf(l) ? ` (${unitOf(l)})` : '')),
          'Method',
        ],
        (by ? [...L].sort(order) : L).map(s => [
          link('#/run/' + s.job, s.step),
          ...labels.map(l => {
            const i = of(s, l) || {};
            return typeof i.value === 'number' ? [fmt(i.value, 4), plusMinus(i)] : (i.value ?? '–');
          }),
          s.by,
        ]),
        { scroll: true },
      ),
    );
  };
  draw(null, true);
  return box;
}

/* the method of a run in a few words; the program is named where the same functional ran in several */
export const methodOf = run => {
  const more = [run.params.spin && 'magnetism', run.params.soc && 'spin-orbit coupling'].filter(Boolean);
  const name = (run.goal === 'gw' ? 'GW on ' : '') + xcName(run.params);
  return more.length ? `${name} with ${more.join(' and ')}` : name;
};
