/* The editor for an own functional: a share of exact exchange, a sum of library parts, or a formula for the exchange. */
import { later, loadLibxc } from './api.js';
import { chart } from './charts.js';
import { clear, h } from './dom.js';
import { ownButtons, watcher } from './entries.js';
import { field, FORMULA, numField, seg, select, textField } from './fields.js';
import { about, PART } from './functionals.js';
import { more, table } from './pieces.js';
import { go } from './route.js';
import { S } from './state.js';
import { math, words } from './text.js';

/* the names in a formula that stand for numbers: not s, not a function such as exp(…), not the e of 1e-5 */
export function namesIn(formula) {
  const out = new Set();
  for (const m of formula.matchAll(/[\p{L}_][\p{L}\p{N}_]*|\d*\.?\d+(?:[eE][+-]?\d+)?/gu))
    if (!/^[\d.]/.test(m[0]) && m[0] !== 's' && !/^\s*\(/.test(formula.slice(m.index + m[0].length)))
      out.add(m[0]);
  return [...out];
}
const CORRELATIONS = ['GGA_C_PBE', 'GGA_C_PBE_SOL', 'GGA_C_LYP', 'GGA_C_PW91', 'LDA_C_PW'];

/* What a new functional is until something is typed. kind: how it is made; every kind keeps its own numbers, so that nothing is lost by looking at
   another one */
const NEW_FUNCTIONAL = {
  kind: 'hybrid',
  name: '',
  base: 'HSE06',
  fraction: 0.3,
  parts: [
    ['GGA_X_PBE', 1],
    ['GGA_C_PBE', 1],
  ],
  formula: '1 + kappa - kappa/(1 + mu*s^2/kappa)',
  params: [
    { id: 'kappa', default: 0.804 },
    { id: 'mu', default: 0.2195 },
  ],
  correlation: 'GGA_C_PBE',
};
const HOW_MADE = [
  ['hybrid', 'Share of exact exchange'],
  ['sum', 'Library parts'],
  ['formula', 'Formula'],
];

/* Each of the three ways to make a functional: fields for the definition q; look(): something changed */
function hybridFields(q, look) {
  const starts = [
    ['HSE06', 'HSE06: exact exchange at short range'],
    ['PBE0', 'PBE0: exact exchange at every range'],
  ];
  const base = v => {
    q.base = v;
    look();
  };
  const share = v => {
    q.fraction = v == null ? null : v / 100;
    look();
  };
  return [
    h(
      'p.muted',
      'Exact exchange opens the gap: about 1 eV for 25 % in silicon. One over the electronic dielectric constant is a good first guess for the share.',
    ),
    h(
      'div.fields',
      field('Start from', select(starts, q.base, base)),
      numField(
        'Exact exchange (%)',
        +(100 * q.fraction).toFixed(6),
        share,
        { min: 0, max: 100 },
        'HSE06 and PBE0 have 25 %.',
      ),
    ),
  ];
}
function sumFields(q, look) {
  const rows = h('div.gap');
  const changed = () => {
    draw();
    look();
  };
  const row = (part, i) => {
    const [id, weight] = part;
    const weigh = e => {
      part[1] = e.target.value === '' ? null : +e.target.value;
      look();
    };
    const remove = () => {
      q.parts.splice(i, 1);
      changed();
    };
    return h(
      'div.row',
      h('code', { style: { flex: 1 } }, id),
      h('input', {
        type: 'number',
        step: 'any',
        value: weight,
        style: { width: '100px' },
        'aria-label': 'Weight of ' + id,
        oninput: weigh,
      }),
      h('button.sm.quiet', { 'aria-label': 'Remove ' + id, onclick: remove }, '✕'),
    );
  };
  const draw = () => clear(rows, q.parts.map(row));
  const use = x => {
    if (q.parts.some(([id]) => id === x.id)) return;
    q.parts.push([x.id, 1]);
    changed();
  };
  draw();
  return [
    h(
      'p.muted',
      'Parts of the library with a weight for each. Quantum ESPRESSO can use it when all weights are 1.',
    ),
    rows,
    more('Add a part', 'from the libxc library', () => partSearch(use)),
  ];
}
function formulaFields(q, look) {
  const params = h('div.fields');
  /* one field for every name in the formula, apart from s */
  const readNames = () => {
    q.params = namesIn(q.formula).map(id => q.params.find(p => p.id === id) || { id, default: 1 });
    const number = p =>
      numField(math(p.id), p.default, v => {
        p.default = v;
        look();
      });
    clear(params, q.params.map(number));
  };
  const typed = v => {
    q.formula = v;
    readNames();
    look();
  };
  const correlation = v => {
    q.correlation = v;
    look();
  };
  const known = S.libxc
    .filter(x => x.usable && !x.only && x.kind === 'C' && x.family !== 'MGGA')
    .map(x => x.id);
  const correlations = [...new Set([...CORRELATIONS, ...known])].map(x => [x, x]);
  readNames();
  return [
    h(
      'p.muted',
      'The factor by which the exchange energy exceeds that of a uniform electron gas, as a function of s, the size of the density gradient. PBE and PBEsol differ in it by one number.',
    ),
    textField(
      'F(s) =',
      q.formula,
      typed,
      'Use + − * / ^, brackets, sqrt, exp, log, tanh, arctan. Every other name becomes a number that you set below.',
      FORMULA,
    ),
    params,
    field('Correlation', select(correlations, q.correlation, correlation)),
  ];
}
const KIND_FIELDS = { hybrid: hybridFields, sum: sumFields, formula: formulaFields };

/* r: the answer of the server about a definition {error, checks, s, curves} */
const functionalLook = r => [
  r.error && h('div.msg.warn', r.error),
  r.curves &&
    chart({
      series: Object.entries(r.curves).map(([name, y], i) => ({
        name,
        x: r.s,
        y,
        slot: i,
        dash: i && '5 4',
      })),
      x: { label: 'Reduced gradient s' },
      y: { label: 'Enhancement F(s)' },
      title: 'Exchange compared with a uniform electron gas',
      read: 'How much more exchange energy the electrons gain where their density changes quickly, compared with an even gas. At 1 the formula gives what LDA gives. PBE is drawn for comparison.',
      file: 'enhancement',
      height: 280,
    }),
  r.checks?.length > 0 && findings(r.checks),
];

/* the editor; old: the entry that is changed, if there is one */
export async function functionalEditor(old) {
  await loadLibxc();
  const q = structuredClone({ ...NEW_FUNCTIONAL, ...old?.definition });
  const form = h('div.gap');
  const out = h('div', { 'aria-live': 'polite' });
  const look = watcher(
    'functional',
    () => q,
    r => clear(out, functionalLook(r)),
  );
  const make = kind => {
    q.kind = kind;
    clear(form, KIND_FIELDS[kind](q, look));
    look();
  };
  make(q.kind);
  const tryIt = id => go(`new?m=cur-Si-diamond&goal=scf&functional=${id}`);
  return h(
    'div.grid.g2',
    h(
      'div.card.gap',
      textField('Name', q.name, v => (q.name = v), '', { placeholder: 'For example: HSE for GaAs' }),
      seg(HOW_MADE, q.kind, make, 'How it is made'),
      form,
      ownButtons('functional', old, () => q, [['Save and try it on silicon', tryIt]]),
    ),
    h('div.card.gap', h('h2', 'How it looks'), out),
  );
}

/* what a check found: passed, worth a look, or a plain statement */
const findings = L =>
  h(
    'div.trust',
    L.map(c =>
      h(
        'div',
        h(
          'span.tag.' + (c.ok == null ? 'info' : c.ok ? 'ok' : 'warn'),
          c.ok == null ? 'Note' : c.ok ? 'Good' : 'Look',
        ),
        h('div', c.text),
      ),
    ),
  );

/* the parts of libxc that can be used, with a search */
function partSearch(use) {
  const out = h('div');
  const draw = later(q => {
    const hits = S.libxc
      .filter(x => x.usable && !x.only && words(q).every(w => about(x).includes(w)))
      .slice(0, 30);
    clear(
      out,
      table(
        ['Name', 'Part', 'Description', ''],
        hits.map(x => [
          h('code', x.id),
          PART[x.kind],
          x.name,
          h('button.sm', { type: 'button', onclick: () => use(x) }, 'Add'),
        ]),
        { scroll: true },
      ),
    );
  }, 120);
  draw('');
  return h(
    'div.gap',
    h('input', {
      type: 'search',
      placeholder: 'Search by name, author or year',
      'aria-label': 'Search the library',
      oninput: e => draw(e.target.value),
    }),
    out,
  );
}
