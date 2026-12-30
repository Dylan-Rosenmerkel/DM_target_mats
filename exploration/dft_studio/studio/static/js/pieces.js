/* Pieces that the pages are made of: tables, rows of numbers with their meaning, parts to unfold. */
import { into } from './dialogs.js';
import { add, h } from './dom.js';
import { S } from './state.js';
import { ang, extent, fmt, formulas, spaceGroup, unit } from './text.js';

/* more('Title', 'short hint', content or () => content): click-down section; a function is only run when first opened */
/* A section that opens on a click; its content is made only then. What the user opens stays open when the page is drawn again.
   open: open from the start; 'always': even if the user had closed it */
export function more(title, hint, body, open) {
  const known = (S.opened[S.at] = S.opened[S.at] || new Map());
  if (open !== 'always') open = known.get(title) ?? open;
  const b = h('div.body');
  const d = h('details.more', { open }, h('summary', h('span', title), hint && h('span.muted', hint)), b);
  let done = false;
  const fill = () => {
    if (done || !d.open) return;
    done = true;
    const r = typeof body === 'function' ? body(b) : body;
    if (r && r.then) into(b, () => r);
    else if (r) add(b, r);
  };
  d.firstChild.addEventListener('click', () => known.set(title, !d.open));
  d.addEventListener('toggle', fill);
  fill();
  return d;
}

export function kv(rows) {
  return h(
    'dl.kv',
    rows.filter(r => r && r[1] != null && r[1] !== '').map(([a, b]) => [h('dt', a), h('dd', b)]),
  );
}

/* a crystal that misses a higher symmetry by a hair, with a button that repairs it */
export const nearlySymmetric = (info, repair) =>
  info.nearly &&
  h(
    'div.msg',
    `Almost symmetric: moving the atoms by at most ${fmt(info.nearly.moved_A, 1)} Å turns `,
    spaceGroup(info.sg_symbol),
    ' into ',
    spaceGroup(info.nearly.symbol),
    '. Measured or rounded positions often hide the real symmetry; runs then take longer and levels that belong together split. ',
    repair && h('button.sm', { onclick: repair }, 'Use ', spaceGroup(info.nearly.symbol)),
  );

export const plusMinus = i => (i.error ? [' ', h('small', `± ${fmt(i.error, 2)}`)] : '');

/* the value of an entry of a section, without its unit */
const saidValue = i =>
  typeof i.value === 'number'
    ? fmt(i.value, i.unit === 'A' ? 5 : 4)
    : i.value == null
      ? '–'
      : typeof i.value === 'string'
        ? ang(i.value).replace(/^\w/, c => c.toUpperCase())
        : i.value;

/* the same with its uncertainty and unit, for a table */
export const amount = i => [saidValue(i), plusMinus(i), i.unit && i.value != null ? ' ' + unit(i.unit) : ''];

function item(i) {
  const num = typeof i.value === 'number';
  const v = saidValue(i);
  return h(
    'div.it',
    h('div.l', formulas(i.label)),
    h(
      'div',
      { class: 'v' + (num || String(v).length < 13 ? '' : ' t') + (/^[A-Za-z ]{7,}$/.test(v) ? ' w' : '') },
      v,
      plusMinus(i),
      i.unit && i.value != null ? [' ', h('small', unit(i.unit))] : '',
    ),
    i.note && h('div.n', formulas(ang(i.note))),
  );
}

/* small coloured label: ok, warn, bad, acc or nothing */
export const tag = (kind, ...t) => h('span', { class: 'tag ' + (kind || '') }, t);

export const items = L => h('div.items', L.map(item));

/* the first numbers answer the question; the others, and what each one means, are one click away */
export const headline = (L, n = 3) => items(L.slice(0, n).map((i, k) => (k ? { ...i, note: null } : i)));

export function meaning(L, note, n = 3) {
  const rest = L.slice(n);
  if (!rest.length && !note && !L.some((i, k) => k && i.note)) return null;
  return more(
    rest.length ? 'All numbers' : 'What these numbers mean',
    rest.map(i => i.label).join(', '),
    () => h('div.gap', items(L), note && h('p.note', formulas(ang(note)))),
  );
}

/* one line for a closed section: its first number, or the range over several runs */
export function gist(sections) {
  const L = sections.map(s => s.items[0]).filter(Boolean);
  if (!L.length) return '';
  const { label, value, unit: u } = L[0];
  const { id, title } = sections[0];
  const name =
    id === 'dm' ? 'from' : label === title ? '' : label.replace(/^[A-Z](?=[a-z])/, c => c.toLowerCase());
  if (typeof value !== 'number') return (name && name + ': ') + (value ?? '–');
  const V = L.map(i => i.value).filter(v => typeof v === 'number');
  const [lo, hi] = extent(V).map(v => fmt(v, 3));
  return `${name} ${lo === hi ? lo : `${lo} to ${hi}`} ${unit(u) || ''}`.trim();
}

export function table(head, rows, a = {}) {
  return h(
    'div',
    { class: a.scroll ? 'scroll' : 'wide' },
    h(
      'table',
      h(
        'thead',
        h(
          'tr',
          head.map((t, i) => h('th', { class: a.num && a.num.includes(i) ? 'num' : null }, t)),
        ),
      ),
      h(
        'tbody',
        rows.map(r =>
          h(
            'tr',
            r.map((c, i) =>
              h(
                'td',
                { class: a.num && a.num.includes(i) ? 'num' : null },
                typeof c === 'number' ? fmt(c, a.d || 5) : c,
              ),
            ),
          ),
        ),
      ),
    ),
  );
}

export const doi = r =>
  r && r[1]
    ? h('a', { href: 'https://doi.org/' + r[1], target: '_blank', rel: 'noopener' }, r[0])
    : r && r[0];

export const link = (href, ...t) => h('a', { href }, t);

export const head = (t, sub, ...right) =>
  h('div.head', h('div', h('h1', t), sub && h('p', sub)), right.length ? h('div.row', right) : null);
