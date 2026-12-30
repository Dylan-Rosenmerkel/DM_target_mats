/* What the finished runs found out about a material: a table of property, value, method and measured value, then the curves (datasheet.py). */
import { api } from './api.js';
import { CURVES, finished, labelled, methodOf, MOST, overlay } from './compare.js';
import { errorBox, save } from './dialogs.js';
import { clear, h } from './dom.js';
import { amount, link, more } from './pieces.js';
import { goal } from './state.js';
import { program } from './status.js';
import { fmt, formulas, sentence } from './text.js';

/* the newest run of every method */
function onePerMethod(runs) {
  const seen = new Set();
  return [...runs]
    .sort((a, b) => b.created - a.created)
    .filter(r => {
      const key = methodOf(r) + program(r);
      return !seen.has(key) && seen.add(key);
    });
}

const atOnce = name => (name === 'Band gap' ? 3 : 1); // methods of one property before a click
const SHORT_SHEET = 8; // properties: a longer table shows its first two groups, and the others fold out

function propertyTable(d) {
  const method = (v, name) => {
    const run = d.runs[v.run];
    return [
      link('#/run/' + v.run, methodOf(run)),
      h(
        'small',
        [
          program(run),
          v.note,
          run.volume != null && `volume ${run.volume > 0 ? '+' : ''}${fmt(run.volume, 2)} %`,
          run.goal === 'relax' && !name.startsWith('Lattice') && 'relaxed cell',
          v.more > 0 && `finest of ${v.more + 1} runs`,
        ]
          .filter(Boolean)
          .join(', '),
      ),
    ];
  };
  const rows = ({ name, values, measured }) => {
    const L = values.length ? values : [null];
    const line = (v, i) =>
      h(
        'tr',
        { class: i ? 'also' : null },
        h('td', i ? '' : name),
        h('td.num', v ? amount(v) : h('span.muted', 'not computed')),
        h('td', v && method(v, name)),
        h('td', !i && measured && [amount(measured), measured.note && `, ${measured.note}`]),
      );
    const all = L.map(line);
    const rest = all.slice(atOnce(name));
    if (!rest.length) return all;
    rest.forEach(r => (r.hidden = true));
    const open = h(
      'button.quiet',
      {
        onclick: () => {
          rest.forEach(r => (r.hidden = false));
          open.remove();
        },
      },
      rest.length === 1 ? '1 other method' : `${rest.length} other methods`,
    );
    all[atOnce(name) - 1].children[2].append(open);
    return all;
  };
  const table = (groups, first) =>
    h(
      'div.wide',
      h(
        'table.sheet_',
        first &&
          h(
            'thead',
            h(
              'tr',
              ['Property', 'Value', 'Method', 'Measured'].map((t, i) =>
                h('th', { class: i === 1 ? 'num' : null }, t),
              ),
            ),
          ),
        groups.map(g =>
          h(
            'tbody',
            first && h('tr', h('th.of', { colspan: 4, scope: 'rowgroup' }, g.title)),
            g.rows.map(rows),
          ),
        ),
      ),
    );
  const long = d.groups.reduce((n, g) => n + g.rows.length, 0) > SHORT_SHEET;
  const folded = long ? d.groups.slice(2) : [];
  return [
    table(long ? d.groups.slice(0, 2) : d.groups, true),
    folded.length > 0 &&
      h(
        'div.card.stack.sheets_',
        folded.map(g =>
          more(g.title, g.rows.length === 1 ? sentence(g.rows[0].name) : `${g.rows.length} properties`, () =>
            table([g]),
          ),
        ),
      ),
  ];
}

/* the same as a file */
const sheetText = d =>
  [
    'property,value,uncertainty,unit,method,program,run',
    ...d.groups.flatMap(g =>
      g.rows.flatMap(r => [
        ...r.values.map(v => {
          const run = d.runs[v.run];
          return [r.name, v.value, v.error, v.unit, methodOf(run), program(run), v.run];
        }),
        ...(r.measured ? [[r.name, r.measured.value, '', r.measured.unit, 'measured', '', '']] : []),
      ]),
    ),
  ]
    .map(L => (Array.isArray(L) ? L.map(x => `"${String(x ?? '').replace(/"/g, '""')}"`).join() : L))
    .join('\n');

/* every kind of curve that a run has: the first two at once, the others behind a click */
function sheetCurves(d) {
  const runs = Object.values(d.runs);
  const kinds = CURVES.map(c => [
    c,
    onePerMethod(runs.filter(r => r.has.includes(c.name))).slice(0, 4),
  ]).filter(([, L]) => L.length);
  if (!kinds.length) return null;
  const figure = ([curve, L]) => {
    const place = h('div', h('p.muted.small.wait', 'Loading'));
    const draw = async () => {
      const full = await Promise.all(L.map(r => finished(r.id)));
      const one = overlay(curve, full, labelled(full), 1);
      clear(
        place,
        one && one.draw(),
        L.length === 1 && h('p.small', link('#/run/' + L[0].id, methodOf(L[0])), ', ', program(L[0])),
      );
    };
    draw().catch(e => clear(place, errorBox(e)));
    return h('figure.of_', h('h3', curve.name), place);
  };
  return [
    h('div.grid.g2', kinds.slice(0, 2).map(figure)),
    kinds.length > 2 &&
      h(
        'div.card.stack',
        more(
          'More curves',
          kinds
            .slice(2)
            .map(([c]) => sentence(c.name))
            .join(', '),
          () => h('div.grid.g2', kinds.slice(2).map(figure)),
        ),
      ),
  ];
}

/* what one would ask first about a material that has no run */
const START_WITH = { molecule: ['relax', 'scf', 'tddft'], default: ['relax', 'bands', 'optics', 'phonons'] };

export function dataSheet(id, material) {
  const box = h('div.gap', h('p.muted.wait', 'Looking for finished runs'));
  const fill = async () => {
    const d = await api('datasheet?material=' + encodeURIComponent(id));
    const n = Object.keys(d.runs).length;
    const gap = d.groups.flatMap(g => g.rows).find(r => r.name === 'Band gap');
    const methods = [...new Set((gap?.values || []).map(v => v.run))].slice(0, MOST);
    const ask = START_WITH[material.character] || START_WITH.default;
    clear(
      box,
      h(
        'div.row.between',
        h('h2', 'Properties'),
        h(
          'div.row',
          methods.length > 1 &&
            h(
              'a.btn.sm',
              { href: '#/compare/' + methods.map(encodeURIComponent).join('/') },
              'Compare the methods',
            ),
          n > 0 &&
            h(
              'button.sm',
              { onclick: () => save(`${material.info.formula}-properties.csv`, sheetText(d), 'text/csv') },
              'Download table',
            ),
        ),
      ),
      n > 0 && propertyTable(d),
      !n &&
        h(
          'div.row',
          h('span.muted', 'Nothing computed yet. Start with'),
          ask.map(g => h('a.btn.sm', { href: `#/new?m=${encodeURIComponent(id)}&goal=${g}` }, goal(g).name)),
        ),
      n > 0 && sheetCurves(d),
      d.others.length > 0 &&
        h(
          'div.card.stack',
          more(
            'Runs on crystals made from it',
            'layers, surfaces, strained or doped cells; not in the table',
            () =>
              h(
                'ul.tight',
                d.others.map(r =>
                  h(
                    'li',
                    link('#/run/' + r.id, formulas(r.name)),
                    h('span.muted.small', ` ${methodOf(r)}, ${program(r)}`),
                  ),
                ),
              ),
          ),
        ),
    );
  };
  fill().catch(e => clear(box, errorBox(e)));
  return box;
}
