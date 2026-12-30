/* Own calculations: the shelf, the start of one that builds on a finished run, and what its run returned. */
import { api } from './api.js';
import { wayView } from './barriers.js';
import { byte, twoWays } from './berry.js';
import { chart, howToRead } from './charts.js';
import { isDark, ramp } from './colors.js';
import { drawGrid, firstLevel } from './density.js';
import { guard, save } from './dialogs.js';
import { add, clear, h } from './dom.js';
import { check, field, numField, select, slider, textField } from './fields.js';
import { heat } from './maps.js';
import { miniature } from './picture.js';
import { head, link, more, table } from './pieces.js';
import { go } from './route.js';
import { rampKey } from './stage.js';
import { goal, isExample, S } from './state.js';
import { structureFromRun } from './status.js';
import { extent, fmt, formulas } from './text.js';
import { viewer } from './viewer.js';

export const calcLink = (x, base) =>
  (x.earlier ? '#/own/start/' : '#/new?goal=') +
  x.id +
  (x.earlier && base ? '?base=' + encodeURIComponent(base) : '');
/* does a finished run have what the calculation asks for? holds: the names in S.boot.own.holds */
export const suits = (x, holds) => x.earlier && x.needs.every(k => holds.includes(k));
export const calcList = () => [...S.boot.goals.filter(g => g.own), ...S.boot.calculations];
export const needText = x =>
  x.needs.map(k => S.boot.own.holds[k][0]).join(' and ') + (x.dft ? ', then new DFT' : '');

/* a small drawing of what a calculation gives */
const GIVES = {
  curves: '<path d="M14 62C34 60 40 18 60 20s28 34 66 30"/><path d="M14 72h112" opacity=".35"/>',
  maps:
    '<g fill="currentColor" stroke="none">' +
    Array.from({ length: 40 }, (_, k) => {
      const [x, y] = [k % 8, Math.floor(k / 8)];
      const o = 0.12 + 0.75 * Math.exp(-((x - 5) ** 2 + 1.6 * (y - 1.4) ** 2) / 6);
      return `<rect x="${22 + 12 * x}" y="${12 + 12 * y}" width="12" height="12" opacity="${o.toFixed(2)}"/>`;
    }).join('') +
    '</g>',
  volumes:
    '<ellipse cx="52" cy="42" rx="26" ry="20"/><ellipse cx="88" cy="42" rx="26" ry="20"/><ellipse cx="52" cy="42" rx="12" ry="9" opacity=".5"/><ellipse cx="88" cy="42" rx="12" ry="9" opacity=".5"/>',
  structures:
    '<path d="M40 60 70 22l30 38zM40 60l60 0M70 22v26M40 60l30-12 30 12" opacity=".45"/><g fill="currentColor"><circle cx="40" cy="60" r="7"/><circle cx="100" cy="60" r="7"/><circle cx="70" cy="22" r="7"/><circle cx="70" cy="48" r="5"/></g>',
  movies:
    '<g fill="currentColor"><circle cx="45" cy="30" r="8"/><circle cx="95" cy="30" r="8"/><circle cx="45" cy="60" r="8"/><circle cx="95" cy="60" r="8"/></g><path d="M56 26q8 4 0 8M106 26q8 4 0 8M34 56q-8 4 0 8M84 56q-8 4 0 8M112 24q11 6 0 12" opacity=".6"/>',
  numbers: '<path d="M30 28h80M30 44h56M30 60h68" />',
};
const givesPicture = x => {
  if (x.picture) return miniature(x.picture);
  const kind = ['movies', 'volumes', 'maps', 'curves', 'structures'].find(k => x.gives.includes(k));
  const s = h('svg', {
    viewBox: '0 0 140 84',
    width: 140,
    height: 84,
    fill: 'none',
    stroke: 'currentColor',
    'stroke-width': 2.5,
    'stroke-linecap': 'round',
    'stroke-linejoin': 'round',
    'aria-hidden': 'true',
  });
  s.innerHTML = GIVES[kind || 'numbers'];
  return h('div.blank', s);
};

/* #/own/calculation, and #/own/calculation?base=RUN from the page of a finished run */
export async function calcShelf(box, base) {
  const d = base && (await api('job?id=' + encodeURIComponent(base)));
  const all = calcList().filter(x => !d || suits(x, d.holds));
  const card = x =>
    h(
      'a.mat',
      { href: calcLink(x, base) },
      h('div.shot', givesPicture(x)),
      h('b', x.name),
      h('small', x.earlier ? needText(x) : 'DFT with GPAW'),
    );
  const write = h(
    'a.mat',
    { href: '#/own/calculation/' + (base ? 'after' : 'new') },
    h('div.shot', h('div.blank', '{ }')),
    h('b', 'Write your own'),
    h('small', 'a short Python function'),
  );
  const shelf = (title, text, L) =>
    L.length > 0 && h('section.gap', h('div', h('h2', title), h('p.muted', text)), h('div.mats', L));
  const own = all.filter(x => !x.id.startsWith('own_studio_'));
  const ready = all.filter(x => x.id.startsWith('own_studio_'));
  add(box, [
    head(
      d ? 'Go on from this run' : 'Own calculations',
      d
        ? ['Small programs that work with the results of ', formulas(d.job.name), '.']
        : 'Small Python programs that Studio starts, follows and draws. Use one of these, change it, or write your own.',
    ),
    h(
      'div.shelves',
      own.length > 0 &&
        shelf(
          'Yours',
          'Files in your own folder.',
          own.map(x =>
            h('div.stack', card(x), h('a.small', { href: '#/own/calculation/' + x.id }, 'Change the file')),
          ),
        ),
      shelf(
        d ? 'Ready to use' : 'On a finished run',
        d
          ? 'Each one can be opened and changed.'
          : 'They read the bands, vibrations, loss function or density of a run you already have. Most take seconds.',
        [...ready.filter(x => x.earlier).map(card), write],
      ),
      !d &&
        shelf(
          'With new DFT',
          'They move atoms, stretch cells or repeat a ground state many times, and collect what comes out.',
          ready.filter(x => !x.earlier).map(card),
        ),
      h('p.muted.small', link('#/guide/own', 'How to write one'), ' takes five minutes to read.'),
    ),
  ]);
}

/* one field of a file as an input. put(key, value) */
function optionField(key, o, value, put) {
  if (o.choices)
    return field(
      o.name,
      select(
        o.choices.map(c => [String(c), String(c)]),
        String(value),
        v =>
          put(
            key,
            o.choices.find(c => String(c) === v),
          ),
      ),
      o.help,
    );
  if (typeof o.value === 'boolean') return check(o.name, value, v => put(key, v), o.help);
  if (typeof o.value === 'number') return numField(o.name, value, v => put(key, v), {}, o.help);
  return textField(o.name, value, v => put(key, v), o.help);
}

/* #/own/start/ID?base=RUN: choose the finished run and the options */
export async function calcStart(box, id, base) {
  const x = calcList().find(g => g.id === id);
  if (!x) {
    add(box, [head('Not found'), h('p', 'This calculation does not exist any more.')]);
    return;
  }
  const { runs, missing } = await api(
    `fitting?needs=${x.needs.join()}&programs=${encodeURIComponent(x.programs.join())}`,
  );
  const ready = id.startsWith('own_studio_');
  const q = { base: runs.some(r => r.id === base) ? base : runs[0]?.id };
  const options = Object.fromEntries(Object.entries(x.options).map(([k, o]) => [k, o.value]));
  if (S.mem.again && S.mem.again.goal === id) Object.assign(options, S.mem.again.options);
  S.mem.again = null;
  const about = h('div');
  const drawAbout = guard(async () => {
    const now = q.base;
    clear(about, h('p.muted.small', 'Loading…'));
    const d = await api('job?id=' + encodeURIComponent(now));
    if (now !== q.base) return;
    clear(
      about,
      viewer(d.view, { bare: true, height: 240 }).el,
      h('p', h('a', { href: '#/run/' + encodeURIComponent(now) }, formulas(d.job.name))),
      h(
        'p.muted.small',
        d.holds
          .filter(k => k !== 'anything')
          .map(k => S.boot.own.holds[k][0])
          .join(', '),
      ),
    );
  });
  const begin = guard(async () => {
    if (x.dft) {
      await structureFromRun(q.base);
      S.mem.after = { goal: id, base: q.base };
      return go('new?goal=' + id);
    }
    const r = await api('launch', {
      goal: id,
      params: { options },
      extra: { base: q.base },
      ...(cores && { cores: cores.value }),
    });
    return go('run/' + r.id);
  });
  const cores = x.programs.length > 0 && { value: S.boot.settings.cores || S.boot.cores };
  const wanted = x.needs.filter(k => S.boot.own.holds[k][1]);
  add(box, [
    head(
      x.name,
      x.what,
      h('a.btn', { href: '#/own/calculation/' + id }, ready ? 'Open the file' : 'Change the file'),
    ),
    missing.length > 0 &&
      h(
        'div.msg.warn',
        `It starts ${missing.join(' and ')}, which was not found on this computer. Install it, or add its folder to the PATH before you start Studio.`,
      ),
    !runs.length
      ? h(
          'div.card.gap',
          h('h2', 'It needs a finished run first'),
          h('p', `A run with ${needText({ ...x, dft: false })}.`),
          h(
            'div.row',
            [...new Set(wanted.flatMap(k => S.boot.own.holds[k][1]))]
              .filter(g => S.boot.goals.some(y => y.id === g))
              .map(g => h('a.btn', { href: '#/new?goal=' + g }, goal(g).name)),
          ),
        )
      : h(
          'div.grid.side',
          h(
            'div.card.gap',
            field(
              'Finished run',
              select(
                runs.map(r => [r.id, r.name + (isExample(r.id) ? ' (example)' : '')]),
                q.base,
                v => {
                  q.base = v;
                  drawAbout();
                },
              ),
              `It needs ${needText({ ...x, dft: false })}; ${runs.length === 1 ? 'one run has that' : runs.length + ' runs have that'}.`,
            ),
            !x.dft &&
              Object.entries(x.options).map(([k, o]) =>
                optionField(k, o, options[k], (key, v) => (options[key] = v)),
              ),
            cores && numField('Cores', cores.value, v => (cores.value = v), { min: 1, step: 1 }),
            h(
              'div.row',
              h('button.primary', { onclick: begin }, x.dft ? 'Set up the calculation' : 'Start'),
              x.dft && h('span.muted.small', 'Next come its options, the functional and the accuracy.'),
            ),
          ),
          h('div.stick.gap', h('div.card.gap', about)),
        ),
  ]);
  if (q.base) drawAbout();
}

/* ---- the page of a run */
const READ_OWN = {
  map: 'Each point of the picture stands for one pair of values on the axes; its colour gives the size. Move over it to read the numbers.',
  volume:
    'Every point on the surface has the same value. Blue is positive, orange negative. Move the slider to go further in or out.',
};

/* any numbers as a map: from zero in one colour, or through zero in two */
export function ownMap(m, file) {
  const unit = t => (/\(([^)]*)\)\s*$/.exec(t || '') || [])[1];
  const same = !!unit(m.xlabel) && unit(m.xlabel) === unit(m.ylabel); // lengths or momenta: drawn to scale
  const all = m.z.flat().filter(v => v != null);
  const [lo, hi] = extent(all);
  const top = Math.max(-lo, hi) || 1;
  const signed = Math.min(-lo, hi) > 0.03 * top; // a little noise around zero is no second sign
  const size = v => fmt(Math.abs(v) < 1e-4 * top ? 0 : v, 3);
  const z = m.x.map((_x, i) => m.y.map((_y, j) => m.z[j][i])); // a colour map wants z[x][y]
  const near = (A, v) => {
    let i = 0;
    while (i < A.length - 2 && A[i + 1] < v) i++;
    return [i, Math.max(0, Math.min(1, (v - A[i]) / (A[i + 1] - A[i])))];
  };
  const value = (a, b) => {
    const [i, u] = near(m.x, a);
    const [j, v] = near(m.y, b);
    const four = [z[i][j], z[i][j + 1], z[i + 1][j], z[i + 1][j + 1]];
    if (four.includes(null)) return z[u < 0.5 ? i : i + 1][v < 0.5 ? j : j + 1];
    return (1 - u) * ((1 - v) * four[0] + v * four[1]) + u * ((1 - v) * four[2] + v * four[3]);
  };
  const tint = v => (signed ? byte(twoWays(v / top)) : ramp((v - lo) / (hi - lo || 1)));
  return heat({
    title: m.title || '',
    x: m.x,
    y: m.y,
    z,
    max: top,
    xlabel: m.xlabel || 'x',
    ylabel: m.ylabel || 'y',
    zlabel: m.zlabel || 'Value',
    height: same ? 460 : 380,
    equal: same,
    paint: () => {
      const none = isDark() ? [40, 42, 46] : [236, 236, 238];
      return (a, b) => {
        const v = value(a, b);
        return v == null ? none : tint(v);
      };
    },
    tell: (a, b) => {
      const v = value(a, b);
      return v == null ? 'No value here' : `${m.zlabel || 'Value'}: ${fmt(v, 4)}`;
    },
    key: () =>
      rampKey(size(signed ? -top : lo), `${size(signed ? top : hi)} ${m.zlabel || ''}`, t =>
        tint(signed ? (2 * t - 1) * top : lo + t * (hi - lo)),
      ),
    read: m.read || READ_OWN.map,
    file,
  });
}
function ownVolume(d, V, n) {
  const id = encodeURIComponent(d.job.id);
  const v = viewer(d.view, { height: 400 });
  const side = h('div.gap', h('p.muted.small', 'Loading…'));
  guard(async () => {
    const G = await api(`own_part?id=${id}&kind=volume&n=${n}`);
    let part = firstLevel(G);
    const line = h('p.muted.small');
    const draw = () => {
      drawGrid(v, G, d, part);
      const top = Math.max(Math.abs(G.min), Math.abs(G.max));
      const at = `${fmt(part * top, 3)} ${V.unit || ''}`.trim();
      line.textContent = `Surface at ${G.min < -part * top ? '±' : ''}${at}. Values from ${fmt(V.min, 3)} to ${fmt(V.max, 3)}.`;
    };
    clear(
      side,
      field(
        'Surface at this share of the largest value',
        slider(
          part,
          x => {
            part = x;
            draw();
          },
          { min: 0.02, max: 0.95, step: 0.01, 'aria-label': 'Surface at this share of the largest value' },
        ),
      ),
      line,
      h('a.btn.sm', { href: `/api/cube?id=${id}&field=own${n}`, download: '' }, 'Download as cube file'),
      howToRead(V.read || READ_OWN.volume) || '',
    );
    draw();
  })();
  return h('div', h('div.ct', V.title || 'Volume'), h('div.grid.view', v.el, side));
}

function ownStructure(d, x) {
  const box = h('div.gap', h('p.muted.small', 'Loading…'));
  guard(async () => {
    const r = await api('structure', { structure: x.structure });
    clear(
      box,
      viewer(r.view, { height: 320 }).el,
      h(
        'div.row',
        h(
          'button.sm',
          {
            onclick: () => {
              S.mem.structure = {
                structure: r.structure,
                info: r.info,
                view: r.view,
                character: r.character,
                name: r.info.formula,
                id: d.job.material_id,
              };
              S.mem.draft = null;
              go('new');
            },
          },
          'Compute with this structure',
        ),
        h(
          'button.sm.quiet',
          {
            onclick: guard(async () => {
              const t = await api('tools/export', { structure: x.structure, format: 'cif' });
              save(`${d.job.id}-${x.title.toLowerCase().replace(/[^a-z0-9]+/g, '-')}.cif`, t.text);
            }),
          },
          'Download as CIF',
        ),
      ),
    );
  })();
  return h('div', h('div.ct', x.title), box);
}

function ownMovie(d, m, n) {
  const box = h('div', h('p.muted.small', 'Loading…'));
  guard(async () => {
    const film = await api(`own_part?id=${encodeURIComponent(d.job.id)}&kind=movie&n=${n}`);
    const say = m.labels && (x => m.labels[Math.round(x * (m.labels.length - 1))]);
    clear(box, wayView(film, { say, height: 400, seconds: Math.max(3, m.frames / 15) }));
  })();
  return h('div', h('div.ct', m.title || 'Film'), box);
}

export function ownResults(x, d) {
  const id = d.job.id;
  const L = k => x[k] || [];
  const from = d.job.extra.base;
  return h(
    'div.gap',
    from &&
      h(
        'p.muted.small',
        'From the finished run ',
        h('a', { href: '#/run/' + encodeURIComponent(from) }, formulas(x.from || from)),
        '.',
      ),
    L('movies').map((m, i) => ownMovie(d, m, i + 1)),
    L('volumes').map((v, i) => ownVolume(d, v, i + 1)),
    L('maps').map((m, i) => ownMap(m, `${id}-map${i + 1}`)),
    L('curves').map((c, i) => {
      const lines = Array.isArray(c.y) ? { '': c.y } : c.y;
      return chart({
        series: Object.entries(lines).map(([name, y], k) => ({
          name,
          x: c.x,
          y,
          slot: k,
          points: c.dots || c.x.length < 25,
          line: !c.dots || c.x.length < 25,
        })),
        x: { label: c.xlabel || '', log: !!c.logx },
        y: { label: c.ylabel || '', log: !!c.log },
        title: c.title || '',
        read: c.read || '',
        file: `${id}-curve${i + 1}`,
      });
    }),
    L('structures').map(s => ownStructure(d, s)),
    L('tables').map(t =>
      more(t.title || 'Table', `${t.rows.length} rows`, () =>
        table(
          t.columns || [],
          t.rows.map(row => row.map(v => (typeof v === 'number' ? fmt(v) : (v ?? '–')))),
          { scroll: true },
        ),
      ),
    ),
    L('notes').map(t => h('p.small.muted', t)),
  );
}
