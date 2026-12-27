/* Edges and surfaces: a crystal cut along any plane, a layer along any line. One Wannier model serves every cut. */
import { api } from './api.js';
import { TICK } from './bands.js';
import { chart } from './charts.js';
import { into, toast } from './dialogs.js';
import { clear, h } from './dom.js';
import { field, seg } from './fields.js';
import { heat } from './maps.js';
import { items, more } from './pieces.js';
import { fmt, sentenceCase } from './text.js';

export const minus = plane => plane.map(v => (v < 0 ? -v + '\u0305' : v)).join('');
const cutName = (x, plane, name) => (name ? sentenceCase(name) : `(${minus(plane)})`);

/* what the two rims are called: by the atoms they end in, or plainly when they are alike */
function rimNames(x) {
  const noun = x.layer ? 'edge' : 'surface';
  return x.rims[0] === x.rims[1]
    ? [`One ${noun}`, `The other ${noun}`]
    : x.rims.map(a => `${sentenceCase(noun)} ending in ${a}`);
}

const cornerTicks = x => x.ticks.map(([v, t]) => [v, TICK[t.replace('-', '')] || t.replace('-', '−')]);
const gapLines = x => (x.gap > 0.005 ? [{ y: 0 }, { y: x.gap }] : [{ y: 0 }]);
export const FROM_FILLED = 'Energy above the filled states (eV)';

/* states on the outermost layer of half a crystal, for each rim and far inside */
export function rimPicture(x) {
  const names = rimNames(x);
  const box = h('div');
  const show = key =>
    clear(
      box,
      heat({
        x: x.x,
        y: x.E,
        z: x.maps[key].map(row => row.map(n => x.max * (n / 400) ** 2)), // SHADES in edges.py
        max: x.max,
        xticks: cornerTicks(x),
        hlines: gapLines(x),
        xlabel: x.layer ? 'Momentum along the edge' : 'Momentum in the surface',
        ylabel: FROM_FILLED,
        zlabel: 'States per eV',
        read: 'The strong lines are states that sit at the rim; the faint areas are the states of the inside, seen from its rim. Whatever is missing under “Deep inside” lives only at the rim.',
        height: 380,
        file: `rim-${key}`,
      }),
    );
  show('low');
  return h(
    'div.gap',
    seg(
      [
        ['low', names[0]],
        ['high', names[1]],
        ['inside', 'Deep inside'],
      ],
      'low',
      show,
      'Where to look',
    ),
    box,
    h(
      'p.muted.small',
      x.gap > 0.005
        ? 'Strong colour: many states. The dashed lines bound the gap. Whatever crosses it lives only at the rim.'
        : 'Strong colour: many states. Compare with “Deep inside”: what is missing there lives at the rim.',
    ),
  );
}

/* bands of a ribbon or slab: thin lines, with a mark on every state that sits on a rim */
export function ribbonBands(x, id, axis = FROM_FILLED) {
  const s = x.strip;
  const names = rimNames(x);
  const bands = s.e[0].map((_, i) => s.e.map(row => row[i]));
  /* the same rule as on_rims() in edges.py */
  const marks = on => {
    const X = [];
    const Y = [];
    s.e.forEach((row, i) =>
      row.forEach((e, j) => {
        const both = s.low[i][j] + s.high[i][j];
        if (both > 0.6 && on(s.low[i][j] > 0.3 * both, s.high[i][j] > 0.3 * both)) {
          X.push(s.x[i]);
          Y.push(e);
        }
      }),
    );
    return { x: X, y: Y, points: true, line: false };
  };
  /* between two sides that are alike the states are shared: one colour, instead of one hidden under the other */
  const all = marks((a, b) => a || b);
  const alike = marks((a, b) => a && b).x.length > 0.8 * all.x.length;
  return h(
    'div',
    chart({
      series: [
        { name: 'All bands', x: s.x, ys: bands, color: 'var(--ink3)', width: 0.8 },
        ...(alike
          ? [{ name: x.layer ? 'On an edge' : 'On a surface', ...all, slot: 0 }]
          : [
              { name: names[0], ...marks((a, b) => a && !b), slot: 0 },
              { name: names[1], ...marks((a, b) => b && !a), slot: 1 },
              { name: 'Both', ...marks((a, b) => a && b), slot: 2 },
            ].filter(q => q.x.length)),
      ],
      x: { ticks: cornerTicks(x), lim: [x.x[0], x.x[x.x.length - 1]] },
      y: { label: axis, lim: [Math.max(x.E[0], -1.5), Math.min(x.E[x.E.length - 1], x.gap + 1.5)] },
      hlines: gapLines(x),
      read: 'The thin lines are all states of the ribbon. A coloured mark means that the state lives mostly at the rim. Marks that cross the gap carry current along the edge while the inside does not conduct.',
      file: id + '-ribbon',
      height: 380,
    }),
    h(
      'p.muted.small',
      `${x.layer ? 'A ribbon' : 'A slab'} of ${s.layers} rows, ${fmt(s.width, 3)} Å ${x.layer ? 'wide' : 'thick'}. A mark: more than 60 % of the state lies in the outer fifth on that side, or in both where the two sides are alike.`,
    ),
  );
}

const ribbonCurrent = (x, id) =>
  h(
    'div',
    chart({
      series: [{ name: 'Conductance', x: x.strip.channels.E, y: x.strip.channels.n }],
      x: { label: FROM_FILLED },
      y: { label: 'Conductance (e²/h)', zero: true },
      vlines: x.gap > 0.005 ? [{ x: 0 }, { x: x.gap }] : [{ x: 0 }],
      read: 'How many lanes are open for electrons at each energy. Every band that crosses the energy is one lane, so the line goes up and down in steps.',
      file: id + '-conductance',
      height: 280,
    }),
    h(
      'p.muted.small',
      `Both edges together, for a ribbon ${fmt(x.strip.width, 3)} Å wide at low temperature. Every band that crosses the energy carries ${x.spin ? 'one e²/h' : 'two e²/h, one per spin'}, as long as nothing scatters the electrons. Real ribbons carry less.`,
    ),
  );

function rimStates(x, id) {
  const names = rimNames(x);
  return h(
    'div',
    chart({
      series: [
        { name: names[0], x: x.E, y: x.dos.low, slot: 0 },
        { name: names[1], x: x.E, y: x.dos.high, slot: 1, dash: '7 5' },
        { name: 'Deep inside', x: x.E, y: x.dos.inside, color: 'var(--ink3)', dash: '5 4' },
      ],
      x: { label: FROM_FILLED },
      y: { label: 'States per eV on one row', zero: true },
      read: 'What the tip of a tunnelling microscope sees on the outermost row and in the middle. A peak that is missing deep inside belongs to the edge.',
      file: id + '-edge-states',
      height: 280,
    }),
  );
}

function cutAnswer(x, id) {
  const s = x.strip;
  const names = rimNames(x);
  const same = x.rims[0] === x.rims[1];
  const noun = x.layer ? 'edge' : 'surface';
  const L = [];
  if (s.in_gap)
    (same ? [0] : [0, 1]).forEach(i => {
      const v = s.in_gap[i];
      L.push({
        label: same ? `States on this ${noun}` : names[i],
        value: !v
          ? 'nothing in the gap'
          : v[1] - v[0] > 0.85 * x.gap
            ? 'all through the gap'
            : `${fmt(v[0], 2)} to ${fmt(v[1], 2)} eV`,
        note: v
          ? `Above the filled states; the gap is ${fmt(x.gap, 2)} eV`
          : `The gap is ${fmt(x.gap, 2)} eV`,
      });
    });
  if (s.protected)
    L.push({
      label: 'Protected',
      value: (s.weak || []).includes(true)
        ? 'on a clean surface'
        : s.protected.includes(true)
          ? 'yes'
          : s.protected.includes(null)
            ? 'not decided'
            : 'no',
      note: (s.weak || []).includes(true)
        ? 'A weak topological insulator: a surface whose atoms pair up can lose them'
        : s.protected.includes(true)
          ? 'An odd number of crossings: only magnetism can remove them'
          : 'An even number of crossings can be removed',
    });
  if (x.depth)
    L.push({ label: 'Reach inwards', value: x.depth, unit: 'A', note: 'In the middle of the gap' });
  return h(
    'div.gap',
    L.length > 0 && items(L),
    rimPicture(x),
    h(
      'div.stack',
      more(
        x.layer ? 'Bands of a ribbon' : 'Bands of a slab',
        'every state, and which of them sit on a rim',
        () => ribbonBands(x, id),
      ),
      s.channels && more('How much current a ribbon carries', 'in steps of e²/h', () => ribbonCurrent(x, id)),
      x.dos &&
        more(`States on the ${noun} by energy`, 'as a tunnelling tip sees them', () => rimStates(x, id)),
    ),
  );
}

/* choose a cut, see its states. x: a cut that is already known, else the first usual one is asked for. */
export function edgeView(d, known) {
  const id = d.job.id;
  const out = h('div');
  const bar = h('div.gap');
  const ask = q =>
    into(
      out,
      async () => use(await api('tools/edges', { id, ...q })),
      'Cutting the crystal. This takes up to a minute.',
    );
  const use = x => {
    const chip = (label, on, go) =>
      h('button.chip', { type: 'button', 'aria-pressed': String(on), onclick: go }, label);
    const now = String(x.plane);
    const listed = x.usual.some(u => String(u.plane) === now);
    clear(
      bar,
      h(
        'div.chips',
        { role: 'group', 'aria-label': 'Cut along' },
        x.usual.map(u =>
          chip(cutName(x, u.plane, u.name), String(u.plane) === now, () => ask({ plane: u.plane })),
        ),
        !listed && chip(cutName(x, x.plane, ''), true, () => null),
      ),
      h(
        'div.stack',
        more(
          'Another cut',
          x.cuts.length > 1 ? 'other indices, or between other atoms' : 'other indices',
          () =>
            h(
              'div.gap',
              field(
                'Miller indices',
                h('input', {
                  type: 'text',
                  value: x.plane.join(' '),
                  onchange: e => {
                    const p = e.target.value
                      .trim()
                      .split(/[\s,]+/)
                      .map(Number);
                    if (p.length !== 3 || p.some(v => !Number.isInteger(v)) || !p.some(Boolean))
                      toast('Three whole numbers, not all zero, for example 1 1 0');
                    else ask({ plane: p });
                  },
                }),
                x.layer
                  ? 'In the usual cell of the material. The last one is 0 for a layer.'
                  : 'In the usual (conventional) cell of the material.',
              ),
              x.cuts.length > 1 &&
                h(
                  'div',
                  h('p.muted.small', 'The cut runs between'),
                  h(
                    'div.chips',
                    x.cuts.map((c, i) =>
                      chip(`${c.below} and ${c.above}, ${fmt(c.width, 2)} Å apart`, i === x.where, () =>
                        ask({ plane: x.plane, where: i }),
                      ),
                    ),
                  ),
                ),
            ),
        ),
      ),
    );
    return cutAnswer(x, id);
  };
  if (known) clear(out, use(known));
  else ask({});
  return h('div.gap', bar, out);
}
