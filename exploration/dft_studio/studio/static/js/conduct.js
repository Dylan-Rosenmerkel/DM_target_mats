/* How well vibrations carry heat: along every direction, in small grains, and which vibrations do it. Numbers come from conduct.py. */
import { later } from './api.js';
import { chart } from './charts.js';
import { clear, h } from './dom.js';
import { more } from './pieces.js';
import { extent, fmt, sentence } from './text.js';

/* what one meets every day, to give the numbers a scale (W/(m K) at room temperature) */
const EVERYDAY = [
  { y: 400, label: 'copper' },
  { y: 1, label: 'window glass' },
];

export function conductView(x, id) {
  if (!x.ways) return null;
  const room = x.T.indexOf(300);
  const many = x.ways.length > 1;
  const name = w => (many ? sentence(w.name) : null);
  const all = x.ways.flatMap(w => w.kappa);
  const [low, high] = extent(all);
  const several = (y, X) => x.ways.map((w, i) => ({ name: name(w), x: X, y: y(w), slot: i }));
  const simple = x.ways.map((w, i) => ({
    name: i ? null : 'If every collision stopped the flow',
    x: x.T,
    y: w.simple,
    color: `var(--s${i + 1})`,
    dash: '3 4',
    width: 1.4,
  }));
  const apart = x.ways.some(w => w.kappa[room] / w.simple[room] > 1.02);
  return h(
    'div.gap',
    chart({
      series: [
        ...(many
          ? several(w => w.kappa, x.T)
          : [{ name: apart ? 'Computed' : null, x: x.T, y: x.ways[0].kappa, slot: 0 }]),
        ...(apart ? simple : []),
      ],
      x: { label: 'Temperature (K)', log: true },
      y: { label: 'Heat conduction (W/(m K))', log: true },
      bands: x.known > x.T[0] ? [{ x0: x.T[0], x1: x.known, label: 'uncertain', color: 'var(--ink3)' }] : [],
      hlines: EVERYDAY.filter(l => l.y > low / 5 && l.y < high * 5),
      read: 'How much heat flows through the crystal. In the cold few vibrations are there to collide with, so they travel far. The warmer it is, the more collisions, and the worse the crystal conducts: twice the temperature, about half the conduction. The horizontal lines show familiar materials at room temperature.',
      file: `${id}-heat-conduction`,
      height: 320,
    }),
    h(
      'div.stack',
      more('In a film or in small grains', 'a slider for the size', () => conductGrains(x, id, name)),
      more('Which vibrations carry the heat', 'slow ones or fast ones', () =>
        chart({
          series: x.ways.map((w, i) => ({ name: name(w), x: w.spectrum.e, y: w.spectrum.share, slot: i })),
          x: { label: 'Energy of the vibration (meV)' },
          y: { label: 'Conduction per energy (W/(m K meV))', zero: true },
          read: 'Where the conduction at room temperature comes from. The area under the curve is the whole conduction. Usually sound waves carry nearly all of it: they are fast. To stop the heat, a material has to stop the vibrations under the peak.',
          file: `${id}-heat-carriers`,
          height: 260,
        }),
      ),
      more('How long vibrations live', 'also in the cold', () => conductLives(x, id)),
    ),
  );
}

/* the conductivity of a material made of grains of one size */
function conductGrains(x, id, name) {
  const word = h('p', { 'aria-live': 'polite' });
  const picture = h('div');
  const room = x.T.indexOf(300);
  const say = L =>
    L < 1000 ? `${fmt(L, 3)} nm` : L < 1e6 ? `${fmt(L / 1000, 3)} µm` : `${fmt(L / 1e6, 3)} mm`;
  const show = i => {
    const L = x.grains[i];
    clear(
      picture,
      chart({
        series: x.ways.map((w, n) => ({ name: name(w), x: x.grains, y: w.grains, slot: n })),
        x: { label: 'Size of the grains, or thickness of a film (nm)', log: true },
        y: { label: 'Heat conduction at 300 K (W/(m K))', zero: true },
        vlines: [{ x: L, label: say(L) }],
        read: 'Every vibration also stops at the border of its grain. Grains smaller than the way a vibration travels between two collisions cut its share of the heat. The curve is flat where the size no longer matters.',
        file: `${id}-grains`,
        height: 280,
      }),
    );
    clear(
      word,
      h('b', say(L)),
      ': ',
      x.ways
        .map(
          w =>
            `${fmt(w.grains[i], 3)} W/(m K)${w.name ? ` ${w.name}` : ''}, ${fmt((100 * w.grains[i]) / w.kappa[room], 2)} %`,
        )
        .join('; ') + ' of a large crystal.',
    );
  };
  const start = x.grains.findIndex(L => L >= 100);
  show(start);
  return h(
    'div.gap',
    h(
      'div.row',
      h('span.muted.small', '1 nm'),
      h('input', {
        type: 'range',
        min: 0,
        max: x.grains.length - 1,
        step: 1,
        value: start,
        'aria-label': 'Size of the grains',
        style: { flex: 1 },
        oninput: later(e => show(+e.target.value), 15),
      }),
      h('span.muted.small', '1 cm'),
    ),
    word,
    picture,
  );
}

function conductLives(x, id) {
  const m = x.modes;
  const cold = m.cold_ps.map((t, i) => [m.e_meV[i], t]).filter(([, t]) => t > 0);
  return [
    chart({
      series: [
        {
          name: 'Near absolute zero',
          x: cold.map(c => c[0]),
          y: cold.map(c => c[1]),
          points: true,
          line: false,
          r: 2.4,
          opacity: 0.6,
          slot: 0,
        },
        {
          name: 'At 300 K',
          x: m.e_meV,
          y: m.time_ps,
          points: true,
          line: false,
          r: 2.4,
          opacity: 0.6,
          slot: 1,
        },
      ],
      x: { label: 'Energy of the vibration (meV)' },
      y: { label: 'Life of the vibration (ps)', log: true },
      read: 'Each dot is a vibration, and its height the mean time until it merges with another one, splits in two, or bounces off a rare isotope. In the cold there is nothing to merge with. Fast vibrations still split, so what a dark-matter particle shakes loose turns into sound within the time shown.',
      file: `${id}-lifetimes`,
      height: 320,
    }),
    h(
      'p.small',
      'One over the lifetime is the width of a line in a spectrum. A life of 1 ps gives a line 0.66 meV wide.',
    ),
  ];
}
