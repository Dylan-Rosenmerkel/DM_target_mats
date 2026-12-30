/* What heat does to a crystal: how long it gets, why, and which vibrations are to blame. Numbers come from heat.py. */
import { later } from './api.js';
import { joined, lifted } from './bands.js';
import { chart } from './charts.js';
import { clear, h } from './dom.js';
import { more } from './pieces.js';
import { extent, fmt } from './text.js';

const [PUSH, PULL] = ['Slower when it grows', 'Faster when it grows'];

export function heatView(x, id) {
  const layer = x.dimensions === 2;
  const axes = Object.keys(x.lengths);
  const across = f => axes.map((n, i) => ({ name: axes.length > 1 ? n : null, x: x.T, y: f(n), slot: i }));
  const T = { label: 'Temperature (K)' };
  const line = (y, label, read, file, extra = {}) =>
    chart({
      series: Array.isArray(y[0]) || typeof y[0] === 'object' ? y : [{ x: x.T, y, slot: 0 }],
      x: T,
      y: { label },
      read,
      file: `${id}-${file}`,
      height: 260,
      ...extra,
    });
  return h(
    'div.gap',
    line(
      across(n => x.lengths[n].map(v => 100 * (v / x.resting[n] - 1))),
      'Longer than at rest (%)',
      'How much longer the crystal is than one whose atoms do not move at all. It starts above zero, because atoms swing even at absolute zero. A straight rise is what a thermometer uses; a dip means that some vibrations pull the crystal together.',
      'length',
      { height: 300 },
    ),
    h(
      'div.stack',
      more('Why it grows', 'a slider for the temperature', () => heatValley(x, id)),
      more('Which vibrations do it', 'some push, some pull', () => heatCauses(x, id)),
      more('Thermal expansion', 'at every temperature', () =>
        line(
          across(n => x.alpha[n].map(v => 1e6 * v)),
          'Expansion (ppm/K)',
          'By how many millionths of its length the crystal grows for one more degree. It dies out in the cold, where vibrations freeze.',
          'expansion',
        ),
      ),
      more('Heat capacity', 'how much heat one more degree takes', () =>
        line(
          [
            { name: 'At constant pressure, as measured', x: x.T, y: x.Cp, slot: 0 },
            { name: 'At constant size', x: x.T, y: x.Cv, slot: 1 },
            ...(x.electrons ? [{ name: 'Of which the electrons', x: x.T, y: x.electrons.C, slot: 2 }] : []),
          ],
          'Heat capacity (J/(K mol))',
          `Per mole of atoms. In the cold most vibrations cannot be excited. When all of them are, every atom takes up 24.9 J/(K mol), the dashed line. Pushing the crystal apart takes a little more${x.electrons ? ', and so do the electrons, in proportion to the temperature' : ''}.`,
          'capacity',
          { hlines: [{ y: 24.943, label: '3 R' }] },
        ),
      ),
      more('Stiffness', 'crystals get softer', () =>
        line(
          x.B,
          layer ? 'Stiffness (N/m)' : 'Bulk modulus (GPa)',
          'The resistance against squeezing. A warm crystal is larger, its bonds are longer and give way more easily.',
          'stiffness',
        ),
      ),
      more('Free energy', 'what decides between two forms', () =>
        line(
          x.G.map(g => 1000 * (g - x.E0)),
          'Free energy (meV/atom)',
          'Energy minus temperature times entropy, counted from the crystal at rest. Of two forms of a material the one with the lower free energy is stable at that temperature, so compare the changes of two runs, not only their energies.',
          'free-energy',
        ),
      ),
    ),
  );
}

/* the free energy against the size: a valley that moves outwards when it gets warm */
function heatValley(x, id) {
  const c = x.curves;
  const best = c.F.map(F => c.x[F.indexOf(0)]);
  const top = Math.min(60, 1.3 * Math.max(c.rest[0], c.rest[c.rest.length - 1]));
  const picture = h('div');
  const word = h('p', { 'aria-live': 'polite' });
  const rest = c.x[c.rest.reduce((m, v, i) => (v < c.rest[m] ? i : m), 0)];
  const grown = s => 100 * (s / rest - 1);
  const show = i => {
    clear(
      picture,
      chart({
        series: [
          {
            name: 'Atoms at rest',
            x: c.x.map(grown),
            y: c.rest,
            color: 'var(--ink3)',
            width: 1.5,
            dash: '5 4',
          },
          { name: `At ${c.T[i]} K`, x: c.x.map(grown), y: c.F[i], slot: 1, width: 2.4 },
        ],
        x: { label: 'Longer than at rest (%)' },
        y: { label: 'Above the lowest (meV/atom)', lim: [0, top] },
        vlines: [{ x: grown(best[i]), label: 'takes this size' }],
        read: 'The crystal rolls to the bottom of the valley. With atoms at rest the bottom is where the energy is lowest. Vibrations are slower in a larger crystal, slower vibrations hold more entropy, and entropy counts more the hotter it is: the bottom moves to the right.',
        file: `${id}-valley-${c.T[i]}K`,
        height: 300,
      }),
    );
    clear(word, h('b', `${c.T[i]} K`), `: ${fmt(grown(best[i]), 2)} % longer than with atoms at rest.`);
  };
  const move = later(show, 15);
  const start = Math.max(0, c.T.indexOf(300));
  show(start);
  return h(
    'div.gap',
    h(
      'div.row',
      h('span.muted.small', 'Cold'),
      h('input', {
        type: 'range',
        min: 0,
        max: c.T.length - 1,
        step: 1,
        value: start,
        'aria-label': 'Temperature',
        style: { flex: 1 },
        oninput: e => move(+e.target.value),
      }),
      h('span.muted.small', `${c.T[c.T.length - 1]} K`),
    ),
    word,
    picture,
  );
}

/* every vibration along the usual lines, with a dot for how it answers to a change of size */
function heatCauses(x, id) {
  const p = x.path;
  const cut = lifted(p.x, [p.e]);
  const kinds = [
    [PUSH, 1, 'var(--s2)'],
    [PULL, -1, 'var(--s1)'],
  ].map(([name, sign, color]) => {
    const s = { name, x: [], y: [], sizes: [], points: true, line: false, color };
    p.g.forEach((G, i) =>
      G.forEach((g, n) => {
        if (sign * g <= 0.05 || i % 2) return;
        s.x.push(p.x[i]);
        s.y.push(p.e[i][n]);
        s.sizes.push(1.6 + Math.min(4, Math.abs(g)));
      }),
    );
    return s;
  });
  const flat = p.g.flat();
  const [least, most] = extent(flat);
  return [
    chart({
      series: [
        {
          x: cut.x,
          ys: cut.e[0][0].map((_, n) => cut.e[0].map(k => k[n])),
          color: 'var(--ink3)',
          width: 1,
        },
        ...kinds,
      ],
      x: {
        label: 'Path through the Brillouin zone',
        ticks: joined(p.ticks),
        lim: [p.x[0], p.x[p.x.length - 1]],
      },
      y: { label: 'Energy (meV)' },
      read: 'Each line is a way the atoms can vibrate. Orange dots: this vibration gets slower when the crystal is larger, so it pushes the crystal apart. Blue dots: it gets faster and pulls the crystal together, as in a string that is tightened. The larger the dot, the stronger the effect.',
      file: `${id}-grueneisen`,
      height: 340,
    }),
    h(
      'p.small',
      `When the ${x.dimensions === 2 ? 'area' : 'volume'} grows by 1 %, vibrations slow down by ${fmt(least, 2)} to ${fmt(most, 2)} %, by ${fmt(x.mean_gamma, 3)} % on average at room temperature. This number is called the Grüneisen parameter.`,
    ),
    chart({
      series: [{ x: x.spectrum.e, y: x.spectrum.share, slot: 0 }],
      x: { label: 'Energy of the vibration (meV)' },
      y: { label: 'Share of the expansion (% per meV)', zero: true },
      hlines: [{ y: 0, label: '' }],
      read: 'Where the expansion at room temperature comes from. Above zero: vibrations of this energy make the crystal grow. Below zero: they make it shrink.',
      file: `${id}-expansion-spectrum`,
      height: 220,
    }),
  ];
}
