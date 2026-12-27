/* Quantum dots: what a run of a dot or of a film of dots found (dot_levels.py). dotbuilder.js cuts them out. */
import { bandChart } from './bands.js';
import { chart } from './charts.js';
import { shadeOf } from './colors.js';
import { clear, h } from './dom.js';
import { FROM_FILLED } from './edges.js';
import { seg } from './fields.js';
import { heat } from './maps.js';
import { more } from './pieces.js';
import { fmt } from './text.js';

/* the choice between the two spin directions, where a dot has them */
function bySpin(count, picture) {
  const box = h('div', picture(0));
  if (count < 2) return box;
  const names = [
    [0, 'Spin up'],
    [1, 'Spin down'],
  ];
  return h(
    'div.gap',
    seg(names, 0, s => clear(box, picture(s)), 'Spin'),
    box,
  );
}

/* the bands of the crystal as blocks, and next to them the levels of the dot */
function levelLadder(x, id) {
  const [left, right] = [1.35, 2.65];
  const picture = s => {
    const v = x.split || x.levels[s];
    const rungs = (name, from, to, color) => ({
      name,
      x: [left, right],
      ys: v.e.slice(from, to).map(e => [e, e]),
      color,
      width: 1.6,
    });
    const top = x.shift ? x.shift.filled : 0;
    const start = x.shift ? x.gap - x.shift.empty : x.gap;
    const low = Math.min(0, top) - 1.5;
    const high = Math.max(x.gap, start) + 1.5;
    const block = (y0, y1, color) => ({ x0: 0.1, x1: 1, y0, y1, color, opacity: 0.35 });
    const moved = (from, to) => ({
      x: 1.17,
      y: (from + to) / 2,
      text: `${fmt(Math.abs(to - from), 3)} eV`,
      halo: true,
    });
    const arrow = (from, to, color) => ({
      name: '',
      x: [1, left],
      y: [from, to],
      color,
      dash: '4 4',
      width: 1.2,
      quiet: true,
    });
    return h(
      'div',
      chart({
        series: [
          rungs('Filled', 0, v.filled, 'var(--filled)'),
          rungs('Empty', v.filled, v.e.length, 'var(--empty)'),
          x.shift && arrow(top, 0, 'var(--filled)'),
          x.shift && arrow(start, x.gap, 'var(--empty)'),
        ],
        x: {
          lim: [0, 2.8],
          plain: true,
          ticks: x.shift
            ? [
                [0.55, 'Crystal'],
                [2, 'Dot'],
              ]
            : [[2, 'Dot']],
        },
        y: { label: FROM_FILLED, lim: [low, high] },
        bands: x.shift ? [block(low, top, 'var(--filled)'), block(start, high, shadeOf('var(--empty)'))] : [],
        texts: x.shift ? [moved(top, 0), moved(start, x.gap)] : [],
        read: 'Left: the bands of the crystal, filled and empty. Right: the levels of the dot, one line each. The size pushes the filled levels down and the empty ones up, by the amounts written between the two. The scales of the two calculations are matched at the potential of the atoms inside.',
        file: id + '-levels',
        height: 400,
      }),
    );
  };
  return bySpin(x.split ? 1 : x.levels.length, picture);
}

/* every level as a mark: how high, and how much of it lies on the surface */
function trapPicture(x, id) {
  const picture = s => {
    const v = x.levels[s];
    const part = (name, from, to, color) => ({
      name,
      x: v.zones.slice(from, to).map(z => 100 * (1 - z[0])),
      y: v.e.slice(from, to),
      points: true,
      line: false,
      color,
    });
    return h(
      'div',
      chart({
        series: [
          part('Filled', 0, v.filled, 'var(--filled)'),
          part('Empty', v.filled, v.e.length, 'var(--empty)'),
        ],
        x: { label: 'Share of the state on the outer atoms (%)', lim: [0, 100] },
        y: { label: FROM_FILLED, lim: [-2, (x.plain_gap || 0) + 2] },
        vlines: [{ x: 100 * x.traps.even, label: 'spread evenly' }],
        read: 'One mark for each level. Marks on the left lie inside the dot, and their energy follows its size. Marks far to the right sit on the surface: they are traps, and follow what closes it.',
        file: id + '-surface',
        height: 340,
      }),
    );
  };
  return bySpin(x.levels.length, picture);
}

const lightPicture = (x, id) =>
  h(
    'div',
    chart({
      series: [{ name: 'Absorption', x: x.light.w, y: x.light.section }],
      x: { label: 'Energy of the light (eV)' },
      y: { label: 'Cross-section of one dot (Å²)', zero: true },
      vlines: x.metal ? [] : [{ x: x.gap, label: 'gap' }],
      read: 'How large a dot looks to light of each colour. Every step from a filled to an empty level gives a line, as high as light can drive it. Electrons that attract the holes they leave shift the lines down, which is not in here.',
      file: id + '-absorption',
      height: 300,
    }),
  );

/* the gap of wider dots, from the bands of the crystal and this dot */
/* steps at finite momentum, with the border of what dark matter can do: energy = speed x momentum at most */
export function stepPicture(x, id) {
  const m = x.momentum;
  return h(
    'div',
    heat({
      x: m.q,
      y: m.w,
      z: m.z,
      xlabel: 'Momentum (keV)',
      ylabel: 'Energy (eV)',
      zlabel: 'Strength before screening',
      read: `Momentum handed over to the right, energy upwards. Each stripe is a step from a filled to an empty level, and a strong colour means that the dot takes this pair readily. Dark matter can only do what lies below the dashed line, since it moves at ${fmt((m.reach / 1000) * 299792, 3)} km/s at most; light sits at the left edge. The other electrons of the dot weaken every step; that is not in this picture, but it is in the Rate Lab.`,
      over: (svg, X, Y) => {
        const low = m.w[0] / m.reach;
        const top = Math.min(m.q[m.q.length - 1], m.w[m.w.length - 1] / m.reach);
        svg.append(
          h('line', {
            x1: X(low),
            y1: Y(m.w[0]),
            x2: X(top),
            y2: Y(top * m.reach),
            stroke: 'var(--ink)',
            'stroke-width': 1.5,
            'stroke-dasharray': '6 4',
          }),
        );
      },
      file: id + '-steps',
      height: 340,
    }),
  );
}

function widerPicture(x, id) {
  const v = x.wider;
  const nm = v.width.map(w => w / 10);
  return h(
    'div',
    chart({
      series: [
        { name: 'Model', x: nm, y: v.gap, color: 'var(--s1)' },
        v.measured && {
          name: 'Model, moved to the measured gap of the crystal',
          x: nm,
          y: v.measured,
          color: 'var(--s3)',
        },
        v.others.length && {
          name: 'Other dots, computed',
          x: v.others.map(o => o.width / 10),
          y: v.others.map(o => o.gap),
          points: true,
          line: false,
          color: 'var(--s2)',
        },
        { name: 'This dot', x: [v.own / 10], y: [x.gap], points: true, line: false, color: 'var(--ink)' },
      ],
      x: { label: 'Width of the dot (nm)', lim: [0, 10] },
      y: {
        label: 'Gap (eV)',
        lim: [0, 1.1 * Math.max(v.gap[0], ...(v.measured || []), ...v.others.map(o => o.gap))],
      },
      hlines: [{ y: x.crystal.gap, label: 'crystal', at: 'left' }],
      read: `A model, not a calculation of each width. An electron locked up in a dot has a momentum that depends on the width alone, and the bands of the crystal tell what this momentum costs. The dot of this run fixes the one unknown number: electrons reach ${fmt(v.spill, 2)} Å past the outer atoms.${v.measured ? ` Functionals like PBE give crystals a gap that is too small; the second line is moved up by that error, to the measured ${fmt(v.gap_exp, 3)} eV for the crystal.` : ''}`,
      file: id + '-wider',
      height: 340,
    }),
  );
}

function filmBands(x, id) {
  const b = x.bands;
  const reach = x.metal ? 1 : 0.8;
  const gap = b.soc ? x.gap : x.plain_gap;
  return bandChart({
    x: b.x,
    e: b.e,
    ticks: b.ticks,
    split: x.metal ? null : gap / 2,
    gap: x.metal ? 0 : gap,
    shade: x.metal ? [] : [{ y0: 0, y1: gap }],
    lim: [-reach, (x.metal ? 0 : gap) + reach],
    unit: FROM_FILLED,
    file: id + '-film',
    read: 'Bands of electrons that can move from dot to dot. Flat lines: every dot keeps its electrons to itself. The more a line bends, the faster an electron hops to the next dot.',
  });
}

export function dotView(d) {
  const x = d.extra.dots;
  const id = d.job.id;
  if (!x) return null;
  return h(
    'div.gap',
    x.bands ? filmBands(x, id) : levelLadder(x, id),
    h(
      'div.stack',
      x.bands && more('Levels', 'of a dot against the bands of the crystal', () => levelLadder(x, id)),
      x.traps.even < 0.99 &&
        more('States on the surface', 'which levels are traps', () => trapPicture(x, id)),
      x.light && more('Light', 'what one dot absorbs', () => lightPicture(x, id)),
      x.momentum &&
        more('Steps at finite momentum', 'what dark matter or a fast electron can do', () =>
          stepPicture(x, id),
        ),
      x.wider && more('Wider dots', 'a model that starts from this one', () => widerPicture(x, id)),
    ),
  );
}
