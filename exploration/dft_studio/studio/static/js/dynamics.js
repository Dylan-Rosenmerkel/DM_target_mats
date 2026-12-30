/* Atoms in motion: the film of a molecular-dynamics run and the curves that follow from it. */
import { api } from './api.js';
import { wayView } from './barriers.js';
import { chart } from './charts.js';
import { errorBox } from './dialogs.js';
import { h } from './dom.js';
import { seg } from './fields.js';
import { more, table } from './pieces.js';
import { fmt } from './text.js';

/* The film comes in a request of its own, because it is large. */
function motionFilm(d) {
  const box = h('div');
  const load = async whole => {
    box.replaceChildren(h('p.muted.small', { style: { height: '430px' } }, 'Loading the film…'));
    try {
      const f = await api(`motion?id=${encodeURIComponent(d.job.id)}${whole ? '&whole=1' : ''}`);
      const [from, to] = [f.ps[0], f.ps[f.ps.length - 1]];
      const pick = seg(
        [
          [false, 'Last part, step by step'],
          [true, 'Whole run'],
        ],
        whole,
        load,
      );
      box.replaceChildren(
        wayView(f, {
          say: x => `${(from + x * (to - from)).toFixed(2)} ps`,
          seconds: 12,
          loop: true,
        }),
        h('div.row', { style: { marginTop: '8px' } }, pick),
      );
    } catch (e) {
      box.replaceChildren(errorBox(e));
    }
  };
  load(false);
  return box;
}

/* running mean of y over a span of x; the steps in x are even */
function smooth(x, y, span) {
  const n = Math.max(1, Math.round(span / 2 / (x[1] - x[0] || span)));
  return y.map((_, i) => {
    const part = y.slice(Math.max(0, i - n), i + n + 1);
    return part.reduce((a, v) => a + v, 0) / part.length;
  });
}

export function motionView(d) {
  const x = d.extra.dynamics;
  const { t, T, E, total } = x.series;
  const id = d.job.id;
  const lines = (curves, X, first = 0) =>
    Object.entries(curves).map(([name, y], i) => ({ name, x: X, y, slot: i + first }));
  const settled = [{ x: x.settle, label: 'averages start' }];
  const top = Object.keys(x.g).length === 1;
  return h(
    'div.gap',
    motionFilm(d),
    chart({
      series: [
        { name: 'Every step', x: t, y: T, slot: 0, width: 1, opacity: 0.45 },
        { name: 'Average over 0.2 ps', x: t, y: smooth(t, T, 0.2), color: 'var(--ink)', width: 2.4 },
        {
          name: `Wanted: ${fmt(x.target)} K`,
          x: [t[0], t[t.length - 1]],
          y: [x.target, x.target],
          color: 'var(--s2)',
          width: 1.6,
          dash: '5 4',
        },
      ],
      x: { label: 'Time (ps)' },
      y: { label: 'Temperature (K)' },
      vlines: settled,
      read: 'The temperature comes from the speeds of the atoms. In a small cell it swings a lot, and that is normal. The thick line should stay near the dashed one.',
      file: id + '-temperature',
      height: 240,
    }),
    h(
      'div.stack',
      more('Vibrations at this temperature', 'which energies the motion holds', () => [
        chart({
          series: [{ name: 'All atoms', x: x.w, y: x.dos, slot: 0 }, ...lines(x.parts, x.w, 1)],
          x: { label: 'Energy (meV)' },
          y: { label: 'States per meV and atom', lim: [0, null] },
          read: 'Which energies the atoms vibrate with, taken from their speeds. Compare with the phonons at rest: what has moved down has become softer with heat, what is broad lives for a short time only.',
          file: id + '-vibrations',
        }),
      ]),
      x.state !== 'molecule' &&
        more('Distances between neighbours', 'sharp peaks in a crystal, waves in a liquid', () => [
          chart({
            series: top ? [{ x: x.r, y: Object.values(x.g)[0], slot: 0 }] : lines(x.g, x.r),
            x: { label: 'Distance (Å)' },
            y: { label: 'Density of neighbours', lim: [0, null] },
            read: 'How often two atoms are found at a given distance, compared with a random gas. Sharp peaks with nothing between them mean a crystal. Waves that die out mean a liquid.',
            file: id + '-distances',
          }),
          table(['Neighbours', 'Usual distance (Å)', 'How many'], x.near),
        ]),
      x.state !== 'molecule' &&
        more('How far the atoms get', 'flat: they stay; rising: they wander', () => [
          chart({
            series: lines(x.spread, x.time),
            x: { label: 'Waiting time (ps)' },
            y: { label: 'Mean square distance (Å²)', lim: [0, null] },
            read: 'How far an atom has moved after a waiting time, squared. A line that stays flat means that the atoms swing about their places. A line that keeps rising means that they wander.',
            file: id + '-spreading',
          }),
        ]),
      more('Energy', '', () =>
        chart({
          series: [
            { name: 'Potential energy', x: t, y: E, slot: 0 },
            { name: 'With the energy of the motion', x: t, y: total, slot: 1 },
          ],
          x: { label: 'Time (ps)' },
          y: { label: 'Energy above the start (eV)' },
          vlines: settled,
          read: 'The energy stored in the bonds, and the same with the energy of the motion added. After the start both should swing about a steady value.',
          file: id + '-energy',
        }),
      ),
      d.results.md.learned && learnedView(d),
    ),
  );
}

/* how the learned forces came about, and what DFT said about them at the end */
function learnedView(d) {
  const m = d.results.md;
  const [asked, check] = [m.log || [], m.confirmed || []];
  return more('Learned forces', `DFT for ${m.calls} of ${m.done} steps`, () => [
    h(
      'p',
      `The run asked DFT whenever the atoms did something new, and learned from every answer. It now rests on ${m.references} remembered surroundings of atoms. `,
      check.length
        ? `At the end DFT computed ${check.length} arrangements that the learned forces had never been compared with.`
        : '',
    ),
    asked.length > 1 &&
      chart({
        series: [
          {
            name: 'Error of the learned forces',
            x: asked.map(q => (q[0] * m.step_fs) / 1000),
            y: asked.map(q => q[2]),
            slot: 0,
            points: true,
            line: true,
          },
          {
            name: 'Check at the end',
            x: check.map(q => q[0]),
            y: check.map(q => q[2]),
            slot: 1,
            points: true,
          },
        ].filter(q => q.x.length),
        x: { label: 'Time in the run (ps)' },
        y: { label: 'Error of a force (eV/Å)', log: true },
        read: 'Each dot is a moment when the run asked DFT, and how far off the learned forces were. The line should fall quickly and stay low. The orange dots are checks made after the run.',
        file: d.job.id + '-learning',
        height: 240,
      }),
    check.length > 0 &&
      table(
        [
          'Time (ps)',
          'Error of the energy (meV/atom)',
          'Error of the forces (eV/Å)',
          'Size of the forces (eV/Å)',
        ],
        check.map(q => [q[0].toFixed(2), fmt(1000 * q[1], 2), q[2].toFixed(4), q[3].toFixed(3)]),
      ),
    h('p.muted.small', 'The learned forces are in learned_forces.npz, under Files.'),
  ]);
}
