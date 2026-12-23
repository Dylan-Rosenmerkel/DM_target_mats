/* Atoms in motion: the film of a molecular-dynamics run and the curves that follow from it. */
'use strict';

/* The film comes in a request of its own, because it is large. */
function motionFilm(d) {
  const box = h('div');
  const load = async whole => {
    box.replaceChildren(h('p.muted.small', { style: { height: '430px' } }, 'Loading the film…'));
    try {
      const f = await api(`motion?id=${d.job.id}${whole ? '&whole=1' : ''}`);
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

function motionView(d) {
  const x = d.extra.dynamics;
  const { t, T, E, total } = x.series;
  const id = d.job.id;
  const lines = (table, X, first = 0) =>
    Object.entries(table).map(([name, y], i) => ({ name, x: X, y, slot: i + first }));
  const settled = [{ x: x.settle, label: 'averages start' }];
  const top = Object.keys(x.g).length === 1;
  return h(
    'div.gap',
    motionFilm(d),
    chart({
      series: [{ x: t, y: T, slot: 0 }],
      x: { label: 'Time (ps)' },
      y: { label: 'Temperature (K)' },
      vlines: settled,
      hlines: [{ y: x.target, label: `${fmt(x.target)} K` }],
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
          file: id + '-vibrations',
        }),
        h(
          'p.muted.small',
          'From the speeds of the atoms. Compare with the phonons at rest: what moves down has become softer with heat, what gets broad lives for a short time.',
        ),
      ]),
      x.state !== 'molecule' &&
        more('Distances between neighbours', 'sharp peaks in a crystal, waves in a liquid', () => [
          chart({
            series: top ? [{ x: x.r, y: Object.values(x.g)[0], slot: 0 }] : lines(x.g, x.r),
            x: { label: 'Distance (Å)' },
            y: { label: 'Density of neighbours', lim: [0, null] },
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
            file: id + '-spreading',
          }),
        ]),
      more('Energy', '', () =>
        chart({
          series: [
            { name: 'Of position', x: t, y: E, slot: 0 },
            { name: 'Together with the motion', x: t, y: total, slot: 1 },
          ],
          x: { label: 'Time (ps)' },
          y: { label: 'Energy above the start (eV)' },
          vlines: settled,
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
