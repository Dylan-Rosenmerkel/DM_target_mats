/* A run while it goes on: progress, energies and forces step by step, the crystal as it moves. */
import { api } from './api.js';
import { chart } from './charts.js';
import { remoteFacts } from './clusters.js';
import { clear, h } from './dom.js';
import { items } from './pieces.js';
import { progressBar } from './status.js';
import { ang, dur, fmt } from './text.js';
import { viewer } from './viewer.js';

/* relaxations: the forces and the energy step by step, and the atoms of one step */
const READ_STEPS = {
  forces:
    'The largest force on any atom, after each step. The run is done when it falls below the dashed line.',
  pressure:
    'The pressure the crystal exerts on its cell, after each step. At zero the cell has the size it takes by itself.',
  energy: 'The energy after each step, compared with the end. It should fall and level off.',
};

export function relaxCharts({ frames: F, target, cell }, id) {
  if (F.length < 2) return [h('div.msg', 'The structure was at rest from the start: nothing had to move.')];
  const last = F[F.length - 1];
  const steps = (y, name, more) =>
    chart({
      series: [{ x: F.map((_, i) => i + 1), y: F.map(y), points: true, line: true }],
      x: { label: 'Step', whole: true },
      read: READ_STEPS[name],
      file: `${id}-${name}`,
      height: 200,
      ...more,
    });
  const still = F.every(f => f.fmax != null && f.fmax < 1e-5);
  const climbs = F.some((f, i) => i && f.e > F[i - 1].e + 5e-4);
  return [
    still
      ? h('p.muted.small', 'The forces on the atoms are zero by symmetry. Only the cell is adjusted.')
      : steps(f => f.fmax, 'forces', {
          y: { label: 'Largest force (eV/Å)', log: true },
          hlines: target ? [{ y: target, label: 'target', at: 'left', fit: true }] : [],
        }),
    cell &&
      last.pressure_GPa != null &&
      steps(f => f.pressure_GPa, 'pressure', {
        y: { label: 'Pressure in the cell (GPa)' },
        hlines: [{ y: 0, label: 'at rest', at: 'left', fit: true }],
      }),
    steps(f => 1000 * (f.e - last.e), 'energy', { y: { label: 'Energy above the end (meV)' } }),
    cell &&
      climbs &&
      h(
        'p.muted.small',
        'The energy may rise by some meV on the way. A cell that changes its size gains or loses plane waves, and the energy jumps with them. The forces and the pressure decide when the crystal is at rest.',
      ),
  ];
}

export const frameView = async ({ frames, symbols }, i) =>
  (
    await api('structure', {
      structure: { cell: frames[i].cell, atoms: frames[i].pos.map((p, k) => [symbols[k], ...p]) },
    })
  ).view;

/* the numbers of a running calculation: change at every look */
function liveFacts(d) {
  const { state: s, progress: p, job } = d;
  const relax = d.results.relax;
  const now = relax && relax.frames[relax.frames.length - 1];
  const guess = p.expected && `${dur(p.expected[0])} to ${dur(p.expected[1])}`;
  const all =
    guess &&
    (p.elapsed_s > p.expected[1]
      ? { label: 'Time left', value: 'Unknown', note: `Longer than the first guess of ${guess}.` }
      : { label: 'Expected in all', value: guess, note: 'A rough guess from the size of the problem.' });
  if (s.status === 'queued' && s.remote)
    return [
      h('h2', s.remote.job ? 'Waiting in the queue' : `Sending it to ${s.remote.cluster}`),
      remoteFacts(d),
      all && items([all]),
    ];
  if (s.status === 'queued')
    return [
      h('h2', 'Waiting for its turn'),
      h(
        'p.muted',
        job.after
          ? 'It starts when the relaxation before it has finished.'
          : 'Studio runs a few calculations at a time (Settings). This one starts as soon as there is room.',
      ),
      all && items([all]),
    ];
  const [part, parts] = p.part || [];
  return [
    h('h2', now ? 'Moving the atoms' : ang(p.label || 'Running')),
    progressBar(p.fraction),
    items(
      [
        now && now.fmax != null
          ? {
              label: 'Largest force now',
              value: now.fmax,
              unit: 'eV/Å',
              note: relax.target
                ? `Step ${relax.frames.length}. It stops below ${fmt(relax.target, 3)}.`
                : `Step ${relax.frames.length}.`,
            }
          : p.fraction
            ? { label: 'Done', value: Math.round(100 * p.fraction), unit: '%' }
            : null,
        { label: 'Running for', value: dur(p.elapsed_s || 0) },
        p.eta_s != null ? { label: 'Time left', value: 'about ' + dur(p.eta_s) } : all,
        parts > 1 && { label: 'Part', value: `${part} of ${parts}` },
      ].filter(Boolean),
    ),
    remoteFacts(d),
    p.warnings.map(w => h('div.msg.warn', w)),
  ];
}

/* the charts of a running calculation: change when the program has written something new */
function liveCharts(d) {
  const { progress: p, job } = d;
  const relax = d.results.relax;
  const C = (p.scf || []).slice(-3);
  const last = C[C.length - 1];
  return [
    relax && relax.frames.length > 1 && h('div.grid.g2', relaxCharts(relax, job.id)),
    last &&
      last.iters.filter(i => i[3] != null).length > 1 &&
      h(
        'div',
        h('h3', p.ncycles > 1 ? `Electrons, round ${p.ncycles}` : 'Electrons'),
        chart({
          series: C.map(c => ({
            name: C.length === 1 ? '' : c === last ? 'This round' : `Round ${c.n}`,
            x: c.iters.map(q => q[0]),
            y: c.iters.map(q => q[3]),
            points: c === last,
            line: true,
            width: c === last ? 2 : 1.5,
            color: c === last ? 'var(--ink)' : c.n % 2 ? 'var(--ink3)' : 'var(--line2)',
          })),
          x: { label: 'Iteration', whole: true },
          y: { label: 'Remaining error (power of ten)' },
          hlines: last.target != null ? [{ y: last.target, label: 'goal', fit: true }] : [],
          height: 230,
          read: 'The electrons and the potential they create are adjusted to each other until nothing changes. A steady fall is healthy. Flat or zigzag means trouble.',
          file: job.id + '-convergence',
        }),
      ),
  ];
}

/* .el: the panel; .crystal: the atoms where they are now; look(d): bring both up to date */
export class Live {
  constructor() {
    this.facts = h('div.gap.lead');
    this.charts = h('div.gap');
    this.el = h('div.card.gap', this.facts, this.charts);
    this.view = viewer(null, { bare: true, height: 250 });
    this.crystal = this.view.el;
  }

  look(d) {
    clear(this.facts, liveFacts(d));
    const relax = d.results.relax;
    const steps = relax ? relax.frames.length : 0;
    const key = JSON.stringify([d.progress.scf, steps]);
    if (key !== this.key) {
      this.key = key;
      clear(this.charts, liveCharts(d));
    }
    if (steps !== this.steps) {
      const first = this.steps == null;
      this.steps = steps;
      const put = v => {
        this.view.set(v, !first);
        this.view.spin = !matchMedia('(prefers-reduced-motion: reduce)').matches;
        this.view.loop();
      };
      if (steps) frameView(relax, steps - 1).then(put, () => put(d.view));
      else put(d.view);
    }
  }
}
