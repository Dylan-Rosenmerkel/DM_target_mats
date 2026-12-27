/* The chart of a band structure, the texts that explain it, and the labels of its axis. */
import { chart } from './charts.js';
import { fmt } from './text.js';

export const TICK = { G: 'Γ', GAMMA: 'Γ' };

/* two corners at one position, where the path jumps, share a label */
export function joined(L) {
  const ticks = [];
  for (const [x, t] of L) {
    const l = TICK[t] || String(t).replace('-', '−');
    const last = ticks[ticks.length - 1];
    if (last && Math.abs(last[0] - x) < 1e-6) last[1] = last[1] === l ? l : `${last[1]}|${l}`;
    else ticks.push([x, l]);
  }
  return ticks;
}

/* where the path jumps to another line two k-points share one position: lift the pen between them */
export function lifted(x, e) {
  const gaps = x.flatMap((v, i) => (i > 0 && v - x[i - 1] < 1e-9 ? [i] : []));
  if (!gaps.length) return { x, e };
  const none = e[0][0].map(() => null);
  const cut = (L, fill) => L.flatMap((v, i) => (gaps.includes(i) ? [fill(i), v] : [v]));
  return { x: cut(x, i => x[i]), e: e.map(s => cut(s, () => none)) };
}

export const READ_BANDS =
  'Each line is a band: the energies an electron can have at each momentum. The letters are corners and centres of the Brillouin zone. Blue bands are filled and orange ones empty where the page can tell them apart; the space between them is the gap. A steep band means a light, fast electron, a flat one a heavy, slow electron.';

export const READ_TWICE =
  'Each line is a band: the energies an electron can have at each momentum. The bands are drawn twice.';

/* band lines: {x, ticks, e[spin][k][band], ref, lim, unit, title, file, over: {name, x, e[k][band]}} */
export function bandChart(b) {
  /* a view of a small gap is drawn in meV */
  const milli = b.gap && b.gap < 0.01 && b.lim && b.lim[1] - b.lim[0] < 0.1 ? 1000 : 1;
  b = { ...b, ...lifted(b.x, b.e) };
  const ref = b.ref || 0;
  const name = b.names || (b.e.length > 1 ? ['Spin up', 'Spin down'] : [null]);
  const curves = b.e.map(e => e[0].map((_, n) => e.map(k => (k[n] == null ? null : milli * (k[n] - ref)))));
  /* with a known gap and one kind of electron, colour tells filled from empty bands */
  const split = b.split != null && !b.over && b.e.length === 1;
  const series = split
    ? [
        ['Filled', y => y <= milli * b.split, 'var(--filled)'],
        ['Empty', y => y > milli * b.split, 'var(--empty)'],
      ].map(([t, side, color]) => ({
        name: t,
        x: b.x,
        ys: curves[0].filter(c => side(Math.max(...c.filter(v => v != null)) - 1e-6)),
        color,
        width: 1.8,
      }))
    : curves.map((ys, s) => ({ name: name[s], x: b.x, ys, slot: s, width: 1.7 }));
  if (b.over)
    series.push({
      name: b.over.name,
      x: b.over.x,
      ys: b.over.e[0].map((_, n) => b.over.e.map(k => milli * (k[n] - ref))),
      slot: 1,
      width: 1.6,
      dash: '5 3',
    });
  /* the size of the gap is written where the empty bands leave room */
  const texts = [];
  if (b.gap) {
    const low = b.x.map((_, i) =>
      Math.min(...curves.flat().map(c => (c[i] != null && c[i] > milli * b.split ? c[i] : 1e9))),
    );
    const end = b.x[b.x.length - 1];
    const room = i => Math.min(...low.filter((_, k) => Math.abs(b.x[k] - b.x[i]) < 0.09 * end));
    const inside = b.x.map((_, i) => i).filter(i => b.x[i] > 0.1 * end && b.x[i] < 0.9 * end);
    const at = inside.reduce((m, i) => (m == null || room(i) > room(m) ? i : m), null);
    if (at != null)
      texts.push({ x: b.x[at], y: milli * b.shade[0].y1, dy: -7, text: `gap ${gapText(b.gap)}`, halo: true });
  }
  return chart({
    series,
    x: {
      label: 'Path through the Brillouin zone',
      ticks: joined(b.ticks),
      lim: [b.x[0], b.x[b.x.length - 1]],
    },
    y: {
      label: (b.unit || 'Energy (eV)').replace('(eV)', milli > 1 ? '(meV)' : '(eV)'),
      lim: b.lim && b.lim.map(y => milli * y),
    },
    hlines: (b.lines || []).map(l => ({ ...l, y: milli * l.y })),
    bands: (b.shade || []).map(s => ({ ...s, y0: milli * s.y0, y1: milli * s.y1 })),
    texts,
    title: b.title,
    read: b.read || READ_BANDS,
    file: b.file || 'bands',
    height: b.height || 380,
    tipx: () => '',
  });
}

const gapText = g => (g < 0.01 ? fmt(1000 * g, 4) + ' meV' : fmt(g, 4) + ' eV');

/* the most useful window around the gap */
export function bandWindow(r) {
  const g = r.gap_path || r.gap || {};
  return g.metal || g.vbm == null
    ? { ref: g.fermi || 0, lines: [{ y: 0, label: 'Fermi level' }] }
    : gapWindow(g, r.hamiltonian ? r.hamiltonian.zero : g.vbm);
}

export const gapWindow = (g, ref) => {
  const [y0, y1] = [g.vbm - ref, g.cbm - ref];
  return {
    ref,
    lines: [y0, y1].map(y => ({ y, label: '', dash: '3 4' })),
    gap: g.cbm - g.vbm,
    split: (y0 + y1) / 2,
    shade: [{ y0, y1, color: 'var(--ink)', opacity: 0.05 }],
  };
};
