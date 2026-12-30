/* The bands of a crystal while it is squeezed and stretched: a slider over the pictures of the built-in engine. */
import { later } from './api.js';
import { bandChart, READ_BANDS } from './bands.js';
import { chart } from './charts.js';
import { clear, h } from './dom.js';
import { more } from './pieces.js';
import { fmt } from './text.js';

export function squeezeView(r, d) {
  const f = r.film;
  const x = d.extra.film;
  const percent = s => `${s > 0 ? '+' : s < 0 ? '−' : ''}${fmt(Math.abs(100 * s), 2)} %`;
  const now = f.s.reduce((m, s, i) => (Math.abs(s) < Math.abs(f.s[m]) ? i : m), 0);
  const picture = h('div');
  const line = h('p', { 'aria-live': 'polite' });
  const show = i => {
    const gap = f.gap[i];
    const open = gap > 1e-3;
    const direct = f.direct[i] - gap < 2e-3;
    clear(
      picture,
      bandChart({
        x: f.x,
        ticks: f.ticks,
        e: [f.bands[i]],
        ref: 0,
        gap: open ? gap : null,
        split: open ? gap / 2 : null,
        lines: [{ y: 0, label: '', dash: '3 4' }],
        shade: open ? [{ y0: 0, y1: gap, color: 'var(--ink)', opacity: 0.05 }] : [],
        lim: [-8, 8],
        read: READ_BANDS,
        file: `${d.job.id}-film-${i}`,
        height: 340,
      }),
    );
    clear(
      line,
      h('b', Math.abs(f.s[i]) < 1e-9 ? 'As it is' : percent(f.s[i])),
      open
        ? `: gap ${fmt(gap, 3)} eV, ${direct ? 'direct' : 'indirect'}`
        : `: no gap, the bands overlap by ${fmt(Math.max(0, -gap), 2)} eV`,
      x.pressure && Math.abs(f.s[i]) > 1e-9 && `. It takes about ${fmt(x.pressure[i], 2)} GPa`,
      '.',
    );
  };
  const move = later(show, 15);
  const slide = h('input', {
    type: 'range',
    min: 0,
    max: f.s.length - 1,
    step: 1,
    value: now,
    'aria-label': 'Change of length',
    style: { flex: 1 },
    oninput: e => move(+e.target.value),
  });
  show(now);
  const s = f.s.map(v => 100 * v);
  return h(
    'div.gap',
    h(
      'div.row',
      h('span.muted.small', `Squeezed ${percent(f.s[0])}`),
      slide,
      h('span.muted.small', `Stretched ${percent(f.s[f.s.length - 1])}`),
    ),
    line,
    picture,
    h(
      'div.stack',
      more('Gap against the change of length', '', () =>
        chart({
          series: [
            { name: 'Gap', x: s, y: f.gap, slot: 0 },
            { name: 'Smallest direct gap', x: s, y: f.direct, slot: 1 },
          ],
          x: { label: 'Change of length (%)' },
          y: { label: 'Energy (eV)', zero: true },
          vlines: x.events.map(e => ({ x: 100 * e.s, label: e.text })),
          read: 'The gap while the crystal is squeezed (left) and stretched (right). The smallest direct gap is what light needs. Where the two lines touch, the gap is direct.',
          file: d.job.id + '-film-gap',
          height: 280,
        }),
      ),
    ),
  );
}
