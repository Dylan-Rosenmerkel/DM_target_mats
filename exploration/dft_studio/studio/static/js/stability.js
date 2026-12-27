/* Phase diagrams of the goal "Is it stable?": the convex hull of a binary, the triangle of a ternary, the ranking of the forms of an element. */
import { chart, howToRead } from './charts.js';
import { clear, h } from './dom.js';
import { fmt, lowered } from './text.js';

/* 'SrTi2O5' with the numbers lowered, as <text> of an SVG */
function formulaText(at, text, extra = {}) {
  const e = h('text', { 'font-size': 13, fill: 'var(--ink)', ...at, ...extra });
  let low = false;
  for (const part of text.split(/(\d+)/).filter(Boolean)) {
    const digit = /\d/.test(part);
    const t = h('tspan', { dy: digit ? 4 : low ? -4 : 0, 'font-size': digit ? 10 : null });
    t.textContent = part;
    e.append(t);
    low = digit;
  }
  return e;
}

/* what a phase is to the reader: this material, stable, or not */
const phaseKind = (p, i) => (i === 0 ? 'mine' : p.above == null || p.above < 1e-6 ? 'on' : 'off');
const PHASE = { mine: 'This material', on: 'Stable', off: 'Not stable' };
const share = (p, e) => (p.n[e] || 0) / Object.values(p.n).reduce((a, b) => a + b, 0);
const lineOf = p =>
  `${p.role === 'material' ? p.text : p.name}: ${
    p.role === 'element' ? 'reference' : `formation energy ${fmt(p.formation, 3)} eV/atom`
  }${p.above == null || p.role === 'element' ? '' : `, ${fmt(1000 * p.above, 3)} meV/atom above its best mixture`}`;

/* two elements: formation energy against composition, with the lower envelope */
function hullPlot(x, id) {
  const [a, b] = x.elements;
  const at = p => share(p, b);
  const of = kind => x.phases.filter((p, i) => phaseKind(p, i) === kind);
  const dots = (kind, color, r) => ({
    name: PHASE[kind],
    x: of(kind).map(at),
    y: of(kind).map(p => p.formation),
    points: true,
    color,
    r,
  });
  const edge = { x: [], y: [], color: 'var(--ink3)', width: 1.4 };
  for (const [i, j] of x.ties) {
    edge.x.push(at(x.phases[i]), at(x.phases[j]), at(x.phases[j]));
    edge.y.push(x.phases[i].formation, x.phases[j].formation, null);
  }
  /* one label for each composition, at its lowest form */
  const lowest = {};
  for (const p of x.phases) if (!lowest[p.text] || p.formation < lowest[p.text].formation) lowest[p.text] = p;
  const deep = Math.min(...x.phases.map(p => p.formation));
  return chart({
    series: [
      edge,
      dots('off', 'var(--line2)', 4.6),
      dots('on', 'var(--ink)', 4.6),
      dots('mine', 'var(--accent)', 6.5),
    ].filter(s => s.x.length),
    x: {
      lim: [-0.02, 1.02],
      ticks: [
        [0, a],
        [0.25, '25 %'],
        [0.5, '50 %'],
        [0.75, '75 %'],
        [1, b],
      ],
      label: `Share of ${b} atoms`,
    },
    y: { label: 'Formation energy (eV/atom)', lim: [Math.min(1.16 * deep, -0.02), null] },
    texts: Object.values(lowest)
      .filter(p => Object.keys(p.n).length > 1)
      .map(p => ({ x: at(p), y: p.formation, dy: 21, text: subscripts(p.text), halo: true })),
    fmtx: v => `${fmt(100 * v, 3)} % ${b}`,
    margin: { l: 62, r: 22, t: 14, b: 44 },
    read: 'Each dot is a compound, placed by its share of the second element. The lower it lies, the more energy it gains from forming. Compounds on the line are stable; those above it can gain energy by falling apart into the ones on the line next to them.',
    file: id + '-hull',
    height: 340,
  });
}
/* lowers the numbers inside formulas, not those that count molecules: '1/2 O2' -> '1/2 O₂' */
export const subscripts = t => t.replace(/([A-Za-z)])(\d+)/g, (_, a, n) => a + lowered(n));

/* three elements: compositions in a triangle; lines join phases that can exist side by side */
function hullTriangle(x) {
  const W = 480;
  const H = 440;
  const [top, left, right] = [
    [W / 2, 34],
    [40, H - 48],
    [W - 40, H - 48],
  ];
  const [a, b, c] = x.elements;
  const at = p => [0, 1].map(k => share(p, a) * top[k] + share(p, b) * left[k] + share(p, c) * right[k]);
  const tip = h('div.tip', { hidden: true });
  const g = h('svg', { viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': 'Phase diagram' });
  const line = (p, q, extra) => h('line', { x1: p[0], y1: p[1], x2: q[0], y2: q[1], ...extra });
  for (const [p, q] of [
    [top, left],
    [left, right],
    [right, top],
  ])
    g.append(line(p, q, { stroke: 'var(--line2)', 'stroke-width': 1 }));
  for (const [i, j] of x.ties)
    g.append(line(at(x.phases[i]), at(x.phases[j]), { stroke: 'var(--ink3)', 'stroke-width': 1.4 }));
  const box = h('div.triangle');
  const shown = new Set();
  /* stable phases last, so that they lie on top; the material above all */
  const order = x.phases.map((p, i) => [p, i, phaseKind(p, i)]);
  const rank = { off: 0, on: 1, mine: 2 };
  order.sort((p, q) => rank[p[2]] - rank[q[2]]);
  for (const [p, , kind] of order) {
    const [px, py] = at(p);
    const color = { mine: 'var(--accent)', on: 'var(--ink)', off: 'var(--line2)' }[kind];
    g.append(
      h('circle', {
        cx: px,
        cy: py,
        r: kind === 'mine' ? 7 : 5,
        fill: color,
        stroke: 'var(--surface)',
        'stroke-width': 2,
      }),
    );
  }
  for (const [p, , kind] of [...order].reverse()) {
    const [px, py] = at(p);
    if (!shown.has(p.text)) {
      shown.add(p.text);
      const up = py < 60 && Object.keys(p.n).length === 1;
      const side = px < W / 2 - 60 ? 'start' : px > W / 2 + 60 ? 'end' : 'middle';
      g.append(
        formulaText({ x: px, y: up ? py - 13 : py + 24 }, p.text, {
          'text-anchor': Object.keys(p.n).length === 1 ? 'middle' : side,
          'font-weight': kind === 'mine' ? 600 : 400,
          stroke: 'var(--surface)',
          'stroke-width': 4,
          'stroke-linejoin': 'round',
          'paint-order': 'stroke',
        }),
      );
    }
  }
  /* what lies here: every phase of this composition */
  for (const [p] of order) {
    const [px, py] = at(p);
    const same = x.phases.filter(q => q.text === p.text);
    g.append(
      h('circle', {
        cx: px,
        cy: py,
        r: 15,
        fill: 'transparent',
        onpointerenter: () => {
          clear(
            tip,
            same.map(q => h('div', lineOf(q))),
          );
          tip.hidden = false;
          const r = g.getBoundingClientRect();
          const o = box.getBoundingClientRect();
          const s = r.width / W;
          tip.style.left = `${Math.min(o.width - tip.offsetWidth, Math.max(0, r.left - o.left + px * s - tip.offsetWidth / 2))}px`;
          tip.style.top = `${r.top - o.top + py * s + 16}px`;
        },
        onpointerleave: () => (tip.hidden = true),
      }),
    );
  }
  box.append(
    h(
      'div.chart',
      h(
        'div.leg',
        ['mine', 'on', 'off']
          .filter(k => order.some(o => o[2] === k))
          .map(k =>
            h(
              'span',
              h('i.sq', {
                style: { background: { mine: 'var(--accent)', on: 'var(--ink)', off: 'var(--line2)' }[k] },
              }),
              PHASE[k],
            ),
          ),
      ),
      g,
      howToRead(
        `Each corner is a pure element, and each dot a compound: the closer to a corner, the more of that element it holds. Dots at the corners of the small triangles are stable. A crystal of any other composition gains energy by falling apart into the three stable phases at the corners of the triangle around it.`,
      ),
    ),
    tip,
  );
  return box;
}

/* bars: how far each lies above the lowest */
function rankBars(L) {
  const most = Math.max(1e-9, ...L.map(q => q[1]));
  return h(
    'div.ranks',
    L.map(([name, v, mine]) =>
      h(
        'div',
        { class: mine ? 'on' : null },
        h('span', name),
        h('b', v > 1e-6 ? `+${fmt(v, 3)} meV/atom` : 'lowest'),
        h('i', { style: { width: `${(100 * Math.max(0, v)) / most}%` } }),
      ),
    ),
  );
}

/* the cheapest reaction that takes the material apart, and its price */
function wayApart(x) {
  const me = x.phases[0];
  if (!x.reaction) return null;
  const price = `${fmt(Math.abs(1000 * me.above), 3)} meV per atom`;
  if (x.rival)
    return h(
      'p',
      me.above > 0
        ? `${x.rival}, another form of the same compound, lies ${price} lower.`
        : `The next form of the same compound, ${x.rival}, lies ${price} higher.`,
    );
  const way = h('b', subscripts(x.reaction));
  return me.above > 0
    ? h('p', 'It gains ', price, ' by falling apart: ', way)
    : h('p', 'The cheapest way to break it apart costs ', price, ': ', way);
}

export function stabilityView(x, id) {
  const n = x.elements.length;
  if (n === 1) {
    const low = Math.min(...x.phases.map(p => p.formation));
    const L = x.phases.map((p, i) => [i ? p.name : 'This material', 1000 * (p.formation - low), !i]);
    return h('div', h('h3', 'Forms of this element'), rankBars(L.sort((a, b) => a[1] - b[1])));
  }
  if (n === 2)
    return h(
      'div',
      hullPlot(x, id),
      wayApart(x),
      h(
        'p.muted.small',
        'The line joins the stable phases. A dot above the line gains energy by turning into its two neighbours on the line.',
      ),
    );
  if (n === 3)
    return h(
      'div',
      hullTriangle(x),
      wayApart(x),
      h(
        'p.muted.small',
        'Each dot is a composition; closer to a corner means more of that element. Lines join phases that can exist side by side. Point at a dot for its energies.',
      ),
    );
  return wayApart(x);
}
