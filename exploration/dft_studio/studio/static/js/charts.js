/* One line and scatter chart for every page: crosshair, legend that switches series, drag to zoom, table view, CSV, SVG and PNG. o.read says in a
   few plain words what is drawn and what to look for; every chart has it, closed at first. bars: a few named numbers side by side. */
import { shadeOf } from './colors.js';
import { dialog, guard, save } from './dialogs.js';
import { clear, h } from './dom.js';
import { csvLine, drawn, label, svgText } from './figure.js';
import { table } from './pieces.js';
import { S } from './state.js';
import { fmt, sup } from './text.js';
import { alike, logTicks, niceTicks, tickDigits } from './ticks.js';

export const slot = i => `var(--s${(i % 8) + 1})`;
export const howToRead = text => text && h('details.read', h('summary', 'How to read this'), h('p', text));

/* the smallest and the largest number that it has seen */
class Span {
  low = Infinity;
  high = -Infinity;
  see(v) {
    if (v == null || !isFinite(v)) return;
    if (v < this.low) this.low = v;
    if (v > this.high) this.high = v;
  }
}

/* two curves of the same shape hide each other: the later one is dashed, so that both colours are seen */
function dashHidden(series, y) {
  const plain = series.filter(s => s.y && !s.points && !s.dash && !s.area && s.on);
  if (plain.length > 3) return;
  plain.forEach((s, i) => {
    for (const t of plain.slice(0, i)) {
      if (s.x.length !== t.x.length || s.x.some((v, k) => v !== t.x[k])) continue;
      const span = new Span();
      [...s.y, ...t.y].forEach(v => span.see(y(v)));
      const near = 0.015 * (span.high - span.low);
      const same = s.y.filter((v, k) => v === t.y[k] || Math.abs(y(v) - y(t.y[k])) <= near).length;
      if (same > 0.88 * s.y.length) s.dash = '7 5';
    }
  });
}

const MARGIN = { l: 62, r: 14, t: 10, b: 44 };
/* a label that may lie on top of curves gets a halo in the background colour */
const HALO = {
  stroke: 'var(--surface)',
  'stroke-width': 4,
  'stroke-linejoin': 'round',
  'paint-order': 'stroke',
};
/* a tick of a logarithmic axis, given as a power of ten */
function powerOfTen(v) {
  if (Math.abs(v - Math.round(v)) > 1e-6) return fmt(10 ** v, 2);
  const k = Math.round(v);
  return k >= -2 && k <= 3 ? String(+(10 ** k).toPrecision(3)) : '10' + sup(k);
}

class Chart {
  constructor(o) {
    this.o = o;
    this.X = o.x || {};
    this.Y = o.y || {};
    this.series = o.series
      .filter(s => s && s.x && s.x.length)
      .map((s, i) => ({ ...s, color: s.color || slot(s.slot ?? i), on: !s.hidden, Y: s.ys || [s.y] }));
    /* the place of a value on its axis, before the size of the drawing is known */
    this.lx = this.X.log ? Math.log10 : v => v;
    this.ly = this.Y.log ? Math.log10 : v => v;
    dashHidden(this.series, this.ly);
    this.height = o.height || 270;
    this.width = 0;
    this.zoom = null; // the stretch of x that was chosen with the mouse
    this.digits = { x: 4, y: 4 }; // follow the zoom
    this.id = 'c' + Math.random().toString(36).slice(2, 8);
    this.svg = null;
    this.tip = h('div.tip', { hidden: true });
    this.wrap = h('div', { style: { position: 'relative' } }, this.tip);
    this.box = h(
      'div.chart',
      o.title && h('div.ct', o.title),
      this.legend(),
      this.tools(),
      this.wrap,
      howToRead(o.read),
    );
    this.followSize();
  }

  /* ---- around the drawing */
  legend() {
    const named = this.series.filter(s => s.name);
    if (named.length < 2 && !this.o.legend) return null;
    const line = s => ({ borderColor: s.color, borderTopStyle: s.dash ? 'dashed' : 'solid' });
    const dot = s => (s.ring ? { boxShadow: `inset 0 0 0 2px ${s.color}` } : { background: s.color });
    const entry = s => {
      const marker = s.points && !s.line;
      const b = h(
        'button',
        {
          type: 'button',
          'aria-pressed': String(s.on),
          title: 'Show or hide',
          onclick: () => {
            s.on = !s.on;
            b.setAttribute('aria-pressed', String(s.on));
            this.draw();
          },
        },
        h(marker ? 'i.sq' : 'i', { style: marker ? dot(s) : line(s) }),
        s.name,
      );
      return b;
    };
    return h('div.leg', named.map(entry));
  }
  tools() {
    const file = this.o.file || 'chart';
    const keep = (title, name, act) => h('button', { title, onclick: act }, name);
    return h(
      'div.tools',
      keep('Numbers as a table', 'Table', () => this.showTable()),
      keep('Download the numbers', 'CSV', () => save(file + '.csv', this.csv(), 'text/csv')),
      keep('Download as vector image', 'SVG', () => save(file + '.svg', this.text(), 'image/svg+xml')),
      keep(
        'Download as picture',
        'PNG',
        guard(() => this.png(file + '.png')),
      ),
    );
  }
  followSize() {
    const watch = new ResizeObserver(() => {
      const now = this.wrap.clientWidth;
      if (now && Math.abs(now - this.width) > 1) this.draw();
    });
    watch.observe(this.wrap);
    S.cleanup.push(() => watch.disconnect());
    requestAnimationFrame(() => this.svg || this.draw());
  }

  /* ---- sizes */
  shown() {
    return this.series.filter(s => s.on);
  }
  /* the ends of both axes: [x0, x1, y0, y1] */
  limits() {
    const on = this.shown();
    const L = on.length ? on : this.series; // with every curve switched off the axes stay
    const x = this.limitsX(L);
    const y = this.limitsY(L, x);
    return [...this.withRoom(L, x), ...y];
  }
  limitsX(L) {
    if (this.zoom) return this.zoom;
    const span = new Span();
    for (const s of L) for (const v of s.x) span.see(this.lx(v));
    const [low, high] = this.X.lim || [];
    return [low == null ? span.low : this.lx(low), high == null ? span.high : this.lx(high)];
  }
  /* of the points between the ends of the other axis */
  limitsY(L, [x0, x1]) {
    const { o, Y, ly } = this;
    const span = new Span();
    for (const s of L)
      for (const y of s.Y)
        for (let i = 0; i < y.length; i++) {
          const q = this.lx(s.x[i]);
          if (y[i] != null && q >= x0 && q <= x1) span.see(ly(y[i]));
        }
    for (const l of o.hlines || []) if (l.fit) span.see(ly(l.y));
    let [y0, y1] = isFinite(span.low) ? [span.low, span.high] : [0, 1];
    const most = Y.span || 60;
    if (Y.log && y1 - y0 > most) {
      /* keep the end that matters: the top, or the bottom for limits */
      if (Y.low) y1 = y0 + Y.span;
      else y0 = y1 - most;
    }
    /* a curve that is flat but for rounding is drawn flat */
    if (y1 - y0 <= (Y.log ? 1e-6 : 1e-9 * Math.max(Math.abs(y0), Math.abs(y1)))) y0 = y1;
    const room = (y1 - y0 || Math.abs(y1) * 0.1 || 1) * 0.06;
    y0 = Y.zero && y0 >= 0 && !Y.log ? 0 : y0 - room;
    y1 += (o.vlines || []).some(l => l.label) ? 2.4 * room : room; // names of lines stand above the curves
    const [low, high] = Y.lim || [];
    return [low == null ? y0 : ly(low), high == null ? y1 : ly(high)];
  }
  /* a single x gets an axis, and the first and the last marker some room */
  withRoom(L, [x0, x1]) {
    const { X } = this;
    if (alike(x0, x1)) return [x0 - 0.5, x1 + 0.5];
    if (this.zoom || X.lim || (X.ticks && !X.plain) || !L.some(s => s.points)) return [x0, x1];
    const d = 0.015 * (x1 - x0);
    return [x0 - d, x1 + d];
  }
  /* the frame, and where values lie in it: sx and sy */
  measure() {
    const { o, X, Y, lx, ly } = this;
    this.width = this.wrap.clientWidth || 600;
    this.range = this.limits();
    const [x0, x1, y0, y1] = this.range;
    const m = { ...MARGIN, ...(o.margin || {}) };
    if (!Y.label && !o.margin) m.l = 50;
    if (!X.label) m.b = 27;
    const w = this.width - m.l - m.r;
    const hh = this.height - m.t - m.b;
    this.sx = v => m.l + ((lx(v) - x0) / (x1 - x0)) * w;
    this.sy = v => m.t + hh - ((ly(v) - y0) / (y1 - y0)) * hh;
    this.frame = { left: m.l, top: m.t, w, h: hh, right: m.l + w, floor: m.t + hh };
  }

  /* ---- the drawing */
  draw() {
    this.measure();
    const { o, X, Y, width, height, frame } = this;
    const svg = h('svg', {
      viewBox: `0 0 ${width} ${height}`,
      height,
      role: 'img',
      'aria-label':
        (o.title || o.label || 'Chart') + (Y.label ? `: ${Y.label} against ${X.label || 'x'}` : ''),
    });
    const inside = {
      x: frame.left,
      y: frame.top - 1,
      width: Math.max(0, frame.w),
      height: Math.max(0, frame.h + 2),
    };
    svg.append(h('defs', h('clipPath', { id: this.id }, h('rect', inside))));
    for (const b of o.bands || []) this.drawBand(svg, b);
    this.drawScaleY(svg);
    if (X.ticks) this.drawNamedPlaces(svg);
    else this.drawScaleX(svg);
    svg.append(this.line(frame.left, frame.floor, frame.right, frame.floor, { stroke: 'var(--axis)' }));
    if (X.label) svg.append(label(frame.left + frame.w / 2, height - 4, X.label));
    if (Y.label)
      svg.append(label(0, 0, Y.label, { transform: `translate(12 ${frame.top + frame.h / 2}) rotate(-90)` }));
    const clipped = this.clipped();
    const marks = h('g'); // whole markers, also those that sit on an axis
    svg.append(clipped, marks);
    for (const l of o.hlines || []) this.drawLevel(svg, clipped, l);
    for (const l of o.vlines || []) this.drawPlace(svg, clipped, l);
    for (const s of this.shown()) {
      if (!s.points || s.line) this.drawCurve(clipped, s);
      if (s.points) this.drawMarkers(marks, s);
      if (s.label) {
        const i = s.Y[0].length - 1;
        const [x, y] = [this.sx(s.x[i]) - 4, this.sy(s.Y[0][i]) - 7];
        svg.append(label(x, y, s.label, { 'text-anchor': 'end' }));
      }
    }
    for (const t of o.texts || [])
      svg.append(
        label(this.sx(t.x), this.sy(t.y) + (t.dy || 0), t.text, {
          'text-anchor': t.anchor || 'middle',
          ...(t.halo ? HALO : {}),
        }),
      );
    new Pointer(this, svg);
    if (this.svg) this.svg.replaceWith(svg);
    else this.wrap.prepend(svg);
    this.svg = svg;
  }
  line(x1, y1, x2, y2, look) {
    return h('line', { x1, x2, y1, y2, ...look });
  }
  clipped(...kids) {
    return h('g', { 'clip-path': `url(#${this.id})` }, ...kids);
  }
  /* a tinted stretch of either axis, or of both */
  drawBand(svg, b) {
    const { left, top, w, h: hh } = this.frame;
    const { sx, sy } = this;
    const upright = b.x0 != null;
    const stretch =
      b.y1 == null ? { y: top, height: hh } : { y: sy(b.y1), height: Math.max(0, sy(b.y0) - sy(b.y1)) };
    const a = upright
      ? { x: sx(b.x0), width: Math.max(0, sx(b.x1) - sx(b.x0)), ...stretch }
      : { x: left, width: w, ...stretch };
    svg.append(
      this.clipped(h('rect', { ...a, fill: b.color || 'var(--accent)', opacity: b.opacity || 0.1 })),
    );
    if (!b.label) return;
    const x = upright ? sx((b.x0 + b.x1) / 2) : left + (b.at === 'left' ? 6 : w - 6);
    const y = upright ? top + 13 : a.height > 22 ? a.y + 15 : a.y - 5;
    const anchor = upright ? 'middle' : b.at === 'left' ? 'start' : 'end';
    svg.append(label(x, y, b.label, { 'text-anchor': anchor, ...HALO }));
  }
  drawScaleY(svg) {
    const { Y, frame, sy, digits } = this;
    const [, , y0, y1] = this.range;
    const linear = () => niceTicks(y0, y1, Math.max(2, Math.round(frame.h / 44)));
    const ticks = Y.ticks || (Y.log ? logTicks(y0, y1, 6) : linear());
    if (!Y.log && !Y.ticks) digits.y = tickDigits(ticks);
    for (const v of ticks) {
      const y = sy(Y.log ? 10 ** v : v);
      if (y < frame.top - 1 || y > frame.floor + 1) continue;
      svg.append(
        this.line(frame.left, y, frame.right, y, { stroke: 'var(--grid)', 'stroke-width': 1 }),
        label(frame.left - 7, y + 4, Y.log ? powerOfTen(v) : fmt(v, digits.y), {
          'text-anchor': 'end',
          style: 'font-variant-numeric:tabular-nums',
        }),
      );
    }
  }
  drawScaleX(svg) {
    const { X, frame, sx, digits, width } = this;
    const [x0, x1] = this.range;
    const ticks = X.log
      ? logTicks(x0, x1, Math.max(3, Math.round(frame.w / 74))).map(v => 10 ** v)
      : niceTicks(x0, x1, Math.max(2, Math.round(frame.w / 84)), X.whole);
    if (!X.log) digits.x = tickDigits(ticks);
    let last = -1e9;
    for (const v of ticks) {
      const x = sx(v);
      if (x - last < (X.name ? 58 : 24)) continue;
      last = x;
      const text = X.name ? X.name(v) : X.log ? powerOfTen(Math.log10(v)) : fmt(v, digits.x);
      const half = 3.8 * text.length;
      svg.append(label(Math.max(half, Math.min(width - half, x)), frame.floor + 18, text));
    }
  }
  /* named places, such as the corners of a band path, can be long: the short names are placed first, others only where there is room */
  drawNamedPlaces(svg) {
    const { X, frame, lx, sx, width } = this;
    const [x0, x1] = this.range;
    const seen = X.ticks.filter(([v]) => lx(v) >= x0 - 1e-9 && lx(v) <= x1 + 1e-9);
    const taken = [];
    for (const [v, name] of seen.sort((a, b) => String(a[1]).length - String(b[1]).length)) {
      const x = sx(v);
      if (!X.plain) {
        const line = this.line(x, frame.top, x, frame.floor, { stroke: 'var(--axis)', 'stroke-width': 0.8 });
        line.append(h('title', String(name)));
        svg.append(line);
      }
      const half = 3.6 * String(name).length + 2;
      const at = Math.max(half, Math.min(width - half, x));
      if (taken.some(([a, b]) => at + half > a && at - half < b)) continue;
      taken.push([at - half, at + half]);
      svg.append(label(at, frame.floor + 18, name));
    }
  }
  /* a line across, at one value of y */
  drawLevel(svg, clipped, l) {
    const { left, right, w } = this.frame;
    const y = this.sy(l.y);
    clipped.append(
      this.line(left, y, right, y, {
        stroke: l.color || 'var(--ink3)',
        'stroke-width': 1.2,
        'stroke-dasharray': l.dash || '5 4',
      }),
    );
    if (l.label)
      svg.append(
        label(left + (l.at === 'left' ? 6 : w - 5), y - 5, l.label, {
          'text-anchor': l.at === 'left' ? 'start' : 'end',
          ...HALO,
        }),
      );
  }
  /* a line upright, at one value of x */
  drawPlace(svg, clipped, l) {
    const { left, top, w, floor } = this.frame;
    const [x0, x1] = this.range;
    if (!(this.lx(l.x) >= x0 && this.lx(l.x) <= x1)) return;
    const x = this.sx(l.x);
    clipped.append(
      this.line(x, top, x, floor, {
        stroke: l.color || 'var(--ink3)',
        'stroke-width': 1.2,
        'stroke-dasharray': '4 4',
      }),
    );
    if (!l.label) return;
    const before = x > left + w * 0.7;
    svg.append(
      label(x + (before ? -5 : 5), top + 12 + (l.dy || 0), l.label, {
        'text-anchor': before ? 'end' : 'start',
        ...HALO,
      }),
    );
  }
  /* the curves of a series as one path; the pen is lifted where a value is missing */
  path(s) {
    let d = '';
    for (const y of s.Y) {
      let pen = false;
      for (let i = 0; i < y.length; i++) {
        const [a, b] = [this.sx(s.x[i]), this.sy(y[i])];
        const there = y[i] != null && isFinite(a) && isFinite(b);
        if (there)
          d += (pen ? 'L' : 'M') + a.toFixed(1) + ' ' + Math.max(-4000, Math.min(4000, b)).toFixed(1);
        pen = there;
      }
    }
    return d;
  }
  drawCurve(clipped, s) {
    const d = this.path(s);
    if (s.area) {
      const y0 = this.range[2];
      const floor = this.sy(this.Y.log ? 10 ** y0 : Math.max(0, y0));
      /* every piece of the line comes down to the floor where it begins and where it ends */
      const closed = d
        .split('M')
        .slice(1)
        .map(part => {
          const [from, to] = [part, part.slice(part.lastIndexOf('L') + 1)].map(p => p.split(' ')[0]);
          return `M${from} ${floor}L${part}L${to} ${floor}Z`;
        });
      clipped.append(
        h('path', { d: closed.join(''), fill: shadeOf(s.color), opacity: 0.14, stroke: 'none' }),
      );
    }
    clipped.append(
      h('path', {
        d,
        fill: 'none',
        stroke: s.color,
        'stroke-width': s.width || 2,
        'stroke-linejoin': 'round',
        'stroke-dasharray': s.dash || null,
        opacity: s.opacity || null,
      }),
    );
  }
  drawMarkers(marks, s) {
    const { left, right, top, floor } = this.frame;
    for (const y of s.Y)
      y.forEach((v, i) => {
        const [cx, cy] = [this.sx(s.x[i]), this.sy(v)];
        const inside = cx > left - 0.5 && cx < right + 0.5 && cy > top - 0.5 && cy < floor + 0.5;
        if (v == null || !inside) return;
        marks.append(
          h('circle', {
            cx,
            cy,
            r: s.sizes ? s.sizes[i] : s.r || 4.2,
            fill: s.ring ? 'var(--surface)' : s.color,
            stroke: s.ring ? s.color : 'var(--surface)',
            'stroke-width': 1.6,
          }),
        );
      });
  }

  /* ---- what can be taken along */
  /* the head and the rows of a table. Series with the same x share its column */
  rows() {
    const L = this.shown();
    const first = L[0]?.x;
    const shared = L.every(
      s => s.x === first || (s.x.length === first.length && s.x.every((v, i) => v === first[i])),
    );
    const nameX = this.X.label || 'x';
    const head = [];
    const columns = [];
    const put = (name, column) => {
      head.push(name);
      columns.push(column);
    };
    L.forEach((s, k) => {
      if (!shared) put((s.name || '') + ' ' + nameX, s.x);
      else if (!k) put(nameX, s.x);
      const name = s.name || this.Y.label || 'y';
      s.Y.forEach((y, i) => put(name + (s.Y.length > 1 ? ' ' + (i + 1) : ''), y));
    });
    const n = Math.max(0, ...columns.map(c => c.length));
    return [head, Array.from({ length: n }, (_, i) => columns.map(c => c[i]))];
  }
  csv() {
    const [head, rows] = this.rows();
    return [head, ...rows].map(csvLine).join('\n');
  }
  showTable() {
    const [head, rows] = this.rows();
    const [most, wide] = [600, 14];
    const cut = (n, limit, what) =>
      n > limit && h('p.muted.small', `First ${limit} of ${n} ${what}; the CSV file has all of them.`);
    dialog(
      this.o.title || 'Numbers',
      h(
        'div',
        cut(rows.length, most, 'rows'),
        cut(head.length, wide, 'columns'),
        table(
          head.slice(0, wide),
          rows.slice(0, most).map(r => r.slice(0, wide)),
          { scroll: true, num: head.map((_, i) => i), d: 6 },
        ),
      ),
      true,
    );
  }
  text() {
    return svgText(this.svg, this.width);
  }
  async png(file) {
    const c = h('canvas', { width: this.width * 3, height: this.height * 3 });
    c.getContext('2d').drawImage(await drawn(this.text()), 0, 0, c.width, c.height);
    c.toBlob(b => save(file, b));
  }
}

/* The mouse over a chart: the values at the nearest x, and a stretch pulled open to zoom into. A double click shows everything again */
class Pointer {
  constructor(owner, svg) {
    const { left, top, w, h: height, floor } = owner.frame;
    this.chart = owner;
    this.svg = svg;
    this.start = null; // where a stretch began
    this.cross = owner.line(null, top, null, floor, {
      stroke: 'var(--ink3)',
      'stroke-width': 1,
      visibility: 'hidden',
    });
    this.dots = h('g');
    this.brush = h('rect', {
      y: top,
      height,
      fill: 'var(--accent)',
      opacity: 0.13,
      visibility: 'hidden',
    });
    const field = h('rect', {
      x: left,
      y: top,
      width: Math.max(0, w),
      height,
      fill: 'transparent',
      style: 'cursor:crosshair;touch-action:pan-y',
    });
    svg.append(this.cross, this.brush, this.dots, field);
    field.addEventListener('pointermove', e => this.move(e));
    field.addEventListener('pointerleave', () => this.start == null && this.hide());
    field.addEventListener('pointerdown', e => {
      if (e.pointerType !== 'mouse') return;
      this.start = this.at(e)[0];
      field.setPointerCapture(e.pointerId);
    });
    field.addEventListener('pointerup', e => this.release(e));
    field.addEventListener('dblclick', () => {
      owner.zoom = null;
      owner.draw();
    });
  }
  /* the place of an event in the units of the drawing */
  at(e) {
    const r = this.svg.getBoundingClientRect();
    const { width, height } = this.chart;
    return [((e.clientX - r.left) * width) / r.width, ((e.clientY - r.top) * height) / r.height];
  }
  hide() {
    this.chart.tip.hidden = true;
    this.cross.setAttribute('visibility', 'hidden');
    this.dots.replaceChildren();
  }
  release(e) {
    if (this.start == null) return;
    const ends = [this.start, this.at(e)[0]].sort((a, b) => a - b);
    this.start = null;
    if (ends[1] - ends[0] <= 8) return;
    const [x0, x1] = this.chart.range;
    const { left, w } = this.chart.frame;
    this.chart.zoom = ends.map(q => x0 + ((q - left) / w) * (x1 - x0));
    this.chart.draw();
  }
  /* of every series the point nearest to a place: [series, x, y], and the x nearest of all */
  nearest(px, py) {
    const { sx, sy } = this.chart;
    const L = [];
    let best = [Infinity, null];
    for (const s of this.chart.shown()) {
      const [k, far] = closest(s.x, v => Math.abs(sx(v) - px));
      const values = s.Y.map(y => y[k]).filter(v => v != null);
      const y = values[closest(values, v => Math.abs(sy(v) - py))[0]];
      if (y == null || !isFinite(sy(y))) continue;
      L.push([s, s.x[k], y]);
      if (far < best[0]) best = [far, s.x[k]];
    }
    return [L, best[1]];
  }
  move(e) {
    const [px, py] = this.at(e);
    const { brush, cross } = this;
    const { sx, sy } = this.chart;
    if (this.start != null) {
      brush.setAttribute('x', Math.min(this.start, px));
      brush.setAttribute('width', Math.abs(px - this.start));
      brush.setAttribute('visibility', 'visible');
    }
    const [all, x] = this.nearest(px, py);
    if (!all.length) {
      this.hide();
      return;
    }
    const here = all.filter(p => Math.abs(sx(p[1]) - sx(x)) < 6);
    cross.setAttribute('x1', sx(x));
    cross.setAttribute('x2', sx(x));
    cross.setAttribute('visibility', 'visible');
    const dot = ([s, a, b]) =>
      h('circle', { cx: sx(a), cy: sy(b), r: 4, fill: s.color, stroke: 'var(--surface)', 'stroke-width': 2 });
    this.dots.replaceChildren(...here.map(dot));
    this.say(x, here, py);
  }
  /* the box beside the mouse */
  say(x, here, py) {
    const { o, X, tip, wrap, width, height, digits, sx } = this.chart;
    const fx = o.fmtx || (v => fmt(v, digits.x));
    const fy = o.fmty || (v => fmt(v, digits.y));
    const where = o.tipx || (v => `${X.label ? X.label.replace(/ \(.*/, '') + ' ' : ''}${fx(v)}`);
    const row = ([s, , y]) =>
      h('div', h('i', { style: { background: s.color } }), s.name ? s.name + ' ' : '', h('b', fy(y)));
    tip.hidden = false;
    clear(tip, h('div', where(x, here)), here.slice(0, 10).map(row));
    const room = wrap.getBoundingClientRect().width;
    const at = (sx(x) * room) / width;
    const left = at + (at > room * 0.6 ? -tip.offsetWidth - 12 : 12);
    tip.style.left = Math.max(0, Math.min(room - tip.offsetWidth, left)) + 'px';
    tip.style.top = Math.max(0, Math.min(height - tip.offsetHeight - 6, py - 20)) + 'px';
  }
}
/* the number of the entry for which f is smallest, and that value */
function closest(L, f) {
  let best = [0, Infinity];
  for (let i = 0; i < L.length; i++) {
    const d = f(L[i]);
    if (d < best[1]) best = [i, d];
  }
  return best;
}

/* the element of a chart; redraw() and svgText() belong to it */
export function chart(o) {
  const c = new Chart(o);
  c.box.redraw = () => c.draw();
  c.box.svgText = () => c.text();
  return c.box;
}

/* horizontal bars for comparing a few named numbers */
export function bars(rows, o = {}) {
  const max = o.max || Math.max(...rows.map(r => Math.abs(r[1]) || 0), 1e-9);
  return h(
    'div.chart',
    o.title && h('div.ct', o.title),
    h(
      'div',
      {
        style: {
          display: 'grid',
          gridTemplateColumns: 'fit-content(45%) minmax(60px,1fr) max-content',
          gap: '6px 11px',
          alignItems: 'center',
          fontSize: '.88rem',
        },
      },
      rows.map(([n, v, c, t]) => [
        h('span', n),
        h(
          'span',
          {
            title: t || '',
            style: { height: '15px', background: 'var(--sunk)', borderRadius: '4px', position: 'relative' },
          },
          h('i', {
            style: {
              position: 'absolute',
              inset: 0,
              right: 'auto',
              width: Math.max(0.5, 100 * Math.min(1, Math.abs(v || 0) / max)) + '%',
              background: c || 'var(--s1)',
              borderRadius: '4px',
            },
          }),
        ),
        h('span.num', v == null ? '–' : fmt(v, 3) + (o.unit ? ' ' + o.unit : '')),
      ]),
    ),
    howToRead(o.read),
  );
}
