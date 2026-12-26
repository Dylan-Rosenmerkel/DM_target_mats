/* One line/scatter chart used everywhere: crosshair, legend that switches series, drag to zoom, table view, CSV/SVG/PNG export.
   o.read says in a few plain words what is drawn and what to look for; every chart has it, closed at first. */
'use strict';
const slot = i => `var(--s${(i % 8) + 1})`;
/* the tint under a curve: that of orange, red and pink would be pink on white, so theirs is grey */
const WARM = ['var(--empty)', 'var(--s2)', 'var(--s5)', 'var(--s8)', 'var(--bad)', '#f47230'];
const shadeOf = color => (WARM.includes(color) ? 'var(--ink3)' : color);
const NC = { l: 62, r: 14, t: 10, b: 44 };
/* values that differ by rounding only: steps between them would be too small for a number to move by */
const alike = (a, b) => !(b - a > 1e-12 * Math.max(Math.abs(a), Math.abs(b)));
function niceTicks(a, b, n, whole = false) {
  const span = b - a;
  if (alike(a, b)) return [a];
  const s0 = whole ? Math.max(1, span / n) : span / n;
  const p = 10 ** Math.floor(Math.log10(s0));
  const s = (whole ? [1, 2, 5, 10] : [1, 2, 2.5, 5, 10]).map(m => m * p).find(v => v >= s0 * 0.999);
  const out = [];
  for (let v = Math.ceil(a / s - 1e-9) * s; v <= b + s * 1e-9; v += s)
    out.push(Math.abs(v) < s * 1e-9 ? 0 : v);
  return out;
}
function logTicks(a, b, n) {
  const i = Math.ceil(a - 1e-9);
  const j = Math.floor(b + 1e-9);
  const st = Math.max(1, Math.ceil((j - i + 1) / n));
  const out = [];
  for (let k = i; k <= j; k += st) out.push(k);
  if (out.length < 2) return niceTicks(a, b, 4);
  return out;
}
/* how many digits tell neighbouring ticks apart */
function tickDigits(t) {
  if (t.length < 2) return 6;
  const size = v => Math.floor(Math.log10(Math.abs(v)));
  return Math.min(14, Math.max(4, size(Math.max(...t.map(Math.abs))) - size(t[1] - t[0]) + 2));
}
const howToRead = text => text && h('details.read', h('summary', 'How to read this'), h('p', text));
/* two curves of the same shape hide each other: the later one is dashed, so that both colours are seen */
function dashHidden(series, y) {
  const plain = series.filter(s => s.y && !s.points && !s.dash && !s.area && s.on);
  if (plain.length > 3) return;
  plain.forEach((s, i) => {
    for (const t of plain.slice(0, i)) {
      if (s.x.length !== t.x.length || s.x.some((v, k) => v !== t.x[k])) continue;
      let [low, high] = [Infinity, -Infinity];
      for (const v of [...s.y, ...t.y].map(y))
        if (isFinite(v)) [low, high] = [Math.min(low, v), Math.max(high, v)];
      const near = 0.015 * (high - low);
      const same = s.y.filter((v, k) => v === t.y[k] || Math.abs(y(v) - y(t.y[k])) <= near).length;
      if (same > 0.88 * s.y.length) s.dash = '7 5';
    }
  });
}
function chart(o) {
  const box = h('div.chart');
  const series = o.series
    .filter(s => s && s.x && s.x.length)
    .map((s, i) => ({ ...s, color: s.color || slot(s.slot ?? i), on: !s.hidden, Y: s.ys || [s.y] }));
  const X = o.x || {};
  const Y = o.y || {};
  const lx = v => (X.log ? Math.log10(v) : v);
  const ly = v => (Y.log ? Math.log10(v) : v);
  const digits = { x: 4, y: 4 }; // follow the zoom
  const fx = o.fmtx || (v => fmt(v, digits.x));
  const fy = o.fmty || (v => fmt(v, digits.y));
  dashHidden(series, ly);
  let zoom = null;
  let W = 0;
  const H = o.height || 270;
  const wrap = h('div', { style: { position: 'relative' } });
  const tip = h('div.tip', { hidden: true });
  const named = series.filter(s => s.name);
  if (o.title) box.append(h('div.ct', o.title));
  if (named.length > 1 || o.legend)
    box.append(
      h(
        'div.leg',
        named.map(s => {
          const b = h(
            'button',
            {
              type: 'button',
              'aria-pressed': 'true',
              title: 'Show or hide',
              onclick: () => {
                s.on = !s.on;
                b.setAttribute('aria-pressed', String(s.on));
                draw();
              },
            },
            h(s.points && !s.line ? 'i.sq' : 'i', {
              style:
                s.points && !s.line
                  ? s.ring
                    ? { boxShadow: `inset 0 0 0 2px ${s.color}` }
                    : { background: s.color }
                  : { borderColor: s.color, borderTopStyle: s.dash ? 'dashed' : 'solid' },
            }),
            s.name,
          );
          if (!s.on) b.setAttribute('aria-pressed', 'false');
          return b;
        }),
      ),
    );
  box.append(
    h(
      'div.tools',
      h('button', { title: 'Numbers as a table', onclick: tableView }, 'Table'),
      h(
        'button',
        {
          title: 'Download the numbers',
          onclick: () => save((o.file || 'chart') + '.csv', csv(), 'text/csv'),
        },
        'CSV',
      ),
      h(
        'button',
        {
          title: 'Download as vector image',
          onclick: () => save((o.file || 'chart') + '.svg', plain(), 'image/svg+xml'),
        },
        'SVG',
      ),
      h('button', { title: 'Download as picture', onclick: guard(png) }, 'PNG'),
    ),
  );
  box.append(wrap, howToRead(o.read) || '');
  wrap.append(tip);
  let svg = null;
  const vis = () => series.filter(s => s.on);
  function range() {
    let x0 = Infinity;
    let x1 = -Infinity;
    let y0 = Infinity;
    let y1 = -Infinity;
    const eat = v => {
      if (isFinite(v)) {
        if (v < y0) y0 = v;
        if (v > y1) y1 = v;
      }
    };
    const L = vis().length ? vis() : series; // with every curve switched off the axes stay
    for (const s of L)
      for (const v of s.x) {
        const q = lx(v);
        if (isFinite(q)) {
          if (q < x0) x0 = q;
          if (q > x1) x1 = q;
        }
      }
    if (X.lim) [x0, x1] = [X.lim[0] == null ? x0 : lx(X.lim[0]), X.lim[1] == null ? x1 : lx(X.lim[1])];
    if (zoom) [x0, x1] = zoom.x;
    for (const s of L)
      for (const y of s.Y)
        for (let i = 0; i < y.length; i++) {
          const q = lx(s.x[i]);
          if (y[i] != null && q >= x0 && q <= x1) eat(ly(y[i]));
        }
    for (const l of o.hlines || []) if (l.fit) eat(ly(l.y));
    if (!isFinite(y0)) [y0, y1] = [0, 1];
    if (Y.log && y1 - y0 > (Y.span || 60)) {
      /* keep the end that matters: the top, or the bottom for limits */
      if (Y.low) y1 = y0 + Y.span;
      else y0 = y1 - (Y.span || 60);
    }
    /* a curve that is flat but for rounding is drawn flat */
    if (y1 - y0 <= (Y.log ? 1e-6 : 1e-9 * Math.max(Math.abs(y0), Math.abs(y1)))) y0 = y1;
    const p = (y1 - y0 || Math.abs(y1) * 0.1 || 1) * 0.06;
    const base = Y.zero && y0 >= 0 && !Y.log;
    y0 = base ? 0 : y0 - p;
    y1 += (o.vlines || []).some(l => l.label) ? 2.4 * p : p; // names of lines stand above the curves
    if (Y.lim) [y0, y1] = [Y.lim[0] == null ? y0 : ly(Y.lim[0]), Y.lim[1] == null ? y1 : ly(Y.lim[1])];
    if (zoom && zoom.y) [y0, y1] = zoom.y;
    if (alike(x0, x1)) {
      x0 -= 0.5;
      x1 += 0.5;
    } else if (!zoom && !X.lim && (!X.ticks || X.plain) && L.some(s => s.points)) {
      /* room for the first and the last marker */
      const d = 0.015 * (x1 - x0);
      x0 -= d;
      x1 += d;
    }
    return [x0, x1, y0, y1];
  }
  let R;
  let sx;
  let sy;
  const id = 'c' + Math.random().toString(36).slice(2, 8);
  function draw() {
    W = wrap.clientWidth || 600;
    R = range();
    const [x0, x1, y0, y1] = R;
    const m = { ...NC, ...(o.margin || {}) };
    if (!Y.label && !o.margin) m.l = 50;
    if (!X.label) m.b = 27;
    const w = W - m.l - m.r;
    const hh = H - m.t - m.b;
    sx = v => m.l + ((lx(v) - x0) / (x1 - x0)) * w;
    sy = v => m.t + hh - ((ly(v) - y0) / (y1 - y0)) * hh;
    const g = h('svg', {
      viewBox: `0 0 ${W} ${H}`,
      height: H,
      role: 'img',
      'aria-label':
        (o.title || o.label || 'Chart') + (Y.label ? `: ${Y.label} against ${X.label || 'x'}` : ''),
    });
    const T = (x, y, t, a = {}) => {
      const e = h('text', { x, y, 'font-size': 13, fill: 'var(--ink2)', 'text-anchor': 'middle', ...a });
      e.textContent = t;
      return e;
    };
    /* a label that may lie on top of curves gets a halo in the background colour */
    const HALO = {
      stroke: 'var(--surface)',
      'stroke-width': 4,
      'stroke-linejoin': 'round',
      'paint-order': 'stroke',
    };
    g.append(
      h(
        'defs',
        h(
          'clipPath',
          { id },
          h('rect', { x: m.l, y: m.t - 1, width: Math.max(0, w), height: Math.max(0, hh + 2) }),
        ),
      ),
    );
    const yt = Y.ticks || (Y.log ? logTicks(y0, y1, 6) : niceTicks(y0, y1, Math.max(2, Math.round(hh / 44))));
    const xt = X.ticks
      ? X.ticks.filter(([v]) => lx(v) >= x0 - 1e-9 && lx(v) <= x1 + 1e-9)
      : (X.log
          ? logTicks(x0, x1, Math.max(3, Math.round(w / 74)))
          : niceTicks(x0, x1, Math.max(2, Math.round(w / 84)), X.whole)
        ).map(v => [X.log ? 10 ** v : v, null]);
    if (!Y.log && !Y.ticks) digits.y = tickDigits(yt);
    if (!X.log && !X.ticks) digits.x = tickDigits(xt.map(t => t[0]));
    const tl = v => {
      if (Math.abs(v - Math.round(v)) < 1e-6) {
        const k = Math.round(v);
        return k >= -2 && k <= 3 ? String(+(10 ** k).toPrecision(3)) : '10' + sup(k);
      }
      return fmt(10 ** v, 2);
    };
    for (const b of o.bands || []) {
      const a =
        b.x0 != null
          ? {
              x: sx(b.x0),
              width: Math.max(0, sx(b.x1) - sx(b.x0)),
              y: b.y1 == null ? m.t : sy(b.y1),
              height: b.y1 == null ? hh : Math.max(0, sy(b.y0) - sy(b.y1)),
            }
          : { x: m.l, width: w, y: sy(b.y1), height: Math.max(0, sy(b.y0) - sy(b.y1)) };
      g.append(
        h(
          'g',
          { 'clip-path': `url(#${id})` },
          h('rect', { ...a, fill: b.color || 'var(--accent)', opacity: b.opacity || 0.1 }),
        ),
      );
      if (b.label)
        g.append(
          T(
            b.x0 != null ? sx((b.x0 + b.x1) / 2) : m.l + (b.at === 'left' ? 6 : w - 6),
            b.x0 != null ? m.t + 13 : a.height > 22 ? a.y + 15 : a.y - 5,
            b.label,
            { 'text-anchor': b.x0 != null ? 'middle' : b.at === 'left' ? 'start' : 'end', ...HALO },
          ),
        );
    }
    for (const v of yt) {
      const q = Y.log ? 10 ** v : v;
      const y = sy(q);
      if (y < m.t - 1 || y > m.t + hh + 1) continue;
      g.append(
        h('line', { x1: m.l, x2: m.l + w, y1: y, y2: y, stroke: 'var(--grid)', 'stroke-width': 1 }),
        T(m.l - 7, y + 4, Y.log ? tl(v) : fmt(v, digits.y), {
          'text-anchor': 'end',
          style: 'font-variant-numeric:tabular-nums',
        }),
      );
    }
    let last = -1e9;
    const taken = [];
    /* named positions (corners of a band path) can be long: the short names are placed first, others only where there is room */
    const order = X.ticks ? [...xt].sort((a, b) => String(a[1]).length - String(b[1]).length) : xt;
    for (const [v, t] of order) {
      const x = sx(v);
      if (X.ticks) {
        if (!X.plain)
          g.append(
            h(
              'line',
              { x1: x, x2: x, y1: m.t, y2: m.t + hh, stroke: 'var(--axis)', 'stroke-width': 0.8 },
              h('title', String(t)),
            ),
          );
        const half = 3.6 * String(t).length + 2;
        const at = Math.max(half, Math.min(W - half, x));
        if (taken.some(([a, b]) => at + half > a && at - half < b)) continue;
        taken.push([at - half, at + half]);
        g.append(T(at, m.t + hh + 18, t));
        continue;
      }
      if (x - last < (X.name ? 58 : 24)) continue;
      last = x;
      const text = X.name ? X.name(v) : X.log ? tl(Math.log10(v)) : fmt(v, digits.x);
      const half = 3.8 * text.length;
      g.append(T(Math.max(half, Math.min(W - half, x)), m.t + hh + 18, text));
    }
    g.append(h('line', { x1: m.l, x2: m.l + w, y1: m.t + hh, y2: m.t + hh, stroke: 'var(--axis)' }));
    if (X.label) g.append(T(m.l + w / 2, H - 4, X.label));
    if (Y.label) g.append(T(0, 0, Y.label, { transform: `translate(12 ${m.t + hh / 2}) rotate(-90)` }));
    const P = h('g', { 'clip-path': `url(#${id})` });
    const marks = h('g'); // whole markers, also those that sit on an axis
    g.append(P, marks);
    for (const l of o.hlines || []) {
      P.append(
        h('line', {
          x1: m.l,
          x2: m.l + w,
          y1: sy(l.y),
          y2: sy(l.y),
          stroke: l.color || 'var(--ink3)',
          'stroke-width': 1.2,
          'stroke-dasharray': l.dash || '5 4',
        }),
      );
      if (l.label)
        g.append(
          T(m.l + (l.at === 'left' ? 6 : w - 5), sy(l.y) - 5, l.label, {
            'text-anchor': l.at === 'left' ? 'start' : 'end',
            ...HALO,
          }),
        );
    }
    for (const l of o.vlines || [])
      if (lx(l.x) >= x0 && lx(l.x) <= x1) {
        P.append(
          h('line', {
            x1: sx(l.x),
            x2: sx(l.x),
            y1: m.t,
            y2: m.t + hh,
            stroke: l.color || 'var(--ink3)',
            'stroke-width': 1.2,
            'stroke-dasharray': '4 4',
          }),
        );
        if (l.label) {
          const e = sx(l.x) > m.l + w * 0.7;
          g.append(
            T(sx(l.x) + (e ? -5 : 5), m.t + 12 + (l.dy || 0), l.label, {
              'text-anchor': e ? 'end' : 'start',
              ...HALO,
            }),
          );
        }
      }
    for (const s of vis()) {
      if (!s.points || s.line) {
        let d = '';
        for (const y of s.Y) {
          let pen = false;
          for (let i = 0; i < y.length; i++) {
            const v = y[i];
            const b = sy(v);
            const a = sx(s.x[i]);
            if (v == null || !isFinite(a) || !isFinite(b)) {
              pen = false;
              continue;
            }
            d += (pen ? 'L' : 'M') + a.toFixed(1) + ' ' + Math.max(-4000, Math.min(4000, b)).toFixed(1);
            pen = true;
          }
        }
        if (s.area) {
          const floor = sy(Y.log ? 10 ** y0 : Math.max(0, y0));
          P.append(
            h('path', {
              /* every piece of the line comes down to the floor where it begins and where it ends */
              d: d
                .split('M')
                .slice(1)
                .map(part => {
                  const [from, to] = [part, part.slice(part.lastIndexOf('L') + 1)].map(p => p.split(' ')[0]);
                  return `M${from} ${floor}L${part}L${to} ${floor}Z`;
                })
                .join(''),
              fill: shadeOf(s.color),
              opacity: 0.14,
              stroke: 'none',
            }),
          );
        }
        P.append(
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
      if (s.points)
        for (const y of s.Y)
          y.forEach((v, i) => {
            const [x, at] = [sx(s.x[i]), sy(v)];
            if (v != null && x > m.l - 0.5 && x < m.l + w + 0.5 && at > m.t - 0.5 && at < m.t + hh + 0.5)
              marks.append(
                h('circle', {
                  cx: x,
                  cy: at,
                  r: s.sizes ? s.sizes[i] : s.r || 4.2,
                  fill: s.ring ? 'var(--surface)' : s.color,
                  stroke: s.ring ? s.color : 'var(--surface)',
                  'stroke-width': 1.6,
                }),
              );
          });
      if (s.label) {
        const y = s.Y[0];
        const i = y.length - 1;
        g.append(T(sx(s.x[i]) - 4, sy(y[i]) - 7, s.label, { 'text-anchor': 'end' }));
      }
    }
    for (const t of o.texts || [])
      g.append(
        T(sx(t.x), sy(t.y) + (t.dy || 0), t.text, {
          'text-anchor': t.anchor || 'middle',
          ...(t.halo ? HALO : {}),
        }),
      );
    const cross = h('line', {
      y1: m.t,
      y2: m.t + hh,
      stroke: 'var(--ink3)',
      'stroke-width': 1,
      visibility: 'hidden',
    });
    const dots = h('g');
    const brush = h('rect', {
      y: m.t,
      height: hh,
      fill: 'var(--accent)',
      opacity: 0.13,
      visibility: 'hidden',
    });
    const hit = h('rect', {
      x: m.l,
      y: m.t,
      width: Math.max(0, w),
      height: hh,
      fill: 'transparent',
      style: 'cursor:crosshair;touch-action:pan-y',
    });
    g.append(cross, brush, dots, hit);
    let start = null;
    const at = e => {
      const r = g.getBoundingClientRect();
      return [((e.clientX - r.left) * W) / r.width, ((e.clientY - r.top) * H) / r.height];
    };
    const hide = () => {
      tip.hidden = true;
      cross.setAttribute('visibility', 'hidden');
      dots.replaceChildren();
    };
    hit.addEventListener('pointermove', e => {
      const [px, py] = at(e);
      if (start != null) {
        brush.setAttribute('x', Math.min(start, px));
        brush.setAttribute('width', Math.abs(px - start));
        brush.setAttribute('visibility', 'visible');
      }
      const L = [];
      let bx = null;
      let bd = 1e9;
      for (const s of vis()) {
        let k = 0;
        let d = 1e9;
        for (let i = 0; i < s.x.length; i++) {
          const q = Math.abs(sx(s.x[i]) - px);
          if (q < d) {
            d = q;
            k = i;
          }
        }
        let y = null;
        let c = 1e9;
        for (const Yk of s.Y) {
          const q = Math.abs(sy(Yk[k]) - py);
          if (Yk[k] != null && q < c) {
            c = q;
            y = Yk[k];
          }
        }
        if (y != null && isFinite(sy(y))) {
          L.push([s, s.x[k], y]);
          if (d < bd) {
            bd = d;
            bx = s.x[k];
          }
        }
      }
      if (!L.length) return hide();
      const n = L.filter(l => Math.abs(sx(l[1]) - sx(bx)) < 6);
      cross.setAttribute('x1', sx(bx));
      cross.setAttribute('x2', sx(bx));
      cross.setAttribute('visibility', 'visible');
      dots.replaceChildren(
        ...n.map(l =>
          h('circle', {
            cx: sx(l[1]),
            cy: sy(l[2]),
            r: 4,
            fill: l[0].color,
            stroke: 'var(--surface)',
            'stroke-width': 2,
          }),
        ),
      );
      tip.hidden = false;
      clear(
        tip,
        h('div', (o.tipx || (v => `${X.label ? X.label.replace(/ \(.*/, '') + ' ' : ''}${fx(v)}`))(bx, n)),
        n
          .slice(0, 10)
          .map(l =>
            h(
              'div',
              h('i', { style: { background: l[0].color } }),
              l[0].name ? l[0].name + ' ' : '',
              h('b', fy(l[2])),
            ),
          ),
      );
      const r = wrap.getBoundingClientRect();
      const tx = (sx(bx) * r.width) / W;
      tip.style.left =
        Math.max(
          0,
          Math.min(r.width - tip.offsetWidth, tx + (tx > r.width * 0.6 ? -tip.offsetWidth - 12 : 12)),
        ) + 'px';
      tip.style.top = Math.max(0, Math.min(H - tip.offsetHeight - 6, py - 20)) + 'px';
    });
    hit.addEventListener('pointerleave', () => {
      if (start == null) hide();
    });
    hit.addEventListener('pointerdown', e => {
      if (e.pointerType === 'mouse') {
        start = at(e)[0];
        hit.setPointerCapture(e.pointerId);
      }
    });
    hit.addEventListener('pointerup', e => {
      if (start == null) return;
      const p = at(e)[0];
      const a = Math.min(start, p);
      const b = Math.max(start, p);
      start = null;
      if (b - a > 8) {
        const inv = q => x0 + ((q - m.l) / w) * (x1 - x0);
        zoom = { x: [inv(a), inv(b)] };
        draw();
      }
    });
    hit.addEventListener('dblclick', () => {
      zoom = null;
      draw();
    });
    if (svg) svg.replaceWith(g);
    else wrap.prepend(g);
    svg = g;
  }
  function rows() {
    const S0 = vis();
    const one = S0.every(
      s => s.x === S0[0].x || (s.x.length === S0[0].x.length && s.x.every((v, i) => v === S0[0].x[i])),
    );
    const hd = [];
    const cols = [];
    const nm = (s, i) => (s.name || Y.label || 'y') + (s.Y.length > 1 ? ' ' + (i + 1) : '');
    if (one && S0.length) {
      hd.push(X.label || 'x');
      cols.push(S0[0].x);
      for (const s of S0)
        s.Y.forEach((y, i) => {
          hd.push(nm(s, i));
          cols.push(y);
        });
    } else
      for (const s of S0) {
        hd.push((s.name || '') + ' ' + (X.label || 'x'));
        cols.push(s.x);
        s.Y.forEach((y, i) => {
          hd.push(nm(s, i));
          cols.push(y);
        });
      }
    const n = Math.max(0, ...cols.map(c => c.length));
    return [hd, Array.from({ length: n }, (_, i) => cols.map(c => c[i]))];
  }
  function csv() {
    const [a, b] = rows();
    return [a, ...b].map(csvLine).join('\n');
  }
  function tableView() {
    const [a, b] = rows();
    dialog(
      o.title || 'Numbers',
      h(
        'div',
        b.length > 600 && h('p.muted.small', `First 600 of ${b.length} rows; the CSV file has all of them.`),
        a.length > 14 && h('p.muted.small', `First 14 of ${a.length} columns; the CSV file has all of them.`),
        table(
          a.slice(0, 14),
          b.slice(0, 600).map(r => r.slice(0, 14)),
          { scroll: true, num: a.map((_, i) => i), d: 6 },
        ),
      ),
      true,
    );
  }
  function plain() {
    return svgText(svg, W);
  }
  async function png() {
    const c = h('canvas', { width: W * 3, height: H * 3 });
    c.getContext('2d').drawImage(await drawn(plain()), 0, 0, c.width, c.height);
    c.toBlob(b => save((o.file || 'chart') + '.png', b));
  }
  const ro = new ResizeObserver(() => {
    if (wrap.clientWidth && Math.abs(wrap.clientWidth - W) > 1) draw();
  });
  ro.observe(wrap);
  S.cleanup.push(() => ro.disconnect());
  requestAnimationFrame(() => {
    if (!svg) draw();
  });
  box.redraw = draw;
  box.svgText = plain;
  return box;
}
/* a drawing of the page as the text of a file: with colours in place of the names of colours, and a background unless `bare` */
function svgText(svg, width, bare = false) {
  const c = svg.cloneNode(true);
  const cs = getComputedStyle(document.documentElement);
  c.setAttribute('xmlns', SVGNS);
  c.setAttribute('width', width);
  const t = new XMLSerializer()
    .serializeToString(c)
    .replace(/var\((--[\w-]+)\)/g, (_, k) => cs.getPropertyValue(k).trim() || '#888');
  const ground = `<rect width="100%" height="100%" fill="${cs.getPropertyValue('--surface').trim()}"/>`;
  return t.replace(
    /(<svg[^>]*>)/,
    `$1<style>text{font-family:Helvetica,Arial,sans-serif}</style>${bare ? '' : ground}`,
  );
}
const drawn = text =>
  new Promise((done, failed) => {
    const i = new Image();
    i.onload = () => done(i);
    i.onerror = () => failed(Error('The browser could not draw the picture.'));
    i.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(text);
  });
const csvLine = row =>
  row
    .map(v => (typeof v === 'string' && /[",\n]/.test(v) ? `"${v.replace(/"/g, '""')}"` : (v ?? '')))
    .join(',');

/* horizontal bars for comparing a few named numbers */
function bars(rows, o = {}) {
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
/* colour map z[ix][iy] over two axes; one hue, light to dark (the reverse on a dark page). o: {x, y, z, xlabel, ylabel, zlabel, title, max, log, height, on(ix)}.
   Other colours: paint() gives, for the theme of the moment, a function (x, y) => [r, g, b]; tell(x, y) the last line of the tooltip, key the legend
   (an element, or a function that makes it for the theme of the moment). numbers(): rows for the CSV file, where z is not all or not there */
const RAMP = {
  light: ['#f4f8fd', '#9ec5f4', '#3987e5', '#184f95', '#0a2747'],
  dark: ['#181b1f', '#184f95', '#3987e5', '#9ec5f4', '#e4f0fd'],
};
const isDark = () => document.documentElement.dataset.theme === 'dark';
function ramp(t) {
  const L = (isDark() ? RAMP.dark : RAMP.light).map(c => [1, 3, 5].map(i => parseInt(c.slice(i, i + 2), 16)));
  const u = Math.max(0, Math.min(1, t)) * (L.length - 1);
  const i = Math.min(L.length - 2, Math.floor(u));
  return L[i].map((a, k) => a + (u - i) * (L[i + 1][k] - a));
}
/* the same colours for a picture of a surface, where high always means bright, on any background */
const glow = t => ramp(isDark() ? t : 1 - t);
/* a colour map as columns: every pair of the axes with its value */
const mapRows = o => [
  [o.xlabel || 'x', o.ylabel || 'y', o.zlabel || 'value'],
  ...o.x.flatMap((x, i) => o.y.map((y, j) => [x, y, o.z[i][j]])),
];
function heat(o) {
  const H = o.height || 320;
  const m = { l: 66, r: 14, t: 10, b: 40 };
  const file = o.file || 'map';
  const numbers = o.numbers || (o.z.length > 2 && (() => mapRows(o)));
  const tools = h(
    'div.tools',
    numbers &&
      h(
        'button',
        {
          title: 'Download the numbers',
          onclick: () => save(file + '.csv', numbers().map(csvLine).join('\n'), 'text/csv'),
        },
        'CSV',
      ),
    h('button', { title: 'Download as picture', onclick: guard(() => png()) }, 'PNG'),
  );
  const box = h('div.chart.map', o.title && h('div.ct', o.title), tools);
  const wrap = h('div', { style: { position: 'relative', height: H + 'px' } });
  const canvas = h('canvas', { style: { position: 'absolute', left: m.l + 'px', top: m.t + 'px' } });
  const over = h('div', { style: { position: 'absolute', inset: 0 } });
  const tip = h('div.tip', { hidden: true });
  wrap.append(canvas, over, tip);
  box.append(wrap);
  const top = o.max || o.z.reduce((m, row) => Math.max(m, ...row), 0) || 1;
  const x0 = o.x[0];
  const x1 = o.x[o.x.length - 1];
  const y0 = o.y[0];
  const y1 = o.ymax || o.y[o.y.length - 1];
  const find = (A, v) => {
    let a = 0;
    let b = A.length - 1;
    while (b - a > 1) {
      const c = (a + b) >> 1;
      if (A[c] > v) b = c;
      else a = c;
    }
    return a;
  };
  const value = (x, y) => {
    const i = find(o.x, x);
    const j = find(o.y, y);
    const u = Math.max(0, Math.min(1, (x - o.x[i]) / (o.x[i + 1] - o.x[i] || 1)));
    const v = Math.max(0, Math.min(1, (y - o.y[j]) / (o.y[j + 1] - o.y[j] || 1)));
    const A = o.z[i];
    const B = o.z[Math.min(i + 1, o.x.length - 1)];
    const k = Math.min(j + 1, o.y.length - 1);
    return (1 - u) * ((1 - v) * A[j] + v * A[k]) + u * ((1 - v) * B[j] + v * B[k]);
  };
  const shade = (x, y) => {
    const z = value(x, y);
    return ramp(
      o.log ? Math.max(0, 1 + Math.log10(Math.max(z, 1e-9) / top) / 3) : Math.sqrt(Math.max(z, 0) / top),
    );
  };
  let w = 0;
  const hh = H - m.t - m.b;
  function draw() {
    w = Math.max(40, (wrap.clientWidth || 600) - m.l - m.r);
    if (o.equal) w = Math.min(w, (hh * (x1 - x0)) / (y1 - y0));
    canvas.width = Math.round(w);
    canvas.height = hh;
    const g = canvas.getContext('2d');
    const im = g.createImageData(canvas.width, hh);
    const color = o.paint ? o.paint() : shade;
    for (let i = 0; i < canvas.width; i++)
      for (let j = 0; j < hh; j++) {
        const c = color(x0 + (i / (canvas.width - 1)) * (x1 - x0), y0 + (1 - j / (hh - 1)) * (y1 - y0));
        const p = 4 * (j * canvas.width + i);
        im.data[p] = c[0];
        im.data[p + 1] = c[1];
        im.data[p + 2] = c[2];
        im.data[p + 3] = 255;
      }
    g.putImageData(im, 0, 0);
    const W = w + m.l + m.r;
    const s = h('svg', {
      viewBox: `0 0 ${W} ${H}`,
      height: H,
      role: 'img',
      'aria-label': o.title || 'Colour map',
      ...(o.equal && { style: { width: W + 'px' } }), // narrower than its frame: not centred in it
    });
    const T = (x, y, t, a = {}) => {
      const e = h('text', { x, y, 'font-size': 13, fill: 'var(--ink2)', 'text-anchor': 'middle', ...a });
      e.textContent = t;
      return e;
    };
    const line = (a, b, c, e) =>
      h('line', { x1: a, y1: b, x2: c, y2: e, stroke: 'var(--ink3)', 'stroke-width': 1 });
    for (const [v, t] of o.xticks || niceTicks(x0, x1, Math.max(2, Math.round(w / 84))).map(v => [v, null])) {
      const x = m.l + ((v - x0) / (x1 - x0)) * w;
      if (t != null) s.append(line(x, m.t, x, m.t + hh));
      s.append(T(x, m.t + hh + 18, t ?? fmt(v, 4)));
    }
    for (const l of o.hlines || []) {
      const y = m.t + hh - ((l.y - y0) / (y1 - y0)) * hh;
      if (y < m.t || y > m.t + hh) continue;
      const e = line(m.l, y, m.l + w, y);
      e.setAttribute('stroke-dasharray', '5 4');
      s.append(e);
    }
    if (o.over)
      o.over(
        s,
        x => m.l + ((x - x0) / (x1 - x0)) * w,
        y => m.t + hh - ((y - y0) / (y1 - y0)) * hh,
      );
    for (const v of niceTicks(y0, y1, Math.round(hh / 44)))
      s.append(T(m.l - 7, m.t + hh - ((v - y0) / (y1 - y0)) * hh + 4, fmt(v, 4), { 'text-anchor': 'end' }));
    s.append(
      T(m.l + w / 2, H - 4, o.xlabel),
      T(0, 0, o.ylabel, { transform: `translate(12 ${m.t + hh / 2}) rotate(-90)` }),
    );
    clear(over, s);
  }
  const at = e => {
    const r = wrap.getBoundingClientRect();
    return [
      Math.max(0, Math.min(1, (e.clientX - r.left - m.l) / w)),
      Math.max(0, Math.min(1, 1 - (e.clientY - r.top - m.t) / hh)),
      r,
    ];
  };
  over.addEventListener('pointermove', e => {
    const [u, v, r] = at(e);
    const x = x0 + u * (x1 - x0);
    const y = y0 + v * (y1 - y0);
    clear(
      tip,
      !o.xticks && h('div', `${o.xlabel}: ${fmt(x, 3)}`),
      h('div', `${o.ylabel}: ${fmt(y, 3)}`),
      h('b', o.tell ? o.tell(x, y) : `${o.zlabel || 'Value'}: ${fmt(value(x, y), 3)}`),
    );
    tip.hidden = false;
    tip.style.left = Math.min(r.width - 190, e.clientX - r.left + 14) + 'px';
    tip.style.top = e.clientY - r.top + 12 + 'px';
  });
  over.addEventListener('pointerleave', () => (tip.hidden = true));
  if (o.on)
    over.addEventListener('click', e => {
      const [u, v] = at(e);
      o.on(x0 + u * (x1 - x0), y0 + v * (y1 - y0));
    });
  const key = h('div');
  const usual = () => {
    const e = h(
      'div.row.tiny.muted',
      { style: { marginTop: '4px' } },
      '0',
      h('span', {
        style: {
          width: '130px',
          height: '9px',
          borderRadius: '3px',
          background: `linear-gradient(90deg, ${[0, 0.25, 0.5, 0.75, 1].map(t => `rgb(${ramp(t).map(Math.round)})`).join()})`,
        },
      }),
      h('span', fmt(top, 3)),
      o.zlabel && h('span', o.zlabel, o.log ? ', three decades' : ', square-root scale'),
    );
    const scale = o.log ? 'three decades' : 'square-root scale';
    e.ramp = ['0', [fmt(top, 3), [o.zlabel, scale].filter(Boolean).join(', ')].join(' '), ramp];
    return e;
  };
  const drawKey = () => clear(key, typeof o.key === 'function' ? o.key() : o.key || usual());
  drawKey();
  box.append(key, howToRead(o.read) || '');
  /* title, colours, axes and key on one canvas, three times as fine as on the screen */
  async function png() {
    const scale = [key, ...key.querySelectorAll('*')].find(e => e.ramp);
    const names = [...key.querySelectorAll('i.sq')].map(s => [
      getComputedStyle(s).backgroundColor,
      s.parentNode.textContent,
    ]);
    const c = h('canvas');
    const g = c.getContext('2d');
    const plain = '13px Helvetica, Arial, sans-serif';
    g.font = plain;
    const long = t => g.measureText(t).width;
    const keyWidth = scale
      ? long(scale.ramp[0]) + long(scale.ramp[1]) + 150
      : names.reduce((n, [, t]) => n + long(t) + 35, 0);
    const head = o.title ? 28 : 0;
    const size = [w + m.l + m.r, H];
    const all = [Math.max(size[0], m.l + keyWidth) + 10, head + H + (keyWidth ? 40 : 8)];
    [c.width, c.height] = all.map(v => Math.round(3 * v)); // this also forgets the font
    const color = name => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
    g.scale(3, 3);
    g.fillStyle = color('--surface');
    g.fillRect(0, 0, ...all);
    g.drawImage(canvas, m.l, head + m.t, w, hh);
    g.drawImage(await drawn(svgText(over.querySelector('svg'), size[0], true)), 0, head, ...size);
    let x = m.l;
    const word = (t, y, ink) => {
      g.fillStyle = color(ink);
      g.fillText(t, x, y);
      x += long(t) + 10;
    };
    if (o.title) {
      g.font = `600 15${plain.slice(2)}`;
      word(o.title, 19, '--ink');
      x = m.l;
    }
    g.font = plain;
    const y = head + H + 22;
    if (scale) {
      const [low, high, colour] = scale.ramp;
      word(low, y, '--ink2');
      for (let i = 0; i < 130; i++) {
        g.fillStyle = `rgb(${colour(i / 129).map(Math.round)})`;
        g.fillRect(x + i, y - 10, 1.5, 11);
      }
      x += 140;
      word(high, y, '--ink2');
    }
    for (const [ink, t] of names) {
      g.fillStyle = ink;
      g.fillRect(x, y - 10, 11, 11);
      x += 17;
      word(t, y, '--ink2');
      x += 8;
    }
    c.toBlob(b => save(file + '.png', b));
  }
  const ro = new ResizeObserver(draw);
  ro.observe(wrap);
  const redraw = () => draw();
  const recolour = () => {
    draw();
    drawKey();
  };
  window.addEventListener('themechange', recolour);
  S.cleanup.push(() => {
    ro.disconnect();
    window.removeEventListener('themechange', recolour);
  });
  box.redraw = redraw;
  return box;
}
