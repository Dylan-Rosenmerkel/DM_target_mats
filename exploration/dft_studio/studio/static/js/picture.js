/* Small pictures: crystals in lists (shaded spheres on a canvas) and the main curve of a finished run (SVG). */
import { api, later } from './api.js';
import { glow, ramp } from './colors.js';
import { css, h } from './dom.js';
import { fmt } from './text.js';
import { elColor, elRad, rgb } from './viewer.js';

const PICTURES = {}; // id -> drawing instructions from the server, or null
const WAITING = new Map(); // id -> canvases that wait for it
const CORNERS = [
  [0, 1],
  [0, 2],
  [0, 4],
  [1, 3],
  [1, 5],
  [2, 3],
  [2, 6],
  [3, 7],
  [4, 5],
  [4, 6],
  [5, 7],
  [6, 7],
];
const mix = (a, b, t) => a.map((x, i) => x + (b[i] - x) * t);
const paint_ = c => `rgb(${c.map(x => Math.round(255 * x)).join()})`;

/* crystal('cur-Si-diamond') or crystal('job:ID'): a canvas that is drawn once it comes into view.
   drawing: the instructions, when they are already here */
export function crystal(id, name, drawing) {
  if (drawing) PICTURES[id] = drawing;
  const c = h('canvas.crystal', { role: 'img', 'aria-label': `Structure of ${name || 'the material'}` });
  c._id = id;
  SEEN.observe(c);
  return c;
}
const SEEN = new IntersectionObserver(
  L => {
    for (const { isIntersecting, target } of L) {
      if (!isIntersecting) continue;
      SEEN.unobserve(target);
      const id = target._id;
      if (id in PICTURES) paintCrystal(target);
      else {
        if (!WAITING.has(id)) WAITING.set(id, []);
        WAITING.get(id).push(target);
        fetchPictures();
      }
    }
  },
  { rootMargin: '300px' },
);
const fetchPictures = later(async () => {
  const ids = [...WAITING.keys()];
  const list = ids.map(id => [id, WAITING.get(id)]);
  WAITING.clear();
  if (!ids.length) return;
  let got = {};
  try {
    got = await api('pictures', { ids });
  } catch (e) {
    console.warn(e);
    return;
  }
  for (const [id, L] of list) {
    PICTURES[id] = got[id] || null;
    L.forEach(paintCrystal);
  }
}, 30);

/* a lit sphere, prepared once for each element, depth and size */
function ball(cache, el, level, r, bg) {
  const key = el + level;
  if (cache[key]) return cache[key];
  const s = document.createElement('canvas');
  s.width = s.height = Math.ceil(2 * r + 2);
  const g = s.getContext('2d');
  const m = r + 1;
  const base = mix(rgb(elColor(el)), bg, 0.42 * (1 - level / 9) ** 1.3);
  const light = g.createRadialGradient(m + 0.32 * r, m - 0.42 * r, 0.05 * r, m, m, r);
  light.addColorStop(0, paint_(mix(base, [1, 1, 1], 0.62)));
  light.addColorStop(0.34, paint_(mix(base, [1, 1, 1], 0.12)));
  light.addColorStop(0.78, paint_(mix(base, [0, 0, 0], 0.16)));
  light.addColorStop(1, paint_(mix(base, [0, 0, 0], 0.42)));
  g.fillStyle = light;
  g.beginPath();
  g.arc(m, m, r, 0, 2 * Math.PI);
  g.fill();
  return (cache[key] = s);
}
function paintCrystal(c) {
  const d = PICTURES[c._id];
  const W = c.clientWidth;
  const H = c.clientHeight;
  if (!d || !W || !H) return;
  const dpr = Math.min(2, window.devicePixelRatio || 1);
  c.width = W * dpr;
  c.height = H * dpr;
  const g = c.getContext('2d');
  const pad = 0.07 * Math.min(W, H) * dpr;
  const ballSize = e => 20 * (elRad(e) * 0.33 + 0.13);
  const rim = 2 * Math.max(...d.e.map(ballSize));
  /* never closer than 30 pixels per angstrom: a small molecule should look small */
  const k = Math.min((c.width - 2 * pad) / (d.w + rim), (c.height - 2 * pad) / (d.h + rim), 1.5 * dpr);
  const x0 = (c.width - k * d.w) / 2;
  const y0 = (c.height - k * d.h) / 2;
  const X = v => x0 + k * v;
  const Y = v => y0 + k * v;
  const bg = rgb((css('--stage') || '#f3f3f2').slice(0, 7));
  const n = d.a.length / 4;
  const R = d.e.map(e => Math.max(1.3 * dpr, (k * ballSize(e)) / (n > 220 ? 1.15 : 1)));
  g.lineCap = 'round';
  if (d.c.length) {
    g.strokeStyle = css('--ink3');
    g.globalAlpha = 0.55;
    g.lineWidth = dpr;
    g.beginPath();
    for (const [i, j] of CORNERS) {
      g.moveTo(X(d.c[2 * i]), Y(d.c[2 * i + 1]));
      g.lineTo(X(d.c[2 * j]), Y(d.c[2 * j + 1]));
    }
    g.stroke();
    g.globalAlpha = 1;
  }
  const near = Array.from({ length: n }, () => []);
  for (let i = 0; i < d.b.length; i += 2) {
    const [p, q] = d.b[i] < d.b[i + 1] ? [d.b[i], d.b[i + 1]] : [d.b[i + 1], d.b[i]];
    near[p].push(q);
  }
  const cache = {};
  const tone = {};
  const color = (e, z) =>
    (tone[e + '/' + z] ??= paint_(
      mix(mix(rgb(elColor(d.e[e])), [0, 0, 0], 0.1), bg, 0.42 * (1 - z / 9) ** 1.3),
    ));
  /* from back to front: an atom, then its bonds to atoms further in front */
  for (let i = 0; i < n; i++) {
    const [x, y, z, e] = d.a.slice(4 * i, 4 * i + 4);
    const s = ball(cache, d.e[e], z, R[e], bg);
    g.drawImage(s, X(x) - R[e] - 1, Y(y) - R[e] - 1);
    for (const j of near[i]) {
      const [u, v, w, f] = d.a.slice(4 * j, 4 * j + 4);
      const L = Math.hypot(u - x, v - y) || 1;
      const t = Math.min(0.5, (0.55 * R[e]) / (k * L));
      const mx = (x + u) / 2;
      const my = (y + v) / 2;
      g.lineWidth = Math.max(dpr, 20 * k * 0.19);
      for (const [a, b, p, q, col] of [
        [mx, my, u, v, color(f, w)],
        [x + t * (u - x), y + t * (v - y), mx, my, color(e, z)],
      ]) {
        g.strokeStyle = col;
        g.beginPath();
        g.moveTo(X(a), Y(b));
        g.lineTo(X(p), Y(q));
        g.stroke();
      }
    }
  }
}
window.addEventListener('themechange', () => document.querySelectorAll('.crystal').forEach(paintCrystal));

/* a small picture of a tunnelling microscope. q: cell in the plane (A), n x n points from 0 to 9 */
function paintRelief(c) {
  const q = c.relief;
  const f = Float32Array.from(q.z, Number);
  const [a, b] = q.cell;
  const d = a[0] * b[1] - a[1] * b[0];
  const g = c.getContext('2d');
  const im = g.createImageData(c.width, c.height);
  for (let j = 0; j < c.height; j++)
    for (let i = 0; i < c.width; i++) {
      const X = (15 * i) / c.width;
      const Y = (15 * (c.height - j)) / c.width;
      const z = periodic(f, [q.n, q.n], (X * b[1] - Y * b[0]) / d, (Y * a[0] - X * a[1]) / d);
      im.data.set([...glow(z / 9), 255], 4 * (j * c.width + i));
    }
  g.putImageData(im, 0, 0);
}
/* a map of numbers from 0 to 100, its first row at the bottom */
function paintMap(c) {
  const g = c.getContext('2d');
  const im = g.createImageData(c.width, c.height);
  c.map.forEach((row, j) =>
    row.forEach((z, i) => im.data.set([...ramp(z / 100), 255], 4 * ((c.height - 1 - j) * c.width + i))),
  );
  g.putImageData(im, 0, 0);
}
window.addEventListener('themechange', () => {
  document.querySelectorAll('.reliefshot').forEach(paintRelief);
  document.querySelectorAll('.mapshot').forEach(paintMap);
});

let FADES = 0;
/* the main curve of a finished run; coordinates run from 0 to 1000 */
export function miniature(p) {
  if (p.relief) {
    const c = h('canvas.reliefshot', { width: 180, height: 120, 'aria-hidden': 'true' });
    c.relief = p.relief;
    paintRelief(c);
    return c;
  }
  if (p.map) {
    const [n, m] = [p.map[0].length, p.map.length];
    const c = h('canvas.mapshot', { width: n, height: m, 'aria-hidden': 'true' });
    c.map = p.map;
    paintMap(c);
    return c;
  }
  const s = h('svg', {
    viewBox: '0 0 1000 1000',
    preserveAspectRatio: 'none',
    'aria-hidden': 'true',
    class: p.dots ? 'mini dotted' : 'mini',
  });
  if (p.gap != null) {
    /* the gap is drawn to scale, 0.16 of the height for 1 eV; with levels inside it always takes 0.4 */
    const half = p.levels.length ? 200 : Math.min(400, 80 * p.gap);
    const y = e => 500 + half - (2 * half * e) / p.gap;
    const fade = (cls, up) => {
      const id = `fade${++FADES}`;
      const stop = (offset, opacity) =>
        h('stop', { offset, 'stop-color': `var(--${cls})`, 'stop-opacity': opacity });
      return [
        h('linearGradient', { id, x1: 0, x2: 0, y1: +up, y2: +!up }, stop(0, 1), stop(1, 0.12)),
        h('rect', {
          x: 0,
          width: 1000,
          y: up ? 0 : 500 + half,
          height: 500 - half,
          style: { fill: `url(#${id})` },
        }),
      ];
    };
    s.append(
      ...fade('filled', false),
      ...fade('empty', true),
      ...p.levels.map(e => h('path', { d: `M250 ${y(e)}H750` })),
    );
    return s;
  }
  const line = q => {
    let t = '';
    for (let i = 0; i < q.length; i += 2) t += `${i ? 'L' : 'M'}${q[i]} ${q[i + 1]}`;
    return t;
  };
  for (const [key, cls] of [
    ['line', 'line'],
    ['filled', 'filled'],
    ['empty', 'empty_'],
  ])
    for (const q of p[key] || []) {
      if (!q.length) continue;
      if (p.area)
        s.append(h('path', { class: 'fill ' + cls, d: `${line(q)}L${q[q.length - 2]} 1000L${q[0]} 1000Z` }));
      s.append(h('path', { class: cls, d: line(q) }));
      if (p.dots)
        s.append(h('path', { class: 'dots ' + cls, d: line(q).replace(/[ML]([-\d]+ [-\d]+)/g, 'M$1h0') }));
    }
  return s;
}
/* picture of a run: its result, or its crystal while there is none */
export const runPicture = j =>
  h('div.shot', j.picture ? miniature(j.picture) : crystal('job:' + j.id, j.formula));
/* filled states, gap to scale (10 eV fill the line), empty states */
export const gapLine = g =>
  h(
    'div.gapline',
    { title: `${fmt(g, 3)} eV between filled (blue) and empty (orange) states` },
    h('i'),
    h('i', { style: { marginLeft: Math.min(70, 7 * g) + '%' } }),
  );

/* a periodic grid f[x][y] in one array at any place (fractions), smooth between its points (Catmull-Rom) */
export function periodic(f, [n, m], x, y) {
  const u = (x - Math.floor(x)) * n;
  const v = (y - Math.floor(y)) * m;
  const i = Math.floor(u);
  const j = Math.floor(v);
  const w = t => [
    0.5 * t * (t * (2 - t) - 1),
    0.5 * (t * t * (3 * t - 5) + 2),
    0.5 * t * (t * (4 - 3 * t) + 1),
    0.5 * t * t * (t - 1),
  ];
  const a = w(u - i);
  const b = w(v - j);
  let s = 0;
  for (let p = 0; p < 4; p++) {
    const row = ((i + p - 1 + n) % n) * m;
    for (let q = 0; q < 4; q++) s += a[p] * b[q] * f[row + ((j + q - 1 + m) % m)];
  }
  return s;
}
