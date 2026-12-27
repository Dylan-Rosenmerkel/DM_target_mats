/* Which way electrons turn and where their spins point: the bands above a plane of momenta, coloured by their Berry curvature or spin.
   The numbers come from berry.py. */
import { api, follower, later } from './api.js';
import { TICK } from './bands.js';
import { FLAT, shorts, zoneFrame } from './bodies.js';
import { chart } from './charts.js';
import { isDark, LESS, MORE, rgb } from './colors.js';
import { into, toast } from './dialogs.js';
import { clear, h } from './dom.js';
import { field, seg, slider } from './fields.js';
import { more } from './pieces.js';
import { rampKey, readable, stage } from './stage.js';
import { fmt } from './text.js';
import { V } from './vectors.js';
import { pinned } from './viewer.js';

/* from -1 to 1: orange, grey, blue. The middle is no colour, because it means none */
export function twoWays(t) {
  const [low, mid, high] = [LESS, isDark() ? '#4a5159' : '#e3e5e8', MORE].map(rgb);
  const u = Math.min(1, Math.abs(t));
  return mid.map((m, i) => m + u * ((t < 0 ? low : high)[i] - m));
}
export const byte = c => c.map(x => 255 * x);

/* every corner of the triangles from the points of the plane, which come once each. n: numbers per point */
function atCorners(corners, x, n = 1) {
  const out = new Float32Array(n * corners.length);
  corners.forEach((p, a) => {
    for (let c = 0; c < n; c++) out[n * a + c] = x[n * p + c];
  });
  return out;
}

/* points spread evenly over the plane, about `most` of them: where an arrow stands */
function spread(K, most) {
  const n = K.length / 3;
  const low = [0, 1, 2].map(c => Math.min(...Array.from({ length: n }, (_, a) => K[3 * a + c])));
  const high = [0, 1, 2].map(c => Math.max(...Array.from({ length: n }, (_, a) => K[3 * a + c])));
  const [w, t] = [0, 1, 2].map(c => high[c] - low[c]).sort((p, q) => q - p);
  const step = Math.sqrt((w * t) / most);
  const seen = new Map();
  for (let a = 0; a < n; a++) {
    const cell = [0, 1, 2].map(c => Math.round((K[3 * a + c] - low[c]) / step));
    const off = Math.hypot(...cell.map((m, c) => K[3 * a + c] - low[c] - m * step));
    const old = seen.get(cell.join());
    if (!old || off < old.off) seen.set(cell.join(), { a, off });
  }
  return [...seen.values()].map(q => q.a);
}

/* alone: the picture and its key, without the choices */
export function curvedView(first, d, alone) {
  const id = encodeURIComponent(d.job.id);
  const v = stage({ radius: 1.3, look: [1, -0.75, 0.5], up: [0, 0, 1] });
  const name = pinned(v);
  const list = h('div.sheets');
  const key = h('div');
  const said = h('p.small');
  let b = first;
  let parts = [];
  const spins = b.bands.some(x => x.s);
  let kind = 'W';
  const AXIS = { x: 0, y: 1, z: 2 };
  const shown = new Set();
  /* the bands that matter: next to the gap, both spins; of a metal all that cross the Fermi level */
  const start = () => {
    shown.clear();
    const near = b.metal
      ? b.bands
      : [
          ...b.bands.filter(x => x.filled).slice(b.per_band === 1 ? -2 : -1),
          ...b.bands.filter(x => !x.filled).slice(0, b.per_band === 1 ? 2 : 1),
        ];
    near.forEach(x => shown.add(x.band));
  };
  const draw = () => {
    const [i, j] = FLAT[b.axis];
    const across = AXIS[b.axis];
    const on = b.bands.filter(x => shown.has(x.band));
    const wide = Math.max(...b.outline.map(p => Math.hypot(p[i], p[j])));
    const low = Math.min(...on.map(x => x.low), 0);
    const high = Math.max(...on.map(x => x.high), 0);
    const tall = 1.5 / Math.max(high - low, 0.05);
    const up = e => (e - (high + low) / 2) * tall;
    const flat = p => [p[i] / wide, p[j] / wide];
    const once = shorts(b.k);
    const K = atCorners(b.corners, once, 3);
    const n = b.corners.length;
    const value = on.map(x => shorts(x[kind]).filter((_, a) => a % 3 === across));
    /* two bands that nearly touch have a spike of thousands there, beside which everything else would look like nothing */
    const most = value
      .map(y => Array.from(y, Math.abs).sort((p, q) => p - q)[Math.floor(0.99 * y.length)])
      .filter(q => q > 0.05);
    const top = kind === 's' || !most.length ? 1 : Math.min(...most);
    v.heads = [];
    const arrows = [];
    parts = on.map((x, m) => {
      const e = atCorners(b.corners, shorts(x.e));
      const g = atCorners(b.corners, shorts(x.g), 3);
      const y = atCorners(b.corners, value[m]);
      const pos = new Float32Array(3 * n);
      const nor = new Float32Array(3 * n);
      const colors = new Float32Array(3 * n);
      for (let a = 0; a < n; a++) {
        pos.set([K[3 * a + i] / wide, K[3 * a + j] / wide, up(e[a])], 3 * a);
        nor.set(V.norm([-g[3 * a + i] * tall * wide, -g[3 * a + j] * tall * wide, 1]), 3 * a);
        colors.set(twoWays(y[a] / top), 3 * a);
      }
      if (kind === 's') {
        const s = shorts(x.s);
        const E = shorts(x.e);
        const ink = rgb(isDark() ? '#f1f3f5' : '#22303d');
        for (const a of spread(once, 110)) {
          const w = [s[3 * a + i], s[3 * a + j], s[3 * a + across]];
          if (Math.hypot(...w) < 0.1) continue;
          const p = [once[3 * a + i] / wide, once[3 * a + j] / wide, up(E[a])];
          const tip = V.add(p, V.mul(w, 0.085));
          const neck = V.add(p, V.mul(w, 0.02));
          arrows.push([V.add(p, V.mul(w, -0.085)), neck, 0.006, ink]);
          v.heads.push([neck, tip, 0.02, ink]);
        }
      }
      return {
        pos,
        nor,
        colors,
        alpha: 1,
        say: a => {
          const k = [0, 1, 2].map(c => K[3 * a + c].toFixed(3));
          const what = kind === 's' ? `spin along ${b.axis} ${fmt(y[a], 2)}` : `curvature ${fmt(y[a], 3)} Å²`;
          return `Band ${x.band + 1}: ${fmt(e[a], 4)} eV, ${what} at k = (${k.join(', ')}) 1/Å`;
        },
      };
    });
    v.meshes = parts;
    const box = zoneFrame(b, low, high, flat, up, b.metal ? 'Fermi level' : '0');
    v.shafts = [...box.shafts, ...arrows];
    name(box.names);
    v.info.textContent = '';
    clear(
      list,
      b.bands.map(x =>
        h(
          'button',
          {
            type: 'button',
            'aria-pressed': String(shown.has(x.band)),
            onclick: () => {
              if (shown.has(x.band) && shown.size > 1) shown.delete(x.band);
              else shown.add(x.band);
              draw();
            },
          },
          h('span', `Band ${x.band + 1}`),
          h(
            'span.muted',
            `${x.filled === null ? '' : x.filled ? 'filled, ' : 'empty, '}${fmt(x.low, 3)} to ${fmt(x.high, 3)} eV`,
          ),
        ),
      ),
    );
    const colour = t => byte(twoWays(2 * t - 1));
    clear(
      key,
      kind === 's'
        ? rampKey(`down (−${b.axis})`, `up (+${b.axis})`, colour)
        : rampKey(`−${fmt(top, 3)} Å² or beyond`, `+${fmt(top, 3)} Å² or beyond`, colour),
    );
    said.textContent =
      kind === 's'
        ? `Each arrow is the spin of the state it stands on. The colour repeats its part along ${b.axis}; grey bands have a spin that lies in the plane, or both spins at once.`
        : 'In an electric field, electrons of orange regions drift to one side, those of blue regions to the other. Grey: straight on.';
  };
  const load = follower(
    (axis, at) => api(`curved?id=${id}&axis=${axis}&at=${at}`),
    x => {
      if (x.broken) return toast(x.broken);
      b = x;
      return draw();
    },
  );
  const cut = slider(
    0,
    later(at => load(b.axis, at), 60),
    { min: 0, max: 0.98, step: 0.02, 'aria-label': 'Height of the plane' },
  );
  start();
  draw();
  readable(v, () => parts);
  if (alone) return h('div', v.el, key);
  return h(
    'div.grid.view',
    v.el,
    h(
      'div.gap',
      spins &&
        seg(
          [
            ['W', 'Curvature'],
            ['s', 'Spin'],
          ],
          kind,
          x => {
            kind = x;
            draw();
          },
          'Colour of the bands',
        ),
      key,
      said,
      b.axes.length > 1 && [
        field(
          'Plane across',
          seg(
            b.axes.map(a => [a, h('span', 'k', h('sub', a))]),
            b.axis,
            a => load(a, cut.value),
            'Plane across',
          ),
        ),
        field('Move the plane away from Γ', cut),
      ],
      more('Choose bands', 'press to show or hide', () => list),
      h('p.muted.small', 'Click a sheet to read it.'),
    ),
  );
}

/* the curvature of all filled states along the band path */
function curvatureLine(x, id) {
  const p = x.path;
  const ticks = p.ticks.map(([a, t]) => [a, TICK[t.replace('-', '')] || t.replace('-', '−')]);
  const names = x.layer ? ['All filled states'] : ['Along x', 'Along y', 'Along z'];
  return chart({
    series: names.map((label, i) => ({
      name: label,
      x: p.x,
      y: x.layer ? p.W : p.W.map(w => w[i]),
      slot: i,
      width: 2,
    })),
    x: { label: 'Momentum', ticks, lim: [p.x[0], p.x[p.x.length - 1]] },
    y: { label: 'Berry curvature (Å²)' },
    vlines: ticks.map(([a]) => ({ x: a })),
    hlines: [{ y: 0 }],
    read: 'How strongly an electric field pushes the filled electrons sideways, added over all filled bands, along the same path as the band structure. A peak marks a momentum where a filled and an empty band come close. The sign says to which side.',
    file: id + '-curvature',
    height: 260,
  });
}

/* how a Hall conductivity changes with the filling */
function hallLine(x, h_, spin, id) {
  const unit = (spin ? '(ħ/e) ' : '') + h_.unit;
  const names = spin
    ? ['Spin x, current y, field z', 'Spin y, current z, field x', 'Spin z, current x, field y']
    : ['Current y, field z', 'Current z, field x', 'Current x, field y'];
  const top = Math.max(...h_.y.flat().map(Math.abs), 1e-9);
  const size = (x.normal || [0, 0, 1]).map(Math.abs);
  const within = size.indexOf(Math.max(...size)); // the pair of axes within a layer
  /* directions that are equal by symmetry, or none at all, need no line of their own */
  const own = [2, 1, 0].filter((c, m, all) => {
    const line = h_.y.map(y => y[c]);
    if (x.layer) return c === within;
    if (Math.max(...line.map(Math.abs)) < 0.01 * top) return c === 2;
    return !all.slice(0, m).some(o => Math.max(...h_.y.map((y, i) => Math.abs(y[o] - line[i]))) < 0.05 * top);
  });
  return chart({
    series: own.map(c => ({ name: names[c], x: h_.E, y: h_.y.map(y => y[c]), slot: 2 - c, width: 2 })),
    x: { label: x.metal ? 'Fermi level, moved by (eV)' : 'Fermi level above the filled states (eV)' },
    y: { label: `${spin ? 'Spin Hall' : 'Hall'} conductivity (${unit})` },
    vlines: x.metal ? [{ x: 0, label: 'as it is' }] : [{ x: 0 }, { x: x.gap }],
    hlines: [{ y: 0 }],
    read: spin
      ? 'A field pushes electrons of opposite spin to opposite sides: spin flows across, but no charge. The line shows how large this current is if doping or a gate moves the Fermi level there. Between the two vertical lines lies the gap.'
      : 'The current that flows across an electric field without any magnetic field, because the crystal is a magnet itself. The line shows how it changes if doping or a gate moves the Fermi level.',
    file: `${id}-${spin ? 'spin-' : ''}hall`,
    height: 280,
  });
}

export function berryView(d) {
  const x = d.extra.berry;
  const { id } = d.job;
  const box = h('div');
  if (!x.none) into(box, async () => curvedView(await api(`curved?id=${encodeURIComponent(id)}`), d));
  return h(
    'div.gap',
    x.none ? null : box,
    x.path && more('Curvature along the band path', 'where it is concentrated', () => curvatureLine(x, id)),
    x.hall && hallLine(x, x.hall, false, id),
    x.spin_hall &&
      (x.none
        ? hallLine(x, x.spin_hall, true, id)
        : more('Spin current across a field', 'and how it changes with doping', () =>
            hallLine(x, x.spin_hall, true, id),
          )),
  );
}
