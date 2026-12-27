/* What the three-dimensional pictures share: the stage with its hint, the key of the colours, a spot on it. */
import { ramp } from './colors.js';
import { h } from './dom.js';
import { Viewer } from './viewer.js';

/* a viewer without a crystal. o: radius of what it shows, look: from where, up, height */
export function stage(o) {
  const v = new Viewer({ bare: true, height: o.height || 420 });
  Object.assign(v, { data: { atoms: [], bonds: [], nocell: true }, sph: [], sticks: [], edges: [] });
  v.center = [0, 0, 0];
  v.radius = o.radius;
  v.first = null;
  v.look(o.look || [1, 0.7, 0.55], o.up);
  requestAnimationFrame(() => v.draw());
  return v;
}

/* a click on a body reads the corner nearest to the pointer that faces the reader. parts(): [{pos, say(i)}] */
export function readable(v, parts) {
  v.click = e => {
    const r = v.canvas.getBoundingClientRect();
    const x = e.clientX - r.left;
    const y = e.clientY - r.top;
    let best = null;
    for (const q of parts())
      for (let i = 0; i < q.pos.length; i += 3) {
        const p = v.project([q.pos[i], q.pos[i + 1], q.pos[i + 2]]);
        const d = Math.hypot(p[0] - x, p[1] - y);
        /* among the corners under the pointer the front one, else the nearest */
        if (d < 14 && (!best || p[2] - d * v.radius * 0.01 > best.z))
          best = { z: p[2] - d * v.radius * 0.01, q, i: i / 3 };
      }
    v.info.textContent = best ? best.q.say(best.i) : '';
  };
}

/* the key of a colour ramp */
export function rampKey(low, high, colour = t => ramp(0.1 + 0.9 * t)) {
  const key = h(
    'div',
    h('div.scale', {
      style: {
        background: `linear-gradient(90deg, ${[0, 0.25, 0.5, 0.75, 1].map(t => `rgb(${colour(t).map(Math.round)})`)})`,
      },
    }),
    h('div.ends', h('span', low), h('span', high)),
  );
  key.ramp = [low, high, colour]; // for the picture that a map saves
  return key;
}

export const spot = (color, ...t) => h('span.spot', h('i', { style: { background: color } }), t);
