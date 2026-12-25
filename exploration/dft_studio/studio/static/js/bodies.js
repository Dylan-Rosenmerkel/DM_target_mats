/* Results as bodies to turn with the mouse: stiffness and sound by direction, the bands above a plane of momenta, surfaces of one energy, cuts through a
   density. Built on the crystal viewer; the numbers come from stiffness.py and valleys.py. */
'use strict';
const BELOW = '#257de0'; // filled
const ABOVE = '#f47230'; // empty
const MORE = '#257de0'; // above zero, in every picture of a quantity with a sign: electrons gained, spin up
const LESS = '#f47230'; // below zero

/* numbers as valleys._short packs them */
function shorts(q) {
  return Float32Array.from(new Int16Array(bytes(q.data)), x => (x * q.top) / 32767);
}

/* a viewer without a crystal. o: radius of what it shows, look: from where, up, height */
function stage(o) {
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
function readable(v, parts) {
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
function rampKey(low, high, colour = t => ramp(0.1 + 0.9 * t)) {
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

const spot = (color, ...t) => h('span.spot', h('i', { style: { background: color } }), t);

const slider = (value, on, a) =>
  h('input', { type: 'range', ...a, value, oninput: e => on(+e.target.value) });

/* ---------------------------------------------------------------- stiffness */
function stiffnessView(b) {
  const C = b.axes.map(V.norm);
  const v = stage({ radius: 1.55, look: [1, 0.55, 0.42] });
  const name = pinned(v);
  const side = h('div.gap');
  let kind = b.kinds[0];
  let body = null;
  const at = (i, j) => {
    const t = (Math.PI * i) / b.rings;
    const p = (2 * Math.PI * j) / b.steps;
    return [Math.sin(t) * Math.cos(p), Math.sin(t) * Math.sin(p), Math.cos(t)];
  };
  const draw = () => {
    const { low, high } = kind;
    const even = high.value - low.value < 0.01 * high.value;
    const P = [];
    for (let i = 0; i <= b.rings; i++)
      for (let j = 0; j <= b.steps; j++) P.push(V.mul(at(i, j), kind.values[i][j] / high.value));
    const row = b.steps + 1;
    /* the normal of a corner is that of the surface through its four neighbours; at the poles it is the axis */
    const N = P.map((p, n) => {
      const i = Math.floor(n / row);
      const j = n % row;
      if (i === 0 || i === b.rings) return [0, 0, i ? -1 : 1];
      const u = V.sub(P[n + row], P[n - row]);
      const w = V.sub(P[i * row + ((j + 1) % b.steps)], P[i * row + ((j + b.steps - 1) % b.steps)]);
      return V.norm(V.cross(u, w));
    });
    const pos = [];
    const nor = [];
    const colors = [];
    const which = [];
    const corner = n => {
      pos.push(...P[n]);
      nor.push(...N[n]);
      which.push(n);
      const x = kind.values[Math.floor(n / row)][n % row];
      const t = even ? 0.5 : (x - low.value) / (high.value - low.value);
      colors.push(...ramp(0.1 + 0.9 * t).map(c => c / 255));
    };
    for (let i = 0; i < b.rings; i++)
      for (let j = 0; j < b.steps; j++) {
        const n = i * row + j;
        [n, n + row, n + row + 1, n, n + row + 1, n + 1].forEach(corner);
      }
    body = {
      pos: new Float32Array(pos),
      nor: new Float32Array(nor),
      colors: new Float32Array(colors),
      alpha: 1,
      say: i => {
        const n = which[i];
        const u = V.norm(P[n]);
        return `${fmt(kind.values[Math.floor(n / row)][n % row], 4)} ${unit(kind.unit)} along (${u.map(x => x.toFixed(2)).join(', ')})`;
      },
    };
    v.meshes = [body];
    const line = isDark() ? '#aab4bf' : '#5c6670';
    v.shafts = C.map(c => [V.mul(c, -1.18), V.mul(c, 1.3), 0.008, rgb(line)]);
    v.heads = C.map(c => [V.mul(c, 1.3), V.mul(c, 1.39), 0.028, rgb(line)]);
    name(['a', 'b', 'c'].map((t, i) => [t, V.mul(C[i], 1.46)]));
    v.info.textContent = '';
    clear(
      side,
      field(
        'Show',
        select(
          b.kinds.map(k => [k.id, k.name]),
          kind.id,
          x => {
            kind = b.kinds.find(k => k.id === x);
            draw();
          },
        ),
      ),
      h('p.muted.small', kind.text),
      even
        ? h('p', `The same in every direction: ${fmt(high.value, 4)} ${unit(kind.unit)}.`)
        : [
            rampKey(`${fmt(low.value, 4)} ${unit(kind.unit)}`, `${fmt(high.value, 4)} ${unit(kind.unit)}`),
            h(
              'p.small',
              `Most along ${high.along}, least along ${low.along}: a factor ${fmt(high.value / low.value, 3)}. Directions equal by symmetry have the same value.`,
            ),
          ],
      h(
        'p.muted.small',
        'The distance from the centre to the surface is the value in that direction. a, b, c are the edges of the conventional cell. Click the body to read a value.',
      ),
    );
  };
  draw();
  readable(v, () => [body]);
  return h('div.grid.view', v.el, side);
}

/* ---------------------------------------------------------------- bands */
/* lines of equal energy on triangles pos with energies e, a little above and below the surface so that both sides show them */
function contours(pos, e, step, lift) {
  const out = [];
  for (let t = 0; t < e.length; t += 3) {
    const y = [e[t], e[t + 1], e[t + 2]];
    const low = Math.min(...y);
    const high = Math.max(...y);
    for (let n = Math.ceil(low / step); n * step < high; n++) {
      const cut = [];
      for (let i = 0; i < 3; i++) {
        const j = (i + 1) % 3;
        const f = (n * step - y[i]) / (y[j] - y[i]);
        if (y[i] !== y[j] && f >= 0 && f < 1) {
          const p = 3 * (t + i);
          const q = 3 * (t + j);
          cut.push([0, 1, 2].map(k => pos[p + k] + f * (pos[q + k] - pos[p + k])));
        }
      }
      if (cut.length === 2) out.push([cut[0], cut[1], lift]);
    }
  }
  return out;
}

const bandName = (b, spins) => `Band ${b.band + 1}${spins === 2 ? (b.spin ? ' ↓' : ' ↑') : ''}`;

/* bands above a plane of momenta: the plane lies flat, the energy points up. This says which momenta run along x and y of the picture */
const FLAT = { x: [1, 2], y: [2, 0], z: [0, 1] };

/* the box around such bands. b: answer of valleys.landscape(); flat(k), up(E): places in the picture; zero: name of the energy 0
   -> {shafts, names} */
function zoneFrame(b, low, high, flat, up, zero) {
  const frame = rgb(isDark() ? '#7d8792' : '#8d97a3');
  const crosses = low < 0 && high > 0;
  const floor = up(low) - 0.12;
  const level = (z, r) =>
    b.outline.map((p, a) => [[...flat(p), z], [...flat(b.outline[(a + 1) % b.outline.length]), z], r, frame]);
  const corners = e => b.outline.map(p => [...flat(p), up(e)]);
  return {
    shafts: [
      ...level(floor, 0.007),
      ...(crosses ? level(up(0), 0.004) : []),
      ...b.outline.map(p => [[...flat(p), floor], [...flat(p), up(high)], 0.003, frame]),
    ],
    names: [
      ...Object.entries(b.points).map(([k, p]) => [k === 'G' ? 'Γ' : k, [...flat(p), floor]]),
      ...[high, low].filter(e => e).map(e => [`${fmt(e, 3)} eV`, corners(e)]),
      ...(crosses ? [[zero, corners(0)]] : []),
    ],
  };
}

function landscapeView(first, d) {
  const id = encodeURIComponent(d.job.id);
  const v = stage({ radius: 1.3, look: [1, -0.75, 0.42], up: [0, 0, 1] });
  const name = pinned(v);
  const side = h('div.gap');
  const list = h('div.sheets');
  const height = h('span.muted.small');
  let b = first;
  let lines = true;
  let parts = [];
  /* at first the two highest filled and the two lowest empty bands of an insulator, all of a metal */
  const shown = new Set();
  const start = () => {
    shown.clear();
    const F = b.bands.filter(x => x.filled);
    const E = b.bands.filter(x => x.filled === false);
    const top = b.spins * 2;
    const near = b.metal
      ? b.bands
      : [
          ...F.sort((p, q) => q.high - p.high).slice(0, top),
          ...E.sort((p, q) => p.low - q.low).slice(0, top),
        ];
    near.forEach(x => shown.add(`${x.band},${x.spin}`));
  };
  const draw = () => {
    const [i, j] = FLAT[b.axis];
    const on = b.bands.filter(x => shown.has(`${x.band},${x.spin}`));
    const wide = Math.max(...b.outline.map(p => Math.hypot(p[i], p[j])));
    const low = Math.min(...on.map(x => x.low), 0);
    const high = Math.max(...on.map(x => x.high), 0);
    const tall = 1.5 / Math.max(high - low, 0.05);
    const up = e => (e - (high + low) / 2) * tall;
    const flat = p => [p[i] / wide, p[j] / wide];
    const K = shorts(b.k);
    const n = K.length / 3;
    const step = niceStep((high - low) / 14);
    parts = on.map(x => {
      const e = shorts(x.e);
      const g = shorts(x.g);
      const pos = new Float32Array(3 * n);
      const nor = new Float32Array(3 * n);
      for (let a = 0; a < n; a++) {
        pos.set([K[3 * a + i] / wide, K[3 * a + j] / wide, up(e[a])], 3 * a);
        nor.set(V.norm([-g[3 * a + i] * tall * wide, -g[3 * a + j] * tall * wide, 1]), 3 * a);
      }
      const q = { pos, nor, alpha: 1 };
      if (x.filled === null) {
        q.colors = new Float32Array(3 * n);
        for (let a = 0; a < n; a++) q.colors.set(rgb(e[a] < 0 ? BELOW : ABOVE), 3 * a);
      } else q.color = rgb(x.filled ? BELOW : ABOVE);
      q.e = e;
      q.say = a => {
        const k = [0, 1, 2].map(c => K[3 * a + c].toFixed(3));
        return `${bandName(x, b.spins)}: ${fmt(e[a], 4)} eV at k = (${k.join(', ')}) 1/Å`;
      };
      return q;
    });
    v.meshes = parts;
    const ink = rgb(isDark() ? '#10151b' : '#17324f');
    v.rims = lines ? parts.flatMap(q => contours(q.pos, q.e, step, 0.0028).map(c => [...c, ink])) : [];
    const box = zoneFrame(b, low, high, flat, up, b.metal ? 'Fermi level' : '0');
    v.shafts = box.shafts;
    name(box.names);
    v.info.textContent = '';
    clear(
      list,
      b.bands.map(x => {
        const key = `${x.band},${x.spin}`;
        const color = x.filled === null ? 'var(--ink3)' : x.filled ? BELOW : ABOVE;
        return h(
          'button',
          {
            type: 'button',
            'aria-pressed': String(shown.has(key)),
            onclick: () => {
              if (shown.has(key) && shown.size > 1) shown.delete(key);
              else shown.add(key);
              draw();
            },
          },
          h('i', { style: { background: color } }),
          h('span', bandName(x, b.spins)),
          h('span.muted', `${fmt(x.low, 3)} to ${fmt(x.high, 3)} eV`),
        );
      }),
    );
    height.textContent = `Lines every ${fmt(step, 2)} eV.`;
  };
  const load = follower(
    (axis, at) => api(`landscape?id=${id}&axis=${axis}&at=${at}`),
    x => {
      if (x.broken) return toast(x.broken);
      b = x;
      return draw();
    },
  );
  const move = later(at => load(b.axis, at), 60);
  const cut = slider(0, move, { min: 0, max: 0.98, step: 0.02, 'aria-label': 'Height of the plane' });
  start();
  draw();
  readable(v, () => parts);
  clear(
    side,
    h(
      'p.small',
      b.metal
        ? 'Each sheet is one band: the energy above every momentum of a plane through the centre Γ. Where a sheet passes the Fermi level lies the Fermi surface.'
        : 'Each sheet is one band: the energy above every momentum of a plane through the centre Γ. Electrons fill the lower sheets; the space between is the gap.',
    ),
    h('div.spots', spot(BELOW, 'filled'), spot(ABOVE, 'empty')),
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
    check('Lines of equal energy', lines, x => {
      lines = x;
      draw();
    }),
    height,
    h('p.muted.small', 'Click a sheet to read its energy.'),
  );
  return h('div.grid.view', v.el, side);
}

/* 1, 2 or 5 times a power of ten, not below x */
function niceStep(x) {
  const p = 10 ** Math.floor(Math.log10(x));
  return p * [1, 2, 5, 10].find(m => m * p >= x * 0.999);
}

/* where the first electrons and holes sit: surfaces of one energy just inside the bands */
function pocketsView(first, d) {
  const mesh = q => ({
    ...fermiSheet(q, first.size),
    color: rgb(q.filled ? BELOW : ABOVE),
    alpha: 1,
  });
  const on = { true: true, false: true };
  let b = first;
  const v = bzView(b.zone, { height: 420, meshes: [] });
  const said = h('p.small');
  const draw = () => {
    v.meshes = b.sheets.filter(q => on[q.filled]).map(mesh);
    const share = f => b.sheets.filter(q => q.filled === f).reduce((s, q) => s + (q.share * 2) / b.spins, 0);
    const part = x => (x < 1e-4 ? 'less than 0.01' : fmt(100 * x, 2));
    said.textContent = `Within ${fmt(b.x, 3)} eV of the edge lie ${part(share(false))} % of the momenta for electrons and ${part(share(true))} % for holes (summed over the bands).`;
    v.draw();
  };
  const load = follower(
    x => api(`pockets?id=${encodeURIComponent(d.job.id)}&x=${x}`),
    r => {
      if (r.broken) return toast(r.broken);
      b = r;
      return draw();
    },
  );
  const move = later(load, 60);
  draw();
  const toggle = (f, color, t) =>
    check(spot(color, t), true, x => {
      on[f] = x;
      draw();
    });
  return h(
    'div.grid.view',
    v.el,
    h(
      'div.gap',
      h(
        'p.small',
        'The first electrons put into a semiconductor collect in the valleys of the lowest empty band, the first holes on the hills of the highest filled one. The surfaces enclose all momenta up to the energy you choose. Long shapes mean a heavy mass along their axis.',
      ),
      toggle(false, ABOVE, 'Electrons'),
      toggle(true, BELOW, 'Holes'),
      field(
        'Distance from the band edge (eV)',
        slider(first.x, move, {
          min: 0.02,
          max: 1.5,
          step: 0.02,
          'aria-label': 'Distance from the band edge',
        }),
      ),
      said,
      h(
        'p.muted.small',
        `From bands on a ${b.grid.join(' × ')} grid, interpolated. Pockets smaller than the steps of that grid are blurred.`,
      ),
    ),
  );
}

/* the section of a run page */
function zoneBody(d) {
  const { metal } = d.extra.zone;
  const id = encodeURIComponent(d.job.id);
  const box = h('div');
  const show_ = kind =>
    into(box, async () =>
      kind === 'pockets'
        ? pocketsView(await api(`pockets?id=${id}`), d)
        : landscapeView(await api(`landscape?id=${id}`), d),
    );
  show_('landscape');
  return h(
    'div.gap',
    !metal &&
      seg(
        [
          ['landscape', 'Landscape'],
          ['pockets', 'Valleys'],
        ],
        'landscape',
        show_,
        'View',
      ),
    box,
  );
}

/* ---------------------------------------------------------------- density */
/* a plane through a density on a grid, coloured by its value. cell: the box of the grid; along: 0, 1, 2; at: 0 to 1 */
function cutMesh(D, G, cell, along, at) {
  const N = G.shape;
  const wrap = G.periodic !== false;
  const [i, j] = [0, 1, 2].filter(a => a !== along);
  const across = Math.min(at, 0.9999) * (wrap ? N[along] : N[along] - 1) || 0;
  const n0 = Math.floor(across);
  const f = across - n0;
  const value = (a, b) => {
    const at_ = n => {
      const q = [0, 0, 0];
      q[along] = n % N[along];
      q[i] = a % N[i];
      q[j] = b % N[j];
      return D[(q[0] * N[1] + q[1]) * N[2] + q[2]];
    };
    return (1 - f) * at_(n0) + f * at_(n0 + 1);
  };
  const steps = a => (wrap ? N[a] : N[a] - 1);
  const [A, B] = [steps(i), steps(j)];
  const origin = G.origin || [0, 0, 0];
  const place = (a, b) => {
    const q = [0, 0, 0];
    q[along] = at;
    q[i] = a / A;
    q[j] = b / B;
    return V.add(origin, V.frac(q, cell));
  };
  const values = [];
  const P = [];
  for (let a = 0; a <= A; a++)
    for (let b = 0; b <= B; b++) {
      values.push(value(a, b));
      P.push(place(a, b));
    }
  const which = [];
  for (let a = 0; a < A; a++)
    for (let b = 0; b < B; b++) {
      const n = a * (B + 1) + b;
      which.push(n, n + B + 1, n + B + 2, n, n + B + 2, n + 1);
    }
  const u = V.norm(V.cross(cell[i], cell[j]));
  const pos = new Float32Array(3 * which.length);
  const nor = new Float32Array(3 * which.length);
  which.forEach((n, k) => {
    pos.set(P[n], 3 * k);
    nor.set(u, 3 * k);
  });
  return { pos, nor, values: which.map(n => values[n]) };
}

/* the largest value a cut shows with its own colour: near a nucleus a density rises far above all the rest */
function ceiling(D) {
  const x = Float32Array.from(D, Math.abs).sort();
  return x[Math.floor(0.985 * (x.length - 1))] || x[x.length - 1] || 1;
}
/* towards blue for positive, orange for negative values */
const signed = t => {
  const mid = isDark() ? [0.2, 0.22, 0.25] : [0.95, 0.95, 0.94];
  const end = rgb(t < 0 ? LESS : MORE);
  const w = Math.min(1, Math.abs(t));
  return mid.map((m, k) => m + w * (end[k] - m));
};
function painted(q, top, both) {
  const colors = new Float32Array(3 * q.values.length);
  q.values.forEach((x, k) =>
    colors.set(both ? signed(x / top) : ramp(Math.min(1, Math.max(0, x / top))).map(c => c / 255), 3 * k),
  );
  return { ...q, colors, alpha: 1, plain: true };
}
