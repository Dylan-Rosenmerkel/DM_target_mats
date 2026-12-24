/* What a tunnelling microscope sees: the picture as a relief to turn, or flat, and the spectrum of the spot below the tip. Numbers come from stm.py;
   pictures for any height of the tip are made here from the current at every height. */
'use strict';

/* a periodic grid f[x][y] in one array at any place (fractions), smooth between its points (Catmull-Rom) */
function periodic(f, [n, m], x, y) {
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

/* what the microscope of a run can show. x: the answer of the server */
class Tunnel {
  constructor(x) {
    Object.assign(this, x);
    this.log = new Float32Array(bytes(x.current)); // log10 of the current [voltage, height, x, y]
    this.map = new Float32Array(bytes(x.spectra)); // [energy, x, y]
    this.n = x.shape[0] * x.shape[1];
    this.top = x.heights[x.heights.length - 1];
  }
  layer(voltage, height) {
    const from = (voltage * this.heights.length + height) * this.n;
    return this.log.subarray(from, from + this.n);
  }
  /* height at which the current has the value 10^level, for every point (A above the outermost atom) */
  follow(voltage, level) {
    const H = this.heights;
    const L = H.map((_, i) => this.layer(voltage, i));
    return Float32Array.from({ length: this.n }, (_, p) => {
      let i = H.length - 1;
      while (i > 0 && L[i][p] <= level) i--;
      if (i === H.length - 1) return H[i];
      if (L[i][p] <= level) return H[0];
      return H[i] + ((L[i][p] - level) / (L[i][p] - L[i + 1][p])) * (H[i + 1] - H[i]);
    });
  }
  /* the picture of a tip that keeps its current and stands `mean` above the outermost atoms on average */
  constant(voltage, mean) {
    let low = Infinity;
    let high = -Infinity;
    for (let i = 0; i < this.heights.length; i++)
      for (const y of this.layer(voltage, i)) {
        low = Math.min(low, y);
        high = Math.max(high, y);
      }
    let z = null;
    for (let i = 0; i < 24; i++) {
      const half = (low + high) / 2;
      z = this.follow(voltage, half);
      if (z.reduce((s, q) => s + q, 0) / this.n > mean) low = half;
      else high = half;
    }
    return z;
  }
  /* the current of a tip at one height, against its largest value there */
  level(voltage, height) {
    const i = Math.min(
      this.heights.length - 2,
      Math.max(
        0,
        this.heights.findLastIndex(q => q <= height),
      ),
    );
    const t = (height - this.heights[i]) / (this.heights[i + 1] - this.heights[i]);
    const [a, b] = [this.layer(voltage, i), this.layer(voltage, i + 1)];
    const y = Float32Array.from(a, (q, p) => 10 ** (q + t * (b[p] - q)));
    const most = Math.max(...y);
    return y.map(q => q / most);
  }
  /* states of one energy at the tip, against the largest value */
  states(energy) {
    const from = energy * this.n;
    const y = this.map.subarray(from, from + this.n);
    const most = Math.max(...y);
    return Float32Array.from(y, q => q / (most || 1));
  }
  /* the spectrum of one spot */
  spectrum(x, y) {
    return this.energies.map((_, i) =>
      Math.max(0, periodic(this.map.subarray(i * this.n, (i + 1) * this.n), this.shape, x, y)),
    );
  }
  place(x, y) {
    const [a, b] = this.cell;
    return [x * a[0] + y * b[0], x * a[1] + y * b[1]];
  }
  fractions(X, Y) {
    const [a, b] = this.cell;
    const d = a[0] * b[1] - a[1] * b[0];
    return [(X * b[1] - Y * b[0]) / d, (Y * a[0] - X * a[1]) / d];
  }
}

/* The piece of surface that is shown: a rectangle around the origin, w by d A. */
const PIECE = [22, 16];

/* the relief: triangles row by row, so that a scan can uncover it. value(X, Y): height in A of the picture's own scale; tall: times larger */
function relief(value, tall, low, high) {
  const [w, d] = PIECE;
  const nx = 110;
  const ny = 80;
  const at = (i, j) => [(i / nx - 0.5) * w, (j / ny - 0.5) * d];
  const Z = [];
  for (let j = -1; j <= ny + 1; j++) Z.push(Array.from({ length: nx + 3 }, (_, i) => value(...at(i - 1, j))));
  const z = (i, j) => Z[j + 1][i + 1];
  const pos = new Float32Array(18 * nx * ny);
  const nor = new Float32Array(18 * nx * ny);
  const colors = new Float32Array(18 * nx * ny);
  let k = 0;
  const corner = (i, j) => {
    pos.set([...at(i, j), (z(i, j) - high) * tall], k);
    nor.set(
      V.norm([
        ((z(i - 1, j) - z(i + 1, j)) * tall * nx) / (2 * w),
        ((z(i, j - 1) - z(i, j + 1)) * tall * ny) / (2 * d),
        1,
      ]),
      k,
    );
    colors.set(
      glow((z(i, j) - low) / (high - low || 1)).map(c => c / 255),
      k,
    );
    k += 3;
  };
  for (let j = ny - 1; j >= 0; j--)
    for (let i = 0; i < nx; i++)
      for (const [p, q] of [
        [0, 0],
        [1, 0],
        [1, 1],
        [0, 0],
        [1, 1],
        [0, 1],
      ])
        corner(i + p, j + q);
  return { pos, nor, colors, alpha: 1, rows: ny, row: 18 * nx };
}

const MODES = [
  ['current', 'Constant current'],
  ['height', 'Constant height'],
  ['energy', 'One energy'],
];
const SAYS = {
  current:
    'The tip moves up and down so that the current stays the same, as in most microscopes. High means that the electrons reach far out, which can be an atom or a cloud of electrons.',
  height: 'The tip stays at one height, and the picture shows the current.',
  energy: 'The electrons of one energy alone, as in a map of dI/dV.',
};
const shown = (e, on) => {
  e.style.display = on ? '' : 'none';
};
const volts = v => `${v > 0 ? '+' : '−'}${Math.abs(v)} V`;

function stmView(d) {
  const id = encodeURIComponent(d.job.id);
  const box = h('div');
  const sides = d.extra.stm.sides > 1;
  const load = side =>
    into(box, async () => tunnelView(new Tunnel(await api(`stm?id=${id}&side=${side}`)), d));
  load(0);
  return h(
    'div.gap',
    sides &&
      seg(
        [
          ['0', 'Upper side'],
          ['1', 'Lower side'],
        ],
        '0',
        load,
        'Side of the slab',
      ),
    box,
  );
}

function tunnelView(t, d) {
  const { metal } = d.extra.stm;
  const known = new Set(d.extra.stm.shots.map(q => q.voltage));
  const V_ = t.voltages.map((v, i) => [String(i), volts(v), v]).filter(q => known.has(q[2]));
  let voltage = V_.reduce((a, b) => (b[2] < 0 && (a[2] > 0 || b[2] > a[2]) ? b : a))[0];
  let mode = 'current';
  let mean = 5;
  let energy = t.energies.findIndex(e => e >= -0.3);
  let atoms = true;
  let flat = false;
  let spotAt = null; // fractions
  let picture = null; // what is drawn: {f, low, high, unit}
  const [w, depth] = PIECE;

  const v = stage({ radius: 10.6, look: [0.32, -1, 0.72], up: [0, 0, 1], height: 420 });
  const sheet = h('canvas.scan', { hidden: true });
  const value = (X, Y) => periodic(picture.f, t.shape, ...t.fractions(X, Y));
  const key = h('div');
  const said = h('p.small');
  const spectrum = h('div');
  let mesh = null;
  let scanning = 0;

  /* atoms of the piece: [element, X, Y, depth] */
  const L = [];
  const reach = Math.hypot(w, depth) / 2 + 3;
  const turns = V.len([...t.cell[0], 0]);
  const other = V.len([...t.cell[1], 0]);
  const area = Math.abs(t.cell[0][0] * t.cell[1][1] - t.cell[0][1] * t.cell[1][0]);
  const N = Math.ceil((reach * other) / area) + 1;
  const M = Math.ceil((reach * turns) / area) + 1;
  for (const [e, x, y, low] of t.atoms)
    for (let i = -N; i <= N; i++)
      for (let j = -M; j <= M; j++) {
        const [X, Y] = t.place(x + i, y + j);
        if (Math.abs(X) < w / 2 && Math.abs(Y) < depth / 2) L.push([e, X, Y, low]);
      }

  const tall = () => {
    const range = picture.high - picture.low;
    return mode === 'current' ? Math.min(12, 2 / Math.max(range, 1e-3)) : 2 / Math.max(range, 1e-3);
  };
  const LIFT_ = 3.2; // the relief floats this far above the outermost atoms, in the units of the drawing
  const show3 = (rows = null) => {
    const k = tall();
    const part = rows === null ? mesh : { ...mesh, ...cutRows(mesh, rows) };
    v.meshes = [part];
    v.sph = atoms
      ? L.map(([e, X, Y, low], i) => ({
          p: [X, Y, -low - LIFT_ - (picture.high - picture.low) * k],
          r: 0.62 * elRad(e) + 0.1,
          el: e,
          i,
        }))
      : [];
    v.info.textContent = '';
    v.draw();
  };
  const cutRows = (m, rows) => ({
    pos: m.pos.subarray(0, rows * m.row),
    nor: m.nor.subarray(0, rows * m.row),
    colors: m.colors.subarray(0, rows * m.row),
  });
  /* the tip: a cone above the place, and a line down to the picture */
  const tip = (X, Y) => {
    const z = (value(X, Y) - picture.high) * tall();
    const grey = rgb(isDark() ? '#aeb8c2' : '#5b6570');
    v.heads = [[[X, Y, z + 4.2], [X, Y, z + 0.5], 0.75, grey]];
    v.shafts = [[[X, Y, z + 0.5], [X, Y, z], 0.05, grey]];
  };

  const drawFlat = () => {
    const wide = sheet.clientWidth || 600;
    const dpr = Math.min(2, devicePixelRatio || 1);
    sheet.width = Math.round(wide * dpr);
    sheet.height = Math.round((sheet.width * depth) / w);
    const g = sheet.getContext('2d');
    /* values on a coarser net first, then spread over the pixels */
    const nx = 330;
    const ny = Math.round((nx * depth) / w);
    const im = g.createImageData(nx, ny);
    for (let j = 0; j < ny; j++)
      for (let i = 0; i < nx; i++) {
        const z = value(((i + 0.5) / nx - 0.5) * w, (0.5 - (j + 0.5) / ny) * depth);
        const c = glow((z - picture.low) / (picture.high - picture.low || 1));
        im.data.set([...c, 255], 4 * (j * nx + i));
      }
    const small = document.createElement('canvas');
    small.width = nx;
    small.height = ny;
    small.getContext('2d').putImageData(im, 0, 0);
    g.imageSmoothingQuality = 'high';
    g.drawImage(small, 0, 0, sheet.width, sheet.height);
    const s = sheet.width / w;
    const at = (X, Y) => [(X + w / 2) * s, (depth / 2 - Y) * s];
    if (atoms)
      for (const [e, X, Y, low] of [...L].reverse()) {
        g.beginPath();
        g.arc(...at(X, Y), Math.max(2, (0.42 - 0.1 * Math.min(low, 2)) * s), 0, 7);
        g.lineWidth = 1.4 * dpr;
        g.strokeStyle = 'rgba(255,255,255,.95)';
        g.fillStyle = elColor(e);
        g.fill();
        g.stroke();
      }
    if (spotAt) {
      const [X, Y] = at(...spotAt);
      g.lineWidth = 2 * dpr;
      for (const [r, c] of [
        [9, '#ffffff'],
        [7, '#17324f'],
      ]) {
        g.strokeStyle = c;
        g.beginPath();
        g.arc(X, Y, r * dpr, 0, 7);
        g.stroke();
      }
    }
    /* a bar of 5 A */
    const [x0, y0] = [14 * dpr, sheet.height - 14 * dpr];
    g.font = `600 ${12 * dpr}px system-ui, sans-serif`;
    const text = '5 Å';
    g.fillStyle = 'rgba(255,255,255,.88)';
    g.fillRect(x0 - 6 * dpr, y0 - 24 * dpr, 5 * s + 12 * dpr, 32 * dpr);
    g.fillStyle = '#17324f';
    g.fillRect(x0, y0 - 2 * dpr, 5 * s, 3 * dpr);
    g.fillText(text, x0 + 2.5 * s - g.measureText(text).width / 2, y0 - 8 * dpr);
  };

  const names = () => {
    const near = {};
    for (const [e, , , low] of t.atoms) near[e] = Math.min(low, near[e] ?? 9);
    return h(
      'div.spots',
      Object.keys(near).map(e => spot(elColor(e), e)),
    );
  };
  const paint = () => {
    const f =
      mode === 'current'
        ? t.constant(+voltage, mean)
        : mode === 'height'
          ? t.level(+voltage, mean)
          : t.states(energy);
    const low = Math.min(...f);
    const high = Math.max(...f);
    picture = { f, low, high };
    clear(
      key,
      mode === 'current'
        ? rampKey('lowest', `${fmt(100 * (high - low), 2)} pm higher`, glow)
        : rampKey(`${fmt(100 * low, 2)} %`, mode === 'height' ? 'largest current' : 'most states', glow),
      !flat &&
        mode === 'current' &&
        h('p.muted.small', `Heights are drawn ${fmt(tall(), 2)} times larger than they are.`),
    );
    stop();
    mesh = relief(value, tall(), low, high);
    if (spotAt) tip(...spotAt);
    else v.heads = v.shafts = [];
    if (flat) drawFlat();
    else show3();
  };
  const read = () => {
    const [X, Y] = spotAt;
    const z = value(X, Y);
    const away = a => Math.hypot(a[1] - X, a[2] - Y, a[3]);
    const closest = L.reduce((a, b) => (away(b) < away(a) ? b : a));
    const far = Math.hypot(closest[1] - X, closest[2] - Y);
    const where = far < 0.6 ? `above ${closest[0]}` : `${fmt(far, 2)} Å beside ${closest[0]}`;
    said.textContent = `The tip stands ${where}${
      mode === 'current'
        ? `, ${fmt(z, 3)} Å above the outermost atoms`
        : `: ${fmt(100 * z, 2)} % of the largest value`
    }.`;
    const mean_ = t.energies.map((_, i) => {
      const q = t.map.subarray(i * t.n, (i + 1) * t.n);
      return q.reduce((a, b) => a + b, 0) / t.n;
    });
    const here = t.spectrum(...t.fractions(X, Y));
    const most = Math.max(...here, ...mean_);
    const trace = q => (q > 1e-5 ? q : null); // nothing to draw where there are no states
    const least = Math.min(...[...here, ...mean_].map(q => q / most).filter(q => q > 1e-5));
    clear(
      spectrum,
      chart({
        title: 'States at the tip',
        series: [
          { name: 'This spot', x: t.energies, y: here.map(q => trace(q / most)), slot: 0 },
          {
            name: 'Average of the surface',
            x: t.energies,
            y: mean_.map(q => trace(q / most)),
            slot: 1,
            dash: '7 5',
          },
        ],
        x: {
          label: metal ? 'Energy from the Fermi level (eV)' : 'Energy from the highest filled state (eV)',
        },
        y: { label: 'dI/dV (largest = 1)', lim: [least / 2, 1.6], log: true },
        vlines: [{ x: 0 }],
        height: 230,
        file: d.job.id + '-spectrum',
        read: `The slope of the current against the voltage counts the electrons that the tip finds at this energy, ${t.tip} Å above the outermost atoms. Where the line breaks off there are none: that is the gap. One step of the axis is a factor of ten, because electrons with more energy reach much further out.`,
      }),
    );
  };
  const choose = (X, Y) => {
    spotAt = [X, Y];
    tip(X, Y);
    if (flat) drawFlat();
    else show3();
    read();
  };
  v.click = e => {
    const r = v.canvas.getBoundingClientRect();
    const [x, y] = [e.clientX - r.left, e.clientY - r.top];
    let best = null;
    for (let i = 0; i < mesh.pos.length; i += 18) {
      const p = v.project([mesh.pos[i], mesh.pos[i + 1], mesh.pos[i + 2]]);
      const far = Math.hypot(p[0] - x, p[1] - y);
      if (far < 12 && (!best || p[2] - 0.2 * far > best.z)) best = { z: p[2] - 0.2 * far, i };
    }
    if (best) choose(mesh.pos[best.i], mesh.pos[best.i + 1]);
  };
  sheet.onclick = e => {
    const r = sheet.getBoundingClientRect();
    choose(((e.clientX - r.left) / r.width - 0.5) * w, (0.5 - (e.clientY - r.top) / r.height) * depth);
  };

  /* the tip goes line by line, and the picture appears behind it */
  const play = h('button', { type: 'button', onclick: () => (scanning ? stop() : scan()) }, 'Watch the scan');
  function stop() {
    if (!scanning) return;
    cancelAnimationFrame(scanning);
    scanning = 0;
    play.textContent = 'Watch the scan';
    if (spotAt) tip(...spotAt);
    else v.heads = v.shafts = [];
    show3();
  }
  function scan() {
    const start = performance.now();
    const LINES = 20;
    play.textContent = 'Stop';
    const step = now => {
      if (!v.canvas.isConnected) return;
      const s = (now - start) / 9000;
      if (s >= 1) return void stop();
      const line = Math.floor(s * LINES);
      const across = s * LINES - line;
      const X = ((line % 2 ? 1 - across : across) - 0.5) * w;
      const Y = (0.5 - (line + 0.5) / LINES) * depth;
      tip(X, Y);
      show3(Math.round(((line + 0.5) / LINES) * mesh.rows));
      scanning = requestAnimationFrame(step);
    };
    scanning = requestAnimationFrame(step);
  }
  S.cleanup.push(stop);

  const height = slider(
    mean,
    later(q => ((mean = q), paint(), spotAt && read()), 30),
    {
      min: 3,
      max: 7,
      step: 0.1,
      'aria-label': 'Height of the tip',
    },
  );
  const level = slider(
    energy,
    later(q => ((energy = q), paint(), tellEnergy(), spotAt && read()), 30),
    {
      min: 0,
      max: t.energies.length - 1,
      step: 1,
      'aria-label': 'Energy',
    },
  );
  const atEnergy = h('span.small');
  const tellEnergy = () => {
    atEnergy.textContent = `${fmt(t.energies[energy], 2).replace('-', '−')} eV`;
  };
  tellEnergy();
  const byVoltage = field(
    'Voltage on the sample',
    seg(
      V_,
      voltage,
      k => {
        voltage = k;
        paint();
        tellVoltage();
        if (spotAt) read();
      },
      'Voltage on the sample',
    ),
  );
  const what = h('p.muted.small');
  const tellVoltage = () => {
    what.textContent =
      t.voltages[+voltage] < 0
        ? 'Negative: electrons leave the sample, so the picture shows filled states.'
        : 'Positive: electrons enter the sample, so the picture shows empty states.';
  };
  tellVoltage();
  const byHeight = field('Height of the tip above the atoms', height);
  const byEnergy = field('Energy', h('div', level, atEnergy));
  shown(byEnergy, false);
  const says = h('p.muted.small', SAYS.current);
  paint();
  addEventListener('resize', drawSoon);
  S.cleanup.push(() => removeEventListener('resize', drawSoon));
  function drawSoon() {
    if (flat) drawFlat();
  }
  return h(
    'div.gap',
    h(
      'div.grid.view',
      h('div', v.el, sheet),
      h(
        'div.gap',
        h(
          'div.row',
          seg(
            [
              ['3', 'Relief'],
              ['2', 'Flat'],
            ],
            '3',
            k => {
              stop();
              flat = k === '2';
              v.el.hidden = flat;
              sheet.hidden = !flat;
              shown(play, !flat);
              paint();
            },
            'View',
          ),
          play,
        ),
        byVoltage,
        what,
        byHeight,
        byEnergy,
        key,
        names(),
        more('More', 'other ways to scan, atoms', () =>
          h(
            'div.gap',
            seg(
              MODES,
              mode,
              k => {
                mode = k;
                shown(byEnergy, k === 'energy');
                [byVoltage, what, byHeight].forEach(e => shown(e, k !== 'energy'));
                says.textContent = SAYS[k];
                paint();
                if (spotAt) read();
              },
              'How the tip moves',
            ),
            says,
            check('Show the atoms', atoms, q => {
              atoms = q;
              paint();
            }),
          ),
        ),
      ),
    ),
    h('p.muted.small', 'Click the picture to put the tip there and read its spectrum.'),
    said,
    spectrum,
  );
}
