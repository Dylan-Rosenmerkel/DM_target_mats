/* What a tunnelling microscope sees: the picture as a relief to turn, or flat, and the spectrum of the spot below the tip. Numbers come from stm.py;
   pictures for any height of the tip are made here from the current at every height. */
import { api, later } from './api.js';
import { chart } from './charts.js';
import { glow, isDark, rgb } from './colors.js';
import { into } from './dialogs.js';
import { clear, h } from './dom.js';
import { elColor, elRad } from './elements.js';
import { bytes } from './fermi.js';
import { check, field, seg, slider } from './fields.js';
import { periodic } from './picture.js';
import { more } from './pieces.js';
import { rampKey, spot, stage } from './stage.js';
import { S } from './state.js';
import { extent, fmt } from './text.js';
import { V } from './vectors.js';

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

const viewOf = async (d, side) =>
  new TunnelView(new Tunnel(await api(`stm?id=${encodeURIComponent(d.job.id)}&side=${side}`)), d);

/* the relief alone, with its colours and the button that starts the scan */
export async function reliefPicture(d) {
  const { relief: picture, key, play } = await viewOf(d, 0);
  return h('div.gap', picture.el, key, h('div.row', play));
}

export function stmView(d) {
  const box = h('div');
  const sides = d.extra.stm.sides > 1;
  const load = side => into(box, async () => (await viewOf(d, side)).el);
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

/* the atoms that lie in the piece: [element, X, Y, depth below the outermost one] */
function atomsOfPiece(t) {
  const [w, d] = PIECE;
  const reach = Math.hypot(w, d) / 2 + 3;
  const [a, b] = t.cell;
  const area = Math.abs(a[0] * b[1] - a[1] * b[0]);
  const N = Math.ceil((reach * V.len([...b, 0])) / area) + 1;
  const M = Math.ceil((reach * V.len([...a, 0])) / area) + 1;
  const L = [];
  for (const [e, x, y, low] of t.atoms)
    for (let i = -N; i <= N; i++)
      for (let j = -M; j <= M; j++) {
        const [X, Y] = t.place(x + i, y + j);
        if (Math.abs(X) < w / 2 && Math.abs(Y) < d / 2) L.push([e, X, Y, low]);
      }
  return L;
}

const LIFT = 3.2; // the relief floats this far above the outermost atoms, in the units of the drawing

/* Both views show a picture {value(X, Y), low, high, tall}, the atoms, and the spot of the tip. on(X, Y): a click on the surface.
   The relief: turned with the mouse, the tip as a cone above it */
class ReliefView {
  constructor(on) {
    this.v = stage({ radius: 10.6, look: [0.32, -1, 0.72], up: [0, 0, 1], height: 420 });
    this.el = this.v.el;
    this.v.click = e => {
      const place = this.placeUnder(e);
      if (place) on(...place);
    };
  }
  /* another picture; draw() shows it */
  take(picture) {
    this.picture = picture;
    this.mesh = relief(picture.value, picture.tall, picture.low, picture.high);
  }
  /* rows: only so many of them, while a scan is under way */
  draw(atoms, spotAt, rows = null) {
    const { v, mesh, picture } = this;
    const cut = name => mesh[name].subarray(0, rows * mesh.row);
    v.meshes = [rows === null ? mesh : { ...mesh, pos: cut('pos'), nor: cut('nor'), colors: cut('colors') }];
    v.sph = atoms.map(([e, X, Y, low], i) => ({
      p: [X, Y, -low - LIFT - (picture.high - picture.low) * picture.tall],
      r: 0.62 * elRad(e) + 0.1,
      el: e,
      i,
    }));
    [v.heads, v.shafts] = spotAt ? this.tip(...spotAt) : [[], []];
    v.info.textContent = '';
    v.draw();
  }
  /* the tip: a cone above the place, and a line down to the picture */
  tip(X, Y) {
    const { value, high, tall } = this.picture;
    const z = (value(X, Y) - high) * tall;
    const grey = rgb(isDark() ? '#aeb8c2' : '#5b6570');
    return [[[[X, Y, z + 4.2], [X, Y, z + 0.5], 0.75, grey]], [[[X, Y, z + 0.5], [X, Y, z], 0.05, grey]]];
  }
  /* the corner of the relief below the mouse, the one in front where several are */
  placeUnder(e) {
    const { v, mesh } = this;
    const r = v.canvas.getBoundingClientRect();
    const [x, y] = [e.clientX - r.left, e.clientY - r.top];
    let best = null;
    for (let i = 0; i < mesh.pos.length; i += 18) {
      const p = v.project([mesh.pos[i], mesh.pos[i + 1], mesh.pos[i + 2]]);
      const far = Math.hypot(p[0] - x, p[1] - y);
      if (far < 12 && (!best || p[2] - 0.2 * far > best.z)) best = { z: p[2] - 0.2 * far, i };
    }
    return best && [mesh.pos[best.i], mesh.pos[best.i + 1]];
  }
}
/* the flat picture, as microscopes show it, with a bar of 5 Å */
class FlatView {
  constructor(on) {
    this.el = h('canvas.scan', { hidden: true });
    this.el.onclick = e => {
      const r = this.el.getBoundingClientRect();
      const [w, d] = PIECE;
      on(((e.clientX - r.left) / r.width - 0.5) * w, (0.5 - (e.clientY - r.top) / r.height) * d);
    };
  }
  take(picture) {
    this.picture = picture;
  }
  draw(atoms, spotAt) {
    const { el } = this;
    const [w, d] = PIECE;
    this.dpr = Math.min(2, devicePixelRatio || 1);
    el.width = Math.round((el.clientWidth || 600) * this.dpr);
    el.height = Math.round((el.width * d) / w);
    this.scale = el.width / w; // pixels for one ångström
    this.g = el.getContext('2d');
    this.drawValues();
    /* the outermost atoms last */
    for (const a of [...atoms].reverse()) this.drawAtom(a);
    if (spotAt) this.drawSpot(...spotAt);
    this.drawBar();
  }
  at(X, Y) {
    const [w, d] = PIECE;
    return [(X + w / 2) * this.scale, (d / 2 - Y) * this.scale];
  }
  /* on a coarser net first, then spread over the pixels */
  drawValues() {
    const { g, el } = this;
    const { value, low, high } = this.picture;
    const [w, d] = PIECE;
    const nx = 330;
    const ny = Math.round((nx * d) / w);
    const im = g.createImageData(nx, ny);
    for (let j = 0; j < ny; j++)
      for (let i = 0; i < nx; i++) {
        const z = value(((i + 0.5) / nx - 0.5) * w, (0.5 - (j + 0.5) / ny) * d);
        im.data.set([...glow((z - low) / (high - low || 1)), 255], 4 * (j * nx + i));
      }
    const small = h('canvas', { width: nx, height: ny });
    small.getContext('2d').putImageData(im, 0, 0);
    g.imageSmoothingQuality = 'high';
    g.drawImage(small, 0, 0, el.width, el.height);
  }
  drawAtom([e, X, Y, low]) {
    const { g } = this;
    g.beginPath();
    g.arc(...this.at(X, Y), Math.max(2, (0.42 - 0.1 * Math.min(low, 2)) * this.scale), 0, 7);
    g.lineWidth = 1.4 * this.dpr;
    g.strokeStyle = 'rgba(255,255,255,.95)';
    g.fillStyle = elColor(e);
    g.fill();
    g.stroke();
  }
  drawSpot(X, Y) {
    const { g } = this;
    g.lineWidth = 2 * this.dpr;
    for (const [r, color] of [
      [9, '#ffffff'],
      [7, '#17324f'],
    ]) {
      g.strokeStyle = color;
      g.beginPath();
      g.arc(...this.at(X, Y), r * this.dpr, 0, 7);
      g.stroke();
    }
  }
  drawBar() {
    const { g, dpr, scale } = this;
    const [x, y] = [14 * dpr, this.el.height - 14 * dpr];
    const text = '5 Å';
    g.font = `600 ${12 * dpr}px system-ui, sans-serif`;
    g.fillStyle = 'rgba(255,255,255,.88)';
    g.fillRect(x - 6 * dpr, y - 24 * dpr, 5 * scale + 12 * dpr, 32 * dpr);
    g.fillStyle = '#17324f';
    g.fillRect(x, y - 2 * dpr, 5 * scale, 3 * dpr);
    g.fillText(text, x + 2.5 * scale - g.measureText(text).width / 2, y - 8 * dpr);
  }
}

const PLAY = 'Watch the scan';

/* t: a Tunnel; d: the run. mode, voltage, mean (height of the tip) and energy say what is drawn */
class TunnelView {
  constructor(t, d) {
    this.t = t;
    this.d = d;
    const known = new Set(d.extra.stm.shots.map(q => q.voltage));
    this.choices = t.voltages.map((v, i) => [String(i), volts(v), v]).filter(q => known.has(q[2]));
    /* to begin with the smallest negative voltage: the highest filled states */
    [this.voltage] = this.choices.reduce((a, b) => (b[2] < 0 && (a[2] > 0 || b[2] > a[2]) ? b : a));
    this.mode = 'current';
    this.mean = 5;
    this.energy = t.energies.findIndex(e => e >= -0.3);
    this.atoms = atomsOfPiece(t);
    this.withAtoms = true;
    this.spotAt = null;
    this.scanning = 0; // the frame that is asked for next
    const choose = (X, Y) => this.choose(X, Y);
    this.relief = new ReliefView(choose);
    this.sheet = new FlatView(choose);
    this.view = this.relief;
    this.key = h('div');
    this.said = h('p.small');
    this.spectrum = h('div');
    this.play = h(
      'button',
      { type: 'button', onclick: () => (this.scanning ? this.stop() : this.scan()) },
      PLAY,
    );
    this.el = this.build();
    this.paint();
    const resized = () => this.view === this.sheet && this.draw();
    addEventListener('resize', resized);
    S.cleanup.push(() => {
      this.halt();
      removeEventListener('resize', resized);
    });
  }

  /* ---- the picture */
  /* another setting: the spot stays, and its numbers follow */
  set(change) {
    Object.assign(this, change);
    this.paint();
    if (this.spotAt) this.read();
  }
  values() {
    const { t, mode, voltage, mean, energy } = this;
    if (mode === 'current') return t.constant(+voltage, mean);
    return mode === 'height' ? t.level(+voltage, mean) : t.states(energy);
  }
  paint() {
    const { t, mode } = this;
    const f = this.values();
    const [low, high] = extent(f);
    const larger = 2 / Math.max(high - low, 1e-3);
    this.picture = {
      value: (X, Y) => periodic(f, t.shape, ...t.fractions(X, Y)),
      low,
      high,
      tall: mode === 'current' ? Math.min(12, larger) : larger,
    };
    this.drawKey();
    this.halt();
    this.relief.take(this.picture);
    this.sheet.take(this.picture);
    this.draw();
  }
  draw() {
    this.view.draw(this.withAtoms ? this.atoms : [], this.spotAt);
  }
  drawKey() {
    const { mode, picture } = this;
    const { low, high, tall } = picture;
    clear(
      this.key,
      mode === 'current'
        ? rampKey('lowest', `${fmt(100 * (high - low), 2)} pm higher`, glow)
        : rampKey(`${fmt(100 * low, 2)} %`, mode === 'height' ? 'largest current' : 'most states', glow),
      this.view === this.relief &&
        mode === 'current' &&
        h('p.muted.small', `Heights are drawn ${fmt(tall, 2)} times larger than they are.`),
    );
  }

  /* ---- the tip */
  choose(X, Y) {
    this.spotAt = [X, Y];
    this.draw();
    this.read();
  }
  read() {
    clear(this.said, this.placeInWords());
    clear(this.spectrum, this.spectrumChart());
  }
  placeInWords() {
    const [X, Y] = this.spotAt;
    const z = this.picture.value(X, Y);
    const away = a => Math.hypot(a[1] - X, a[2] - Y, a[3]);
    const closest = this.atoms.reduce((a, b) => (away(b) < away(a) ? b : a));
    const far = Math.hypot(closest[1] - X, closest[2] - Y);
    const where = far < 0.6 ? `above ${closest[0]}` : `${fmt(far, 2)} Å beside ${closest[0]}`;
    const reads =
      this.mode === 'current'
        ? `, ${fmt(z, 3)} Å above the outermost atoms`
        : `: ${fmt(100 * z, 2)} % of the largest value`;
    return `The tip stands ${where}${reads}.`;
  }
  spectrumChart() {
    const { t, d } = this;
    const here = t.spectrum(...t.fractions(...this.spotAt));
    const mean = t.energies.map(
      (_, i) => t.map.subarray(i * t.n, (i + 1) * t.n).reduce((a, b) => a + b, 0) / t.n,
    );
    const most = Math.max(...here, ...mean);
    const parts = [here, mean].map(y => y.map(q => q / most));
    const least = Math.min(...parts.flat().filter(q => q > 1e-5));
    const [spotLine, meanLine] = parts.map(y => y.map(q => (q > 1e-5 ? q : null))); // nothing where there are no states
    return chart({
      title: 'States at the tip',
      series: [
        { name: 'This spot', x: t.energies, y: spotLine, slot: 0 },
        { name: 'Average of the surface', x: t.energies, y: meanLine, slot: 1, dash: '7 5' },
      ],
      x: {
        label: `Energy from the ${d.extra.stm.metal ? 'Fermi level' : 'highest filled state'} (eV)`,
      },
      y: { label: 'dI/dV (largest = 1)', lim: [least / 2, 1.6], log: true },
      vlines: [{ x: 0 }],
      height: 230,
      file: d.job.id + '-spectrum',
      read: `The slope of the current against the voltage counts the electrons that the tip finds at this energy, ${t.tip} Å above the outermost atoms. Where the line breaks off there are none: that is the gap. One step of the axis is a factor of ten, because electrons with more energy reach much further out.`,
    });
  }

  /* ---- the tip goes line by line, and the picture appears behind it */
  scan() {
    const LINES = 20;
    const [w, d] = PIECE;
    const atoms = this.withAtoms ? this.atoms : [];
    const start = performance.now();
    this.play.textContent = 'Stop';
    const step = now => {
      if (!this.relief.v.canvas.isConnected) return;
      const s = (now - start) / 9000;
      if (s >= 1) {
        this.stop();
        return;
      }
      const line = Math.floor(s * LINES);
      const across = s * LINES - line;
      const X = ((line % 2 ? 1 - across : across) - 0.5) * w;
      const Y = (0.5 - (line + 0.5) / LINES) * d;
      this.relief.draw(atoms, [X, Y], Math.round(((line + 0.5) / LINES) * this.relief.mesh.rows));
      this.scanning = requestAnimationFrame(step);
    };
    this.scanning = requestAnimationFrame(step);
  }
  halt() {
    if (!this.scanning) return false;
    cancelAnimationFrame(this.scanning);
    this.scanning = 0;
    this.play.textContent = PLAY;
    return true;
  }
  stop() {
    if (this.halt()) this.draw();
  }

  /* ---- the controls */
  build() {
    return h(
      'div.gap',
      h(
        'div.grid.view',
        h('div', this.relief.el, this.sheet.el),
        h('div.gap', this.viewFields(), this.tipFields()),
      ),
      h('p.muted.small', 'Click the picture to put the tip there and read its spectrum.'),
      this.said,
      this.spectrum,
    );
  }
  viewFields() {
    const views = [
      ['3', 'Relief'],
      ['2', 'Flat'],
    ];
    const change = k => {
      this.view = k === '2' ? this.sheet : this.relief;
      this.relief.el.hidden = k === '2';
      this.sheet.el.hidden = k !== '2';
      shown(this.play, k !== '2');
      this.paint();
    };
    return h('div.row', seg(views, '3', change, 'View'), this.play);
  }
  tipFields() {
    const byVoltage = this.voltageField();
    const byHeight = field(
      'Height of the tip above the atoms',
      slider(
        this.mean,
        later(mean => this.set({ mean }), 30),
        { min: 3, max: 7, step: 0.1, 'aria-label': 'Height of the tip' },
      ),
    );
    const byEnergy = this.energyField();
    shown(byEnergy, false);
    const says = h('p.muted.small', SAYS.current);
    const change = mode => {
      shown(byEnergy, mode === 'energy');
      [...byVoltage, byHeight].forEach(e => shown(e, mode !== 'energy'));
      says.textContent = SAYS[mode];
      this.set({ mode });
    };
    return [
      byVoltage,
      byHeight,
      byEnergy,
      this.key,
      h(
        'div.spots',
        [...new Set(this.t.atoms.map(a => a[0]))].map(e => spot(elColor(e), e)),
      ),
      more('More', 'other ways to scan, atoms', () =>
        h(
          'div.gap',
          seg(MODES, this.mode, change, 'How the tip moves'),
          says,
          check('Show the atoms', this.withAtoms, on => {
            this.withAtoms = on;
            this.draw();
          }),
        ),
      ),
    ];
  }
  voltageField() {
    const what = h('p.muted.small');
    const tell = () => {
      what.textContent =
        this.t.voltages[+this.voltage] < 0
          ? 'Negative: electrons leave the sample, so the picture shows filled states.'
          : 'Positive: electrons enter the sample, so the picture shows empty states.';
    };
    const change = voltage => {
      this.set({ voltage });
      tell();
    };
    tell();
    const name = 'Voltage on the sample';
    return [field(name, seg(this.choices, this.voltage, change, name)), what];
  }
  energyField() {
    const { energies } = this.t;
    const at = h('span.small');
    const tell = () => {
      at.textContent = `${fmt(energies[this.energy], 2).replace('-', '−')} eV`;
    };
    const change = later(energy => {
      this.set({ energy });
      tell();
    }, 30);
    const most = energies.length - 1;
    tell();
    return field(
      'Energy',
      h('div', slider(this.energy, change, { min: 0, max: most, step: 1, 'aria-label': 'Energy' }), at),
    );
  }
}
