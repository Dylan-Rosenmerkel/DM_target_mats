/* What a neutron spectrometer records of a finished run: a crystal along a path, a powder, or a diffraction pattern, next to measured data.
   Numbers come from neutrons.py. */
import { api, later } from './api.js';
import { chart } from './charts.js';
import { isDark, ramp } from './colors.js';
import { guard, save } from './dialogs.js';
import { add, clear, h } from './dom.js';
import { bytes } from './fermi.js';
import { check, field, FORMULA, numField, seg, select, slider, textField } from './fields.js';
import { heat } from './maps.js';
import { head, more, table } from './pieces.js';
import { go, page } from './route.js';
import { rampKey } from './stage.js';
import { goal, isExample, S } from './state.js';
import { fmt } from './text.js';

const NEUTRON_VIEWS = [
  ['crystal', 'Single crystal'],
  ['powder', 'Powder'],
  ['diffraction', 'Diffraction'],
];
const READ_NEUTRONS = {
  crystal:
    'The path runs through momentum space, the height is the energy a neutron leaves behind in the crystal. Every strong line is a wave that neutrons excite. Waves that exist but stay invisible here move their atoms at right angles to the momentum, or the nuclei of the cell cancel each other. Click to see the spectrum at one place.',
  powder:
    'All orientations of the crystal at once. Up go the energies, to the right the size of the momentum a neutron hands over. Vibrations grow with the square of the momentum, spin waves fade with it. Click to see the spectrum at one momentum.',
  cut: 'A vertical cut through the picture above, at the dashed line: what a detector counts there against the energy. The width of the peaks is that of the instrument.',
  diffraction:
    'What a powder diffractometer counts at each angle. Every peak belongs to planes of the crystal, named by the three numbers above it. Magnetic peaks fade towards large angles, because the electrons with the moments fill a whole shell and not a point.',
};
const INTENSITY = 'barn / (sr meV)';

/* three numbers that stay on one line */
const together = hkl => hkl.replaceAll(' ', '\u00a0');

/* rows of numbers in a text; lines without numbers are skipped */
export const numberRows = text =>
  text
    .split('\n')
    .map(l => l.replace(/[#!%].*/, '').match(/[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?/g))
    .filter(r => r && r.length > 1)
    .map(r => r.map(Number));

/* a and b of measured = a * curve + b with the smallest sum of squares; a flat background is all that is added */
export function fitScale(x, y, X, Y) {
  const at = v => {
    const i = X.findIndex(u => u >= v);
    if (i < 0 || (i === 0 && X[0] > v)) return null;
    return i ? Y[i - 1] + ((v - X[i - 1]) / (X[i] - X[i - 1])) * (Y[i] - Y[i - 1]) : Y[0];
  };
  const L = x.map((v, i) => [at(v), y[i]]).filter(([c]) => c != null && Number.isFinite(c));
  const mean = k => L.reduce((s, p) => s + p[k], 0) / L.length;
  const [c, m] = [mean(0), mean(1)];
  const top = L.reduce((s, p) => s + (p[0] - c) * (p[1] - m), 0);
  const all = L.reduce((s, p) => s + (p[0] - c) ** 2, 0);
  return L.length > 2 && top > 0 ? { a: top / all, b: m - (top / all) * c } : null;
}

class Spectrometer {
  constructor(id, x, runs) {
    Object.assign(this, { id, x, runs });
    const old = S.mem.neutrons && S.mem.neutrons.id === id ? S.mem.neutrons : null;
    this.q = old || {
      id,
      kind: x.waves ? 'crystal' : 'diffraction',
      T: x.T,
      zone: (x.zones[0] || {}).hkl,
      path: '',
      isotopes: {},
      angles: [3, 140],
      wavelength: 1.5406,
      charge: 2,
      own: false,
      bright: 1,
      peak: 0.35,
      measured: {},
    };
    S.mem.neutrons = this.q;
    this.views = h('div');
    this.main = h('div.gap');
    this.side = h('div.gap');
    this.warm = h('p.muted.small');
    this.later = later(() => this.load(), 450);
  }

  /* rows of measured numbers for the experiment on show, those with so many columns */
  points(columns) {
    const text = this.q.measured[this.q.kind] || '';
    if (text !== this.text) this.rows = numberRows(text);
    this.text = text;
    return columns ? this.rows.filter(r => r.length === columns) : this.rows;
  }

  /* measured intensities, scaled to a computed curve: points, or a line where they are dense */
  measured(slot, X, Y) {
    const L = this.points(2);
    const x = L.map(p => p[0]);
    const y = L.map(p => p[1]);
    const fit = L.length > 2 && fitScale(x, y, X, Y);
    const dense = L.length > 120;
    return (
      fit && {
        name: 'Measured, scaled',
        x,
        y: y.map(v => (v - fit.b) / fit.a),
        points: !dense,
        line: dense,
        width: 1.2,
        slot,
      }
    );
  }

  set(changes, redraw) {
    Object.assign(this.q, changes);
    this.token = (this.token || 0) + 1; // an answer on its way belongs to the old settings
    this.main.classList.add('busy');
    if (redraw) this.drawSide();
    this.later();
  }

  start(box) {
    const { q } = this;
    add(box, [
      head('Neutrons', 'What a spectrometer records of a crystal, worked out from a finished run.'),
      h(
        'div.grid.side',
        h('div.gap', this.views, this.main),
        h('div.stick.gap', h('div.card.gap', this.side)),
      ),
    ]);
    if (!NEUTRON_VIEWS.some(([k]) => k === q.kind)) q.kind = 'crystal';
    this.drawSide();
    this.load();
  }

  /* ---- settings */
  drawSide() {
    const { q, x } = this;
    const waves = q.kind !== 'diffraction';
    if (x.waves)
      clear(
        this.views,
        seg(NEUTRON_VIEWS, q.kind, v => this.set({ kind: v }, true), 'Experiment'),
      );
    clear(
      this.side,
      field(
        'Finished run',
        select(
          this.runs.map(r => [r.id, r.name + (isExample(r.id) ? ' (example)' : '')]),
          this.id,
          v => go('neutrons?run=' + encodeURIComponent(v)),
        ),
      ),
      !x.waves && h('p.muted.small', x.why),
      (waves || !x.magnetic) &&
        numField(
          'Temperature (K)',
          q.T,
          v => {
            this.set({ T: v });
            clear(this.warm, this.warmth());
          },
          { min: 0, step: 10 },
        ),
      clear(this.warm, this.warmth()),
      q.kind === 'crystal' && this.pathFields(),
      !waves &&
        numField(
          'Wavelength (Å)',
          q.wavelength,
          v => this.set({ wavelength: v }),
          { min: 0.2, max: 20, step: 0.1 },
          'Neutrons of 1.54 Å carry 34 meV.',
        ),
      !waves &&
        numField(
          'Width of the peaks (°)',
          q.peak,
          v => {
            q.peak = v;
            this.drawPeaks();
          },
          { min: 0.05, max: 5, step: 0.05 },
        ),
      h(
        'div.stack',
        waves &&
          more('Spectrometer', q.incoming ? `${q.incoming} meV` : 'energy, width, angles', () =>
            this.instrument(),
          ),
        x.magnetic
          ? more('Moments', 'ion, domains', () => this.moments())
          : more('Isotopes', '', () => this.isotopes()),
      ),
    );
  }

  warmth() {
    const { q, x } = this;
    if (!x.magnetic || !x.order_T) return null;
    return q.T > 0.4 * x.order_T
      ? `The moments order near ${fmt(x.order_T, 2)} K. Spin waves of this kind describe temperatures well below that.`
      : null;
  }

  pathFields() {
    const { q, x } = this;
    const own = !!q.path;
    const name = z => `${z.hkl}${z.share < 0.995 ? ` (${Math.round(100 * z.share)} %)` : ''}`;
    return [
      !own &&
        field(
          'Around the Bragg peak',
          select([...x.zones.map(z => [z.hkl, name(z)]), ['0 0 0', '0 0 0']], q.zone, v =>
            this.set({ zone: v }),
          ),
          'The usual path of the band structure, moved to a peak where waves are bright.',
        ),
      textField(
        'Own path',
        q.path,
        v => {
          const was = !!q.path;
          this.set({ path: v });
          if (was !== !!v) later(() => document.activeElement.tagName !== 'INPUT' && this.drawSide(), 0)();
        },
        'h k l of the usual cell, such as 2 0 0, 3 0 0, 3 1 0',
        FORMULA,
      ),
    ];
  }

  instrument() {
    const { q } = this;
    const free = v => (v > 0 ? v : null);
    return h(
      'div.gap',
      numField(
        'Energy of the neutrons (meV)',
        q.incoming || '',
        v => this.set({ incoming: free(v) }),
        { min: 0 },
        'Empty: everything can be reached. With a value, the parts that no detector sees turn grey, and slow outgoing neutrons count less.',
      ),
      numField(
        'Energy width (meV)',
        q.width || '',
        v => this.set({ width: free(v) }),
        { min: 0 },
        'Full width at half maximum. Empty: 3 % of the energy of the neutrons.',
      ),
      h(
        'div.fields',
        numField('Smallest angle (°)', q.angles[0], v => this.set({ angles: [v, q.angles[1]] }), { min: 0 }),
        numField('Largest angle (°)', q.angles[1], v => this.set({ angles: [q.angles[0], v] }), { max: 180 }),
      ),
      check(
        'Neutrons that gain energy too',
        !!q.gain,
        v => this.set({ gain: v }),
        'Below zero: the crystal gives a wave away. Only warm crystals can.',
      ),
      !this.x.magnetic &&
        check(
          'Nuclei one by one, and several vibrations at once',
          !!q.own,
          v => this.set({ own: v }),
          'The smooth part below the lines. Hydrogen and vanadium show little else.',
        ),
    );
  }

  isotopes() {
    const { q, x } = this;
    return h(
      'div.gap',
      x.nuclei.map(n => {
        const all = Object.entries(n.isotopes);
        const now = () => n.isotopes[q.isotopes[n.symbol]] || n;
        const hint = h('span.hint');
        const say = () => {
          const i = now();
          hint.textContent = `Scattering length ${fmt(i.b, 4)} fm, alone ${fmt(i.inc, 3)} barn, absorbs ${fmt(i.abs, 3)} barn`;
        };
        say();
        return h(
          'label.f',
          h('span', n.symbol),
          select(
            [
              ['', 'As in nature'],
              ...all.map(([A, i]) => [A, `${A}${i.share ? `, ${fmt(i.share, 3)} % of it` : ', made'}`]),
            ],
            q.isotopes[n.symbol] || '',
            v => {
              const L = { ...q.isotopes };
              if (v) L[n.symbol] = +v;
              else delete L[n.symbol];
              this.set({ isotopes: L });
              say();
            },
          ),
          hint,
        );
      }),
      x.nuclei.some(n => n.resonant) &&
        h(
          'p.muted.small',
          `${x.nuclei
            .filter(n => n.resonant)
            .map(n => n.symbol)
            .join(
              ' and ',
            )} absorbs so strongly that its scattering length changes with the energy of the neutrons. The value here is for slow ones.`,
        ),
    );
  }

  moments() {
    const { q, x } = this;
    const charges = [...new Set(Object.values(x.ions).flat())].sort((a, b) => a - b);
    return h(
      'div.gap',
      charges.length > 0 &&
        field(
          'Charge of the ion',
          select(
            charges.map(c => [c, c ? `${c}+` : 'neutral, in a metal']),
            q.charge,
            v => this.set({ charge: +v }),
          ),
          'Sets how fast the magnetic part fades with the momentum. The difference is small.',
        ),
      x.axis
        ? check(
            'Many domains',
            !!q.domains,
            v => this.set({ domains: v }),
            'The average over all directions of the moments. Without it they point along the axis that the run found.',
          )
        : h(
            'p.muted.small',
            'The run does not settle along which axis the moments point, so this is the average over all directions.',
          ),
    );
  }

  /* ---- the measurement */
  async load() {
    const { q } = this;
    const token = (this.token = (this.token || 0) + 1);
    this.main.classList.add('busy');
    let d;
    try {
      d = await api('neutrons', { ...q, measured: undefined, bright: undefined });
    } catch (e) {
      if (token !== this.token) return;
      this.main.classList.remove('busy');
      clear(this.main, h('div.msg.bad', e.message));
      return;
    }
    if (token !== this.token) return;
    this.main.classList.remove('busy');
    this.d = d;
    if (q.kind === 'diffraction') this.drawPattern();
    else {
      /* intensity at column i and row j; null where no detector looks */
      const z = new Uint16Array(bytes(d.z.data));
      d.value = (i, j) => {
        const v = z[i * d.E.n + j];
        return v === 65535 ? null : d.z.max * (v / 65534) ** 2;
      };
      this.top = d.E.from + d.E.step * (d.E.n - 1);
      /* close to a Bragg peak slow waves outshine all others: the colours follow the middle one of the columns */
      const peaks = d.x.map((_, i) => {
        let top = 0;
        for (let j = 0; j < d.E.n; j++) top = Math.max(top, d.value(i, j) || 0);
        return top;
      });
      const seen = peaks.filter(v => v > 0).sort((a, b) => a - b);
      this.usual = seen[Math.floor(seen.length / 2)] || 1;
      if (!(this.at >= 0 && this.at < d.x.length)) this.at = this.brightest();
      this.drawMap();
    }
  }

  brightest() {
    const { d } = this;
    const { n } = d.E;
    const sums = d.x.map((_, i) => {
      let s = 0;
      for (let j = 0; j < n; j++) s += d.value(i, j) || 0;
      return s;
    });
    /* not at a Bragg peak itself, where slow waves outshine everything */
    const sorted = [...sums].sort((a, b) => a - b);
    const want = sorted[Math.floor(0.8 * sorted.length)];
    return sums.reduce((best, s, i) => (Math.abs(s - want) < Math.abs(sums[best] - want) ? i : best), 0);
  }

  drawMap() {
    const { d, q } = this;
    const crystal = q.kind === 'crystal';
    const X = d.x;
    const wide = X[X.length - 1] - X[0];
    const column = x => Math.max(0, Math.min(X.length - 1, Math.round(((x - X[0]) / wide) * (X.length - 1))));
    const row = e => (e - d.E.from) / d.E.step;
    const near = (x, e) => {
      const within = (v, top) => Math.max(0, Math.min(top, v));
      const u = within(((x - X[0]) / wide) * (X.length - 1), X.length - 1);
      const i = Math.min(X.length - 2, Math.floor(u));
      const r = within(row(e), d.E.n - 1);
      const j = Math.min(d.E.n - 2, Math.floor(r));
      const four = [d.value(i, j), d.value(i, j + 1), d.value(i + 1, j), d.value(i + 1, j + 1)];
      if (four.includes(null)) return four[(u - i > 0.5 ? 2 : 0) + (r - j > 0.5 ? 1 : 0)];
      const [a, b] = [u - i, r - j];
      return (1 - a) * ((1 - b) * four[0] + b * four[1]) + a * ((1 - b) * four[2] + b * four[3]);
    };
    const key = h('div');
    const drawKey = () =>
      clear(
        key,
        rampKey('0', `${fmt(q.bright * this.usual, 2)} ${INTENSITY} or more, square-root scale`, t =>
          ramp(t),
        ),
      );
    const place = x => {
      const i = column(x);
      return crystal ? `At ${d.hkl[i].map(v => fmt(v, 3)).join(' ')}` : `At ${fmt(X[i], 3)} 1/Å`;
    };
    const map = heat({
      title: crystal ? 'Single crystal along the path' : 'Powder',
      read: READ_NEUTRONS[q.kind],
      file: `neutrons-${q.kind}`,
      height: 440,
      x: [X[0], X[X.length - 1]],
      y: [d.E.from, this.top],
      z: [[0], [0]],
      max: 1,
      xticks: crystal ? this.ticks() : null,
      xlabel: crystal ? 'Momentum' : 'Momentum (1/Å)',
      ylabel: 'Energy given to the crystal (meV)',
      paint: () => {
        const none = isDark() ? [44, 46, 50] : [232, 232, 234];
        const end = q.bright * this.usual;
        return (x, e) => {
          const v = near(x, e);
          return v == null ? none : ramp(Math.sqrt(v / end));
        };
      },
      tell: (x, e) => {
        const v = near(x, e);
        return `${place(x)}: ${v == null ? 'no detector looks here' : `${fmt(v, 3)} ${INTENSITY}`}`;
      },
      on: x => {
        this.at = column(x);
        this.handle.value = this.at;
        map.redraw();
        this.drawCut();
      },
      over: (s, px, py) => {
        const mark = (x1, y1, x2, y2, more_) =>
          s.append(h('line', { x1, y1, x2, y2, stroke: 'var(--accent)', 'stroke-width': 1.5, ...more_ }));
        mark(px(X[this.at]), py(d.E.from), px(X[this.at]), py(this.top), { 'stroke-dasharray': '6 5' });
        if (q.lines && d.lines)
          for (let m = 0; m < d.lines[0].length; m++) {
            const L = d.lines
              .map((e, i) => [px(X[i]), py(e[m])])
              .map(([a, b], i) => `${i ? 'L' : 'M'}${a.toFixed(1)} ${b.toFixed(1)}`);
            s.append(
              h('path', {
                d: L.join(''),
                fill: 'none',
                stroke: 'var(--ink3)',
                'stroke-width': 0.8,
                opacity: 0.8,
              }),
            );
          }
        for (const r of this.points(crystal ? 4 : 3)) {
          const [x, e] = crystal ? [this.along(r), r[3]] : [r[0], r[1]];
          if (x == null || e < d.E.from || e > this.top || x < X[0] || x > X[X.length - 1]) continue;
          s.append(
            h('circle', {
              cx: px(x),
              cy: py(e),
              r: 4,
              fill: 'var(--s2)',
              stroke: 'var(--surface)',
              'stroke-width': 1.5,
            }),
          );
        }
      },
      key,
    });
    drawKey();
    this.cut = h('div');
    this.handle = slider(
      this.at,
      v => {
        this.at = v;
        map.redraw();
        this.drawCut();
      },
      { min: 0, max: X.length - 1, step: 1, 'aria-label': 'Place of the cut' },
    );
    clear(
      this.main,
      map,
      h(
        'div.fields',
        field(
          'Where the colours end',
          slider(
            Math.log10(q.bright),
            v => {
              q.bright = 10 ** v;
              map.redraw();
              drawKey();
            },
            { min: -2, max: 2, step: 0.05, 'aria-label': 'Where the colours end' },
          ),
          'To the left faint waves come out.',
        ),
        field('Place of the cut', this.handle),
      ),
      crystal &&
        d.lines &&
        check('Lines for all waves, also those that neutrons do not see', !!q.lines, v => {
          q.lines = v;
          map.redraw();
        }),
      this.cut,
      this.compare(),
      h(
        'div.row',
        h('button', { onclick: () => this.save() }, 'Save the numbers'),
        h('a.small', { href: '#/guide/neutrons' }, 'About neutron scattering'),
      ),
    );
    this.place = place;
    this.drawCut();
  }

  /* the map as columns, with what it was computed for on top */
  save() {
    const { d, q } = this;
    const crystal = q.kind === 'crystal';
    const rows = [
      `# DFT Studio, run ${this.id}: neutrons, ${crystal ? 'single crystal' : 'powder'}, ${q.T} K, energy width ${fmt(d.width, 3)} meV${q.incoming ? `, neutrons of ${q.incoming} meV` : ''}`,
      `# ${crystal ? 'h k l' : 'Q (1/A)'}, energy given to the crystal (meV), intensity (barn / (sr meV) per cell; nan: no detector)`,
    ];
    d.x.forEach((x, i) => {
      const at = crystal ? d.hkl[i].map(v => v.toFixed(4)).join(' ') : x.toFixed(4);
      for (let j = 0; j < d.E.n; j++)
        rows.push(
          `${at} ${(d.E.from + j * d.E.step).toFixed(3)} ${d.value(i, j)?.toExponential(3) ?? 'nan'}`,
        );
    });
    save(`neutrons-${q.kind}.txt`, rows.join('\n') + '\n');
  }

  ticks() {
    const { ticks } = this.d;
    /* two points at the same place, where the path jumps, share a label */
    const out = [];
    for (const [x, t] of ticks) {
      const name = t === 'G' ? 'Γ' : t;
      const last = out[out.length - 1];
      if (last && Math.abs(last[0] - x) < 1e-6) last[1] += last[1] === name ? '' : `|${name}`;
      else out.push([x, name]);
    }
    return out;
  }

  /* where on the path a measured point h k l lies, null if it is further away than 0.05 */
  along([a, b, c]) {
    const { hkl, x } = this.d;
    let best = [0.05, null];
    hkl.forEach((p, i) => {
      const far = Math.hypot(p[0] - a, p[1] - b, p[2] - c);
      if (far < best[0]) best = [far, x[i]];
    });
    return best[1];
  }

  drawCut() {
    const { d } = this;
    const e = Array.from({ length: d.E.n }, (_, j) => d.E.from + j * d.E.step);
    const y = e.map((_, j) => d.value(this.at, j));
    const seen = y.some(v => v != null);
    clear(
      this.cut,
      seen
        ? chart({
            title: this.place(d.x[this.at]),
            read: READ_NEUTRONS.cut,
            file: 'neutrons-cut',
            height: 230,
            x: { label: 'Energy given to the crystal (meV)', lim: [e[0], e[e.length - 1]] },
            y: { label: INTENSITY, zero: true },
            series: [
              { name: 'Computed', x: e, y, width: 1.8 },
              this.measured(
                1,
                e,
                y.map(v => v ?? NaN), // where no detector looks, nothing is compared
              ),
            ],
          })
        : h('p.muted', 'No detector looks at this momentum with neutrons of this energy.'),
    );
  }

  /* ---- measured data */
  compare() {
    const { q } = this;
    const help = {
      crystal:
        'Two columns: energy and intensity, drawn into the lower plot. Four columns: h, k, l and energy, drawn as dots on the path.',
      powder:
        'Two columns: energy and intensity, drawn into the lower plot. Three columns: momentum, energy and intensity, drawn as dots on the map.',
      diffraction: 'Two columns: angle 2θ and intensity.',
    }[q.kind];
    const said = h('p.muted.small');
    const say = () => {
      const n = this.points().length;
      said.textContent = n ? `${n} rows. Intensities are scaled to fit, with a flat background.` : '';
    };
    const read = text => {
      q.measured[q.kind] = text;
      say();
      if (q.kind === 'diffraction') this.drawPeaks();
      else {
        this.drawCut();
        this.main.querySelector('.chart').redraw();
      }
    };
    const area = h('textarea', {
      rows: 5,
      class: 'mono',
      spellcheck: 'false',
      placeholder: 'Paste columns of numbers here',
      'aria-label': 'Measured data',
      oninput: e => read(e.target.value),
    });
    area.value = q.measured[q.kind] || '';
    say();
    return more('Compare with a measurement', 'paste your data', () =>
      h(
        'div.gap',
        h('p.small', help),
        area,
        h('input', {
          type: 'file',
          'aria-label': 'File with measured data',
          onchange: guard(async e => {
            const f = e.target.files[0];
            if (!f) return;
            area.value = (await f.text()).slice(0, 2e6);
            read(area.value);
          }),
        }),
        said,
      ),
    );
  }

  /* ---- diffraction */
  drawPattern() {
    const { d, x } = this;
    this.peaks = h('div');
    clear(
      this.main,
      this.peaks,
      this.compare(),
      more('Peaks', `${d.peaks.length} of them`, () =>
        table(
          ['Planes', '2θ (°)', 'Spacing (Å)', 'Nuclear', ...(x.magnetic ? ['Magnetic'] : [])],
          d.peaks.map(p => [
            together(p.hkl),
            p.tt.toFixed(2),
            p.d.toFixed(4),
            fmt(p.nuclear, 3),
            ...(x.magnetic ? [fmt(p.magnetic, 3)] : []),
          ]),
          { num: [1, 2, 3, 4], scroll: true },
        ),
      ),
      d.others && d.others.length > 1 && this.arrangements(),
    );
    this.drawPeaks();
  }

  drawPeaks() {
    const { d, x } = this;
    const width = this.q.peak > 0 ? this.q.peak : 0.35;
    const far = 120;
    const t = Array.from({ length: 2401 }, (_, i) => (i * far) / 2400);
    const line = key => {
      const y = new Float64Array(t.length);
      for (const p of d.peaks)
        for (
          let i = Math.max(0, Math.ceil((p.tt - 4 * width) * 20));
          i <= Math.min(2400, (p.tt + 4 * width) * 20);
          i++
        )
          y[i] += p[key] * Math.exp(-4 * Math.LN2 * ((t[i] - p.tt) / width) ** 2);
      return [...y];
    };
    const nuclear = line('nuclear');
    const magnetic = x.magnetic && line('magnetic');
    const both = magnetic ? nuclear.map((v, i) => v + magnetic[i]) : nuclear;
    /* names of the strongest peaks that have room */
    const named = [];
    for (const p of [...d.peaks].sort((a, b) => b.nuclear + b.magnetic - a.nuclear - a.magnetic))
      if (named.length < 9 && named.every(o => Math.abs(o.tt - p.tt) > 6)) named.push(p);
    clear(
      this.peaks,
      chart({
        title: 'Powder pattern',
        read: READ_NEUTRONS.diffraction,
        file: 'neutron-pattern',
        height: 340,
        x: { label: 'Diffraction angle 2θ (degrees)', lim: [5, far] },
        y: { label: 'Intensity (strongest = 100)', zero: true },
        series: [
          { name: magnetic ? 'Nuclei' : 'Computed', x: t, y: nuclear, width: 1.6 },
          magnetic && { name: 'Moments', x: t, y: magnetic, width: 1.6, slot: 1 },
          this.measured(2, t, both),
        ],
        texts: named.map(p => ({ x: p.tt, y: Math.max(p.nuclear, p.magnetic), text: p.hkl, dy: -6 })),
      }),
    );
  }

  /* magnetic peaks of every arrangement that the run computed: those that differ decide between them */
  arrangements() {
    const { others } = this.d;
    const rows = new Map();
    others.forEach((o, i) =>
      o.peaks.forEach(p => {
        const key = p.d.toFixed(3);
        if (!rows.has(key)) rows.set(key, { hkl: p.hkl, tt: p.tt, nuclear: 0, m: others.map(() => 0) });
        const r = rows.get(key);
        r.m[i] = p.magnetic;
        r.nuclear = Math.max(r.nuclear, p.nuclear);
      }),
    );
    const L = [...rows.values()]
      .filter(r => Math.max(...r.m) > 1)
      .sort((a, b) => Math.max(...b.m) - Math.min(...b.m) - Math.max(...a.m) + Math.min(...a.m))
      .slice(0, 12)
      .sort((a, b) => a.tt - b.tt);
    return more('Which peaks tell the arrangements apart', others.map(o => o.name).join(', '), () =>
      h(
        'div.gap',
        h(
          'p.small',
          'Magnetic intensity of each arrangement that the run computed, averaged over domains, with the strongest peak of its pattern at 100. A peak that only one of them has decides.',
        ),
        table(
          ['Planes', '2θ (°)', ...others.map(o => o.name)],
          L.map(r => [together(r.hkl), r.tt.toFixed(1), ...r.m.map(v => (v < 0.05 ? '–' : fmt(v, 2)))]),
          { num: [1, ...others.map((_, i) => i + 2)], scroll: true },
        ),
      ),
    );
  }
}

/* #/neutrons?run=RUN */
page('neutrons', async (box, r) => {
  add(box, [
    head('Neutrons', 'What a spectrometer records of a crystal.'),
    h('p.muted.small.wait', 'Loading…'),
  ]);
  const { runs } = await api('neutron_runs');
  const first = runs.find(x => x.id === r.q.run) || runs[0];
  if (!first) {
    clear(box, [
      head('Neutrons', 'What a spectrometer records of a crystal.'),
      h(
        'div.card.gap',
        h('h2', 'It needs a finished run first'),
        h('p', 'Vibrations show up as lines of lattice waves, an order of moments as spin waves.'),
        h(
          'div.row',
          h('a.btn', { href: '#/new?goal=phonons' }, goal('phonons').name),
          h('a.btn', { href: '#/new?goal=magnetic' }, goal('magnetic').name),
        ),
      ),
    ]);
    return;
  }
  const x = await api('neutrons?id=' + encodeURIComponent(first.id));
  clear(box);
  new Spectrometer(first.id, x, runs).start(box);
});
