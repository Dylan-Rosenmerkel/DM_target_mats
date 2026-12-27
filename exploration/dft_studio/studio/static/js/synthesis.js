/* Can a crystal be made, and how? The energies of a finished run on stability with heat, gases, starting materials and first small crystals.
   Numbers come from synthesis.py. */
import { api, later } from './api.js';
import { chart, slot } from './charts.js';
import { isDark } from './colors.js';
import { add, clear, css, h } from './dom.js';
import { field, select, slider } from './fields.js';
import { heat } from './maps.js';
import { head, more, table, tag } from './pieces.js';
import { go, page } from './route.js';
import { subscripts } from './stability.js';
import { goal, isExample, S } from './state.js';
import { repeat } from './status.js';
import { fmt, sup } from './text.js';

const READ_SYNTHESIS = {
  map: 'Every field is what the solid atoms settle into, given time, at that temperature and gas pressure. Inside the coloured field the material is what forms. Downwards the gas gets thinner and pulls atoms out of the crystal. Press a place in the picture to choose it for everything else on this page.',
  heat: 'How far the material lies from the best mixture of other phases. Below the zero line it holds together, above it falls apart, given time. The dashed lines show how far off the computed curve may be.',
  window:
    'Each axis says how rich the surroundings are in that element: zero is the pure element, further down is poorer. Inside the outline the material forms. At each side the phase written there takes over.',
  hill: 'The first few atoms of a new crystal are nearly all surface, which costs energy. Only past a certain size does growing pay. The curve is the height of that hill for the shape of lowest surface energy. Below the dashed line crystals start by themselves within seconds, above it they need a seed or a plate to start on.',
};
const SAID = {
  good: ['Yes', 'ok'],
  unsure: ['Close', 'warn'],
  bad: ['No', 'bad'],
  open: ['Not known', ''],
};
const GAS_NAME = { O: 'oxygen', N: 'nitrogen', H: 'hydrogen', F: 'fluorine', Cl: 'chlorine' };
/* the share of the gas in air, for a line in the picture */
const IN_AIR = { O: 0.21, N: 0.78 };
const power = v => `10${sup(Math.round(v))}`;
const pressure = v => (v > 0.01 && v < 1000 ? `${fmt(v, 2)} bar` : `${power(Math.log10(v))} bar`);

class Making {
  constructor(id, runs) {
    Object.assign(this, { id, runs });
    const old = S.mem.synthesis;
    this.q = old && old.id === id ? old : { id, T: 1000, p: {}, start: null };
    S.mem.synthesis = this.q;
    this.top = h('div.gap');
    this.main = h('div.gap');
    this.side = h('div.gap');
    this.later = later(() => this.load(), 250);
  }

  async start(box) {
    add(box, [
      h('div.grid.side', h('div.gap', this.top, this.main), h('div.stick.gap', h('div.card.gap', this.side))),
    ]);
    await this.load();
  }

  async load() {
    const token = (this.token = (this.token || 0) + 1);
    this.main.classList.add('busy');
    let d;
    try {
      d = await api('synthesis', { id: this.id, T: this.q.T, p: this.q.p });
    } catch (e) {
      if (token !== this.token) return;
      clear(this.main, h('div.msg.bad', e.message));
      this.main.classList.remove('busy');
      if (!this.d) this.drawSide([]);
      return;
    }
    if (token !== this.token) return;
    const first = !this.d;
    this.d = d;
    if (first) this.drawSide(d.gases);
    this.drawTop();
    this.drawMain();
    this.main.classList.remove('busy');
  }

  set(changes) {
    Object.assign(this.q, changes);
    this.later();
  }

  /* ---- the conditions */
  drawSide(gases) {
    const { q } = this;
    const degree = h('b');
    const say = () => (degree.textContent = `${Math.round(q.T)} K (${Math.round(q.T - 273.15)} °C)`);
    this.warm = slider(
      q.T,
      v => {
        this.set({ T: +v });
        say();
      },
      { min: 300, max: 2000, step: 10, 'aria-label': 'Temperature' },
    );
    say();
    this.follow = say;
    this.thick = {};
    clear(
      this.side,
      field(
        'Finished run',
        select(
          this.runs.map(r => [r.id, r.name + (isExample(r.id) ? ' (example)' : '')]),
          this.id,
          v => go('synthesis?run=' + encodeURIComponent(v)),
        ),
      ),
      h('label.f', h('span', 'Temperature'), this.warm, degree),
      gases.map(e => {
        const text = h('b');
        const now = () => (text.textContent = pressure(q.p[e] || 1));
        const s = slider(
          Math.log10(q.p[e] || 1),
          v => {
            this.set({ p: { ...q.p, [e]: 10 ** v } });
            now();
          },
          { min: -25, max: 3, step: 0.1, 'aria-label': `Pressure of ${GAS_NAME[e]}` },
        );
        now();
        this.thick[e] = [s, now];
        return h('label.f', h('span', `Pressure of ${GAS_NAME[e]}`), s, text);
      }),
    );
  }

  /* a new calculation on the same crystal */
  async compute(what) {
    const { job } = await api('job?id=' + encodeURIComponent(this.id));
    repeat(job, { goal: what });
  }

  /* chosen in the picture */
  pick(e, T, p) {
    const { q } = this;
    this.set({ T: Math.round(Math.min(2000, Math.max(300, T)) / 10) * 10, p: { ...q.p, [e]: 10 ** p } });
    this.warm.value = q.T;
    this.follow();
    this.thick[e][0].value = p;
    this.thick[e][1]();
  }

  /* ---- the answer */
  drawTop() {
    const { d } = this;
    const v = d.verdict;
    /* being lowest is good, so there "No" is the good answer */
    const answer = e => (e.key === 'hull' && { good: 'No', bad: 'Yes' }[e.state]) || SAID[e.state][0];
    const reason = text => text.replace(/^(Yes|No)[.,] /, '').replace(/^\w/, c => c.toUpperCase());
    const missing = e =>
      e.goal
        ? h('button.sm', { onclick: () => this.compute(e.goal) }, 'Compute them')
        : e.run && e.run !== this.id
          ? h('a.sm', { href: '#/run/' + encodeURIComponent(e.run) }, 'The run')
          : null;
    clear(
      this.top,
      head(`Can ${subscripts(d.formula)} be made?`, 'What the energies of a finished run say.'),
      h('div.answer', h('p.word', v.word), h('p', v.text), v.note && h('p.muted', v.note)),
      h(
        'div.asked',
        d.evidence.map(e =>
          h(
            'div',
            h('b', e.title),
            h('div', tag(SAID[e.state][1], answer(e)), h('span', subscripts(reason(e.text)))),
            missing(e),
          ),
        ),
      ),
    );
  }

  drawMain() {
    const { d } = this;
    const open = (this.open = this.open || new Set());
    const fold = (title, hint, body) => {
      const f = more(title, hint, body, open.has(title));
      f.addEventListener('toggle', () => (f.open ? open.add(title) : open.delete(title)));
      return f;
    };
    const gas = d.maps.length;
    clear(
      this.main,
      gas ? d.maps.map(m => this.map(m)) : this.warmthChart(),
      h(
        'div.card.stack',
        gas > 0 && fold('How firmly it holds together', 'against temperature', () => this.warmthChart()),
        fold('Ways to make it', this.waysHint(), () => this.ways()),
        d.window && fold('How rich in each element', 'the range in which it forms', () => this.windowView()),
        fold('The first small crystals', d.first ? 'the hill they climb' : 'needs its faces', () =>
          this.hill(),
        ),
        fold('Something to grow it on', 'crystals whose spacing fits', () => this.plates()),
        fold('What this rests on', `${d.functional}, ${d.phases.length} phases`, () => this.basis()),
      ),
    );
  }

  /* ---- temperature and gas */
  map(m) {
    const { q } = this;
    const [X, Y] = [m.T, m.p];
    const at = (A, v) =>
      Math.max(
        0,
        Math.min(A.length - 1, Math.round(((v - A[0]) / (A[A.length - 1] - A[0])) * (A.length - 1))),
      );
    const there = (x, y) => m.which[at(Y, y)][at(X, x)];
    /* the material has the one strong colour; the others are greys, told apart by their names */
    const others = m.names.map((_, i) => i).filter(i => i !== m.mine);
    const mix = isDark() ? [46, 82] : [240, 206];
    const colour = m.names.map((_, i) => {
      if (i === m.mine) return isDark() ? [38, 92, 150] : [150, 196, 240];
      const k = others.indexOf(i);
      const g = mix[0] + ((mix[1] - mix[0]) * (k % 4)) / 3;
      return [g, g, g];
    });
    return heat({
      title: `What forms at each temperature and pressure of ${GAS_NAME[m.element]}`,
      read: READ_SYNTHESIS.map,
      file: `gas-map-${m.element}`,
      height: 360,
      key: h('p.muted.small', 'Press a place to choose it.'),
      x: X,
      y: Y,
      z: [[0], [0]],
      max: 1,
      numbers: () => [
        ['Temperature (K)', `Pressure of ${m.element}₂ (bar, power of ten)`, 'What forms'],
        ...X.flatMap((x, i) => Y.map((y, j) => [x, y, m.names[m.which[j][i]]])),
      ],
      xlabel: 'Temperature (K)',
      ylabel: `Pressure of ${m.element}₂ (bar, power of ten)`,
      paint: () => (x, y) => colour[there(x, y)],
      tell: (x, y) => subscripts(m.names[there(x, y)]),
      on: (x, y) => this.pick(m.element, x, y),
      over: (svg, px, py) => {
        const put = (x, y, t, a = {}) => {
          const e = h('text', { x, y, 'font-size': 14, fill: 'var(--ink)', 'text-anchor': 'middle', ...a });
          e.textContent = subscripts(t);
          svg.append(e);
        };
        /* each name where its field is widest */
        m.names.forEach((n, i) => {
          let best = [0, 0, 0];
          m.which.forEach((row, j) => {
            if (j < 3 || j > Y.length - 4) return;
            let from = -1;
            for (let k = 0; k <= row.length; k++) {
              if (row[k] === i && from < 0) from = k;
              if (row[k] !== i && from >= 0) {
                /* rows of the same field above and below: the name wants to stand clear of the edges */
                const mid = (from + k - 1) >> 1;
                let r = 0;
                while (
                  r < 45 &&
                  (m.which[j - r - 1] || [])[mid] === i &&
                  (m.which[j + r + 1] || [])[mid] === i
                )
                  r++;
                const room = Math.min(k - from, 6 * r);
                if (room > best[0]) best = [room, mid, j];
                from = -1;
              }
            }
          });
          const wide = px(X[1]) - px(X[0]);
          if (best[0] * wide > 7.5 * n.length)
            put(px(X[best[1]]), py(Y[best[2]]) + 5, n, i === m.mine ? { 'font-weight': 600 } : {});
        });
        if (IN_AIR[m.element]) {
          const y = py(Math.log10(IN_AIR[m.element]));
          svg.append(
            h('line', {
              x1: px(X[0]),
              x2: px(X[X.length - 1]),
              y1: y,
              y2: y,
              stroke: 'var(--ink3)',
              'stroke-dasharray': '5 4',
            }),
          );
          put(px(X[X.length - 1]) - 6, y - 5, 'as in air', {
            'text-anchor': 'end',
            'font-size': 13,
            fill: 'var(--ink2)',
          });
        }
        svg.append(
          h('circle', {
            cx: px(q.T),
            cy: py(Math.log10(q.p[m.element] || 1)),
            r: 6,
            fill: 'var(--ink)',
            stroke: 'var(--surface)',
            'stroke-width': 2,
          }),
        );
      },
    });
  }

  warmthChart() {
    const { d } = this;
    const { T, total, higher, lower, ways } = d.heat;
    const band = [total.map((v, i) => v + higher[i]), total.map((v, i) => v - lower[i])];
    return h(
      'div.gap',
      chart({
        title: 'Distance to the best mixture of other phases',
        read: READ_SYNTHESIS.heat,
        file: 'held-together',
        height: 300,
        x: { label: 'Temperature (K)' },
        y: { label: 'meV per atom' },
        series: [
          { name: d.formula, x: T, y: total, width: 2.2, slot: 0 },
          { name: 'As far off as it may be', x: T, ys: band, width: 1.2, dash: '4 4', color: css('--ink3') },
        ],
        hlines: [{ y: 0, label: 'falls apart above', at: 'left', fit: true }],
        vlines: [{ x: d.T }],
      }),
      h(
        'p.small',
        'It would fall apart into ',
        ways.map((w, i) => [
          i > 0 && ', ',
          h('b', subscripts(w.into)),
          ways.length > 1 && ` (${Math.round(w.from)} to ${Math.round(w.to)} K)`,
        ]),
        '.',
      ),
    );
  }

  /* ---- starting materials */
  waysHint() {
    const n = this.d.routes.filter(r => r.drive > 0).length;
    return n
      ? `${n} ${n > 1 ? 'reactions run' : 'reaction runs'} by ${n > 1 ? 'themselves' : 'itself'} at ${this.d.T} K`
      : `none runs by itself at ${this.d.T} K`;
  }

  ways() {
    const { d } = this;
    const out = h('div');
    const chosen = new Set(this.q.start || (d.routes[0] ? d.routes[0].start : []));
    const rows = d.routes.map(r => [
      h('button.link', { onclick: () => this.powder(r.start, out) }, subscripts(r.text)),
      fmt(r.drive, 3),
      r.first && !r.direct ? subscripts(d.phases[r.first.phase]) : r.drive > 0 ? 'the material' : '–',
    ]);
    const chips = h(
      'div.chips',
      { role: 'group', 'aria-label': 'Starting materials' },
      d.phases.slice(1).map((n, i) => {
        const b = h(
          'button.chip',
          {
            type: 'button',
            'aria-pressed': String(chosen.has(i + 1)),
            onclick: () => {
              if (chosen.has(i + 1)) chosen.delete(i + 1);
              else chosen.add(i + 1);
              b.setAttribute('aria-pressed', String(chosen.has(i + 1)));
              if (chosen.size > 1) this.powder([...chosen], out);
            },
          },
          subscripts(n),
        );
        return b;
      }),
    );
    if (chosen.size > 1) this.powder([...chosen], out);
    return h(
      'div.gap',
      table(['Reaction', 'Drive (meV per atom)', 'Forms first'], rows, { num: [1] }),
      h(
        'p.muted.small',
        'The drive is the energy that is set free. Powders react in pairs, where two grains touch. If something else forms first, it uses up drive and can stay in the way.',
      ),
      d.phases.length > 3 && field('Or choose what goes into the crucible', chips),
      out,
    );
  }

  /* what a powder goes through */
  async powder(start, out) {
    this.q.start = start;
    const { d, q } = this;
    let x;
    try {
      x = await api('synthesis_path', { id: this.id, T: q.T, p: q.p, start });
    } catch (e) {
      x = { broken: e.message };
    }
    if (q.start !== start) return; // others were chosen in the meantime
    if (x.broken) {
      clear(out, h('p.muted.small', x.broken));
      return;
    }
    const names = [...new Set([x.start, ...x.steps.map(s => s.left)].flatMap(o => Object.keys(o)))];
    const mine = d.phases[0];
    const others = names.filter(n => n !== mine);
    const paint = n => (n === mine ? slot(0) : slot(1 + (others.indexOf(n) % 7)));
    const bar = (what, left) =>
      h(
        'div.stage',
        h('div.small', what),
        h(
          'div.shares',
          {
            role: 'img',
            'aria-label': Object.entries(left)
              .map(([n, v]) => `${n} ${Math.round(100 * v)} %`)
              .join(', '),
          },
          Object.entries(left).map(([n, v]) =>
            h(
              'div',
              { style: { flexGrow: v }, title: `${n}: ${fmt(100 * v, 3)} % of the atoms` },
              h('i', { style: { background: paint(n) } }),
              h('span', subscripts(n)),
            ),
          ),
        ),
      );
    const END = {
      material: 'Nothing but the material is left.',
      mixture:
        'The material forms, but part of the powder ends in a mixture that no longer reacts in pairs. Grinding it and heating it again helps.',
      stuck: 'The powder stops before the material forms: what formed on the way takes up the drive.',
    };
    clear(
      out,
      h(
        'div.gap',
        h('h3', 'What the powder goes through'),
        bar('At the start', x.start),
        x.steps.map(s =>
          bar(
            [
              subscripts(`${s.a} + ${s.b}`),
              ' → ',
              h('b', subscripts(s.into)),
              ` sets ${fmt(s.drive, 3)} meV per atom free`,
            ],
            s.left,
          ),
        ),
        h('p.small', x.steps.length ? END[x.ends] : 'No pair of these reacts at this temperature.'),
      ),
    );
  }

  /* ---- chemical potentials */
  windowView() {
    const w = this.d.window;
    if (!w.open)
      return h(
        'p',
        'At this temperature there is no range in which it forms: something else is always lower.',
      );
    if (w.elements.length === 1)
      return h(
        'div.gap',
        h(
          'p',
          `The energy of ${w.elements[0]} may lie between `,
          h('b', `${fmt(w.low, 3)} eV`),
          ' and ',
          h('b', `${fmt(w.high, 3)} eV`),
          ', counted from the pure element. Below, ',
          subscripts(w.ends[0]),
          ' forms, above, ',
          subscripts(w.ends[1]),
          '.',
        ),
        h(
          'p.muted.small',
          'The same numbers decide how many vacancies and dopants the crystal takes up: "Defects and doping" asks for them.',
        ),
      );
    const ring = [...w.corners, w.corners[0]];
    const [X, Y] = [0, 1].map(k => ring.map(c => c[k]));
    const span = L => Math.max(...L) - Math.min(...L);
    const roomy = L => [Math.min(...L) - 0.05 * span(L), Math.max(...L) + 0.05 * span(L)];
    const [cx, cy] = [0, 1].map(k => w.corners.reduce((s, c) => s + c[k], 0) / w.corners.length);
    /* names stand inside, next to the longer sides; the text below has all of them */
    const names = w.sides
      .map((text, i) => ({ text, x: (X[i] + X[i + 1]) / 2, y: (Y[i] + Y[i + 1]) / 2, i }))
      .filter(
        ({ text, i }) => text && Math.hypot((X[i] - X[i + 1]) / span(X), (Y[i] - Y[i + 1]) / span(Y)) > 0.2,
      )
      .map(({ text, x, y }) => ({
        text: subscripts(text),
        x: x + 0.22 * (cx - x),
        y: y + 0.22 * (cy - y),
        dy: 5,
      }));
    return h(
      'div.gap',
      chart({
        title: 'Where it forms',
        read: READ_SYNTHESIS.window,
        file: 'window',
        height: 320,
        x: { label: `${w.elements[0]} (eV, counted from the pure element)`, lim: roomy(X) },
        y: { label: `${w.elements[1]} (eV)`, lim: roomy(Y) },
        series: [{ x: X, y: Y, width: 2.2 }],
        texts: names,
      }),
      h('p.small', 'Beyond its sides: ', subscripts([...new Set(w.sides.filter(Boolean))].join(', ')), '.'),
      h(
        'p.muted.small',
        `The value for ${w.last} follows from the other two. The same numbers decide how many vacancies and dopants the crystal takes up.`,
      ),
    );
  }

  /* ---- nucleation */
  hill() {
    const f = this.d.first;
    if (!f)
      return h(
        'div.gap',
        h(
          'p',
          'A new crystal starts as a few atoms that are nearly all surface. How hard that is depends on the energy of its faces, which a run can find.',
        ),
        h('button', { onclick: () => this.compute('facets') }, goal('facets').name),
      );
    const peel =
      f.peel &&
      h(
        'p',
        'Pulling one layer off costs ',
        h('b', `${fmt(f.peel, 3)} meV/Å²`),
        f.peel < 30 ? ', about as little as graphite: sticky tape should do.' : '.',
      );
    return h(
      'div.gap',
      f.route && [
        h(
          'p',
          'With ',
          subscripts(f.route.text),
          ', a crystal starts to grow once it is ',
          h('b', `${fmt(f.route.across, 2)} Å`),
          ' across. ',
          f.route.across < 5
            ? 'That is a handful of atoms: starting is no obstacle, the atoms only have to meet.'
            : f.route.kT < f.most
              ? 'Crystals start by themselves.'
              : 'It hardly starts by itself: give it a seed or a plate.',
        ),
      ],
      f.drive &&
        chart({
          title: 'The hill in the way of the first crystals',
          read: READ_SYNTHESIS.hill,
          file: 'nucleation',
          height: 280,
          x: { label: 'Drive (meV per atom)', log: true },
          y: { label: `Hill at ${this.d.T} K (in units of kT)`, log: true },
          series: [{ x: f.drive, y: f.kT, width: 2.2 }],
          hlines: [{ y: f.most, label: 'starts by itself below' }],
          vlines: f.route ? [{ x: f.route.drive, label: 'the first reaction' }] : [],
        }),
      peel,
      h(
        'p.muted.small',
        'From the ',
        h('a', { href: '#/run/' + encodeURIComponent(f.run) }, 'run on its faces'),
        ', with the surface energies of clean faces at rest. In a solution or a melt they are smaller.',
      ),
    );
  }

  /* ---- plates to grow it on */
  plates() {
    const out = h('div', h('p.muted.small.wait', 'Comparing spacings…'));
    api('synthesis_plates?id=' + encodeURIComponent(this.id)).then(
      ({ plates }) =>
        clear(
          out,
          plates.length
            ? h(
                'div.gap',
                table(
                  ['Plate', 'Its face', 'Face of the crystal', 'Strain (%)', 'Shared cell (Å²)'],
                  plates.map(p => [
                    h('a', { href: '#/material/' + encodeURIComponent(p.id) }, p.on),
                    p.face,
                    p.mine,
                    fmt(p.strain, 2),
                    fmt(p.area, 3),
                  ]),
                  { num: [3, 4] },
                ),
                h(
                  'p.muted.small',
                  'Only the spacing of the atoms is compared. Whether the two also stick, and which atoms touch, a run on the interface tells: ',
                  h('a', { href: '#/interfaces' }, 'Interfaces'),
                  '.',
                ),
              )
            : h('p', 'None of the common plates fits within 4 %.'),
        ),
      e => clear(out, h('div.msg.bad', e.message)),
    );
    return out;
  }

  basis() {
    const { d } = this;
    const list = L => L.map((n, i) => [i > 0 && ', ', subscripts(n)]);
    return h(
      'div.gap',
      h(
        'p',
        'Compared with: ',
        list(d.phases.slice(1)),
        '. A phase that is not in this list cannot show up in any answer.',
      ),
      h(
        'p',
        d.computed.length ? ['Heat from computed vibrations: ', list(d.computed), '. '] : null,
        d.estimated.length
          ? [
              'Heat estimated from volume and masses (Bartel et al. 2018, about 0.05 eV per atom): ',
              list(d.estimated),
              '. A run of the vibrations replaces it.',
            ]
          : null,
      ),
      h(
        'p',
        'Elements and gases: measured free energies at 300 to 2000 K.',
        d.corrected ? ' The energy of the oxygen molecule carries the usual correction for PBE.' : '',
      ),
      d.left.length > 0 &&
        h('p.muted.small', `Left out of the run: ${d.left.map(x => x.name || x).join(', ')}.`),
      h(
        'p.muted.small',
        'Energies can rule a way out. They cannot promise that it works: how fast atoms move and what a melt does is not in them.',
      ),
      h(
        'div.row',
        h('a.btn', { href: '#/run/' + encodeURIComponent(this.id) }, 'The run'),
        h('a.btn', { href: '#/guide/synthesis' }, 'Guide'),
      ),
    );
  }
}

/* #/synthesis?run=RUN */
page('synthesis', async (box, r) => {
  add(box, h('p.muted.small.wait', 'Loading…'));
  const { runs } = await api('synthesis_runs');
  const first = runs.find(x => x.id === r.q.run) || runs[0];
  clear(box);
  if (!first) {
    add(box, [
      head('Can it be made?', 'What first principles say about the way to a crystal.'),
      h(
        'div.card.gap',
        h('h2', 'It needs a finished run first'),
        h(
          'p',
          'The run compares the crystal with its elements and with every other compound of them. It works for a crystal that nobody has made as well.',
        ),
        h('div.row', h('a.btn', { href: '#/new?goal=stability' }, goal('stability').name)),
      ),
    ]);
    return;
  }
  await new Making(first.id, runs).start(box);
});
