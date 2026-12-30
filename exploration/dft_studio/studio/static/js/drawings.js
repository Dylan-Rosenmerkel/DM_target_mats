/* How each part of a result is drawn: one function for every kind. */
import { adsorbView } from './adsorb.js';
import { api, later } from './api.js';
import { bandChart, bandWindow, READ_TWICE } from './bands.js';
import { barrierView } from './barriers.js';
import { berryView } from './berry.js';
import { stiffnessView, zoneBody } from './bodies.js';
import { ownResults } from './calculations.js';
import { chart } from './charts.js';
import { shadeOf } from './colors.js';
import { conductView } from './conduct.js';
import { couplingChart } from './coupling.js';
import { drawGrid } from './density.js';
import { guard, into, toast } from './dialogs.js';
import { clear, h } from './dom.js';
import { dotView } from './dots.js';
import { motionView } from './dynamics.js';
import { edgeView } from './edges.js';
import { pairLevels } from './excitons.js';
import { facetsView } from './facets.js';
import { fermiView } from './fermi.js';
import { check, seg } from './fields.js';
import { modelLevels, modelPhases, READ_BEFORE } from './hamiltonians.js';
import { heatView } from './heat.js';
import { frameView, relaxCharts } from './live.js';
import { heat } from './maps.js';
import { more, table } from './pieces.js';
import { plasmonView } from './plasmons.js';
import { ribbonView } from './ribbons.js';
import { squeezeView } from './squeeze.js';
import { stabilityView } from './stability.js';
import { fn, S } from './state.js';
import { stmView } from './stm.js';
import { fmt } from './text.js';
import { transportView } from './transport.js';
import { V } from './vectors.js';
import { CELLS, viewer } from './viewer.js';

export const READ_VIBRATIONS =
  'Each line is a way the atoms can vibrate, from long waves at Γ to short ones at the corners. Lines that start at zero are sound, and their slope is its speed. A line below zero would mean that the crystal does not hold in this shape.';

/* 'Antiferromagnetic [1 1 1] ↑↓' without a line break inside the brackets */
const arrows = t => t.replace(/\[.*\]/, x => x.replace(/ /g, '\u00a0'));

/* one section per kind of result: drawn from the same dictionary the numbers come from */
export const READ_OPTICS = {
  elf: 'How strongly the crystal takes energy from light or from a passing particle. The highest peak is usually the plasmon: all outer electrons swinging together.',
  eps: 'How the electrons answer an electric field that swings at each photon energy. The imaginary part is what is absorbed. Where the real part goes through zero from below, the crystal can swing by itself: a plasmon.',
  alpha:
    'How quickly light dies out inside the crystal. At 10⁴ per cm it reaches about a thousandth of a millimetre deep. Below the gap there is nothing that could absorb it.',
  n: 'n tells how much slower light travels in the crystal, and so how strongly it is bent. k tells how quickly it dies out.',
  R: 'The share of light that a flat, clean surface sends back when it is hit straight on.',
};

export const DRAW = {
  levels: r => modelLevels(r.hamiltonian.levels, r.gap, r.hamiltonian.zero),
  vary: (r, d) => modelPhases(d.extra.vary, d.job.id),
  bands(r, d) {
    const win = bandWindow(r);
    const m = r.hamiltonian;
    const box = h('div');
    const options = [];
    /* the gap of a model can be too small to see among its bands */
    const lim = m && m.window;
    const near = lim && win.gap && win.gap < 0.15 * (lim[1] - lim[0]);
    /* a GW run has the bands before the correction too: both are drawn from the top of their filled bands */
    const from = r.bands_dft && r.bands && fn(d.job.params.functional).name;
    if (r.bands)
      options.push(['bands', from ? `GW and ${from}` : r.bands_soc ? 'Without spin-orbit' : 'Bands']);
    if (r.bands_soc) options.push(['bands_soc', 'With spin-orbit']);
    const before = b => {
      const up = (r.gap_path_scalar || r.gap_path).vbm - (r.gap_path_dft_scalar || r.gap_path_dft).vbm;
      return { name: from, x: b.x, e: r.bands_dft.e[0].map(k => k.map(v => v + up)) };
    };
    const base = r.bands || r.bands_soc;
    if (!base) return null;
    const w = r.wannier && r.wannier.bands;
    const draw = k => {
      const b = r[k === 'near' ? 'bands' : k];
      const old = from && k === 'bands';
      const own = r.gap_path_scalar && k === 'bands' ? bandWindow({ gap_path: r.gap_path_scalar }) : win;
      clear(
        box,
        bandChart({
          ...own,
          x: b.x || base.x,
          ticks: b.ticks || base.ticks,
          e: b.e,
          lim: w
            ? null
            : k === 'near'
              ? win.lines.map((l, i) => l.y + (i ? 3 : -3) * win.gap)
              : lim
                ? lim
                : [-8, Math.max(8, (win.lines[1] ? win.lines[1].y : 0) + 5)],
          unit: m && m.paired ? 'Energy of an excitation (eV)' : null,
          file: `${d.job.id}-${k}`,
          names: w ? ['Direct calculation'] : old ? ['GW'] : m && m.before ? ['With the change'] : null,
          over: w
            ? { name: 'From the Wannier functions', x: w.x, e: w.e }
            : m && m.before
              ? { name: 'Before', x: m.before.x, e: m.before.e }
              : old && before(b),
          read: w
            ? `${READ_TWICE} Solid: the calculation. Dashed: what the Wannier functions make of it. Where the two lie on each other, the Wannier functions can stand in for the full calculation. They cover only the bands they were made for.`
            : old && before(b)
              ? `${READ_TWICE} Dashed: before. Solid: after GW, which counts how the other electrons shield each one. The space between filled and empty bands grows; that is usually closer to a measured gap.`
              : m && m.before
                ? READ_BEFORE
                : null,
        }),
      );
    };
    if (near) options.splice(0, 1, ['bands', 'All bands'], ['near', 'Around the gap']);
    const first = r.bands_soc ? 'bands_soc' : 'bands';
    draw(first);
    return h(
      'div',
      options.length > 1 && seg(options, first, draw, 'Bands shown'),
      box,
      h(
        'p.muted.small',
        `Zero is the ${(r.gap_path || r.gap || {}).metal || (m && m.paired) ? 'Fermi level' : 'top of the filled bands'}. Drag to zoom, double-click to reset.`,
      ),
    );
  },
  dos(r, d) {
    const x = r.dos;
    /* a fixed order, so that an orbital has the same colour in every run of a material */
    const place = n => n.replace(/ (\w)$/, (_, l) => ' ' + 'spdf'.indexOf(l));
    const parts = Object.entries(x.parts || {}).sort(([a], [b]) => (place(a) < place(b) ? -1 : 1));
    const g = r.gap || {};
    const spin = i => (x.total.length > 1 ? [', spin up', ', spin down'][i] : '');
    const line = i => ({ x: x.e, area: i === 0, dash: i ? '5 3' : null });
    /* zero is the top of the filled bands: the total is split in the middle of the gap. Of electrons and holes, in the middle of the gap itself */
    const middle = r.hamiltonian && r.hamiltonian.paired ? 0 : g.gap / 2;
    const total = x.total.flatMap((y, i) =>
      g.metal || g.gap == null
        ? [{ ...line(i), name: 'Total' + spin(i), y, color: 'var(--ink)' }]
        : [
            { ...line(i), name: 'Filled' + spin(i), color: 'var(--filled)', side: e => e <= middle },
            { ...line(i), name: 'Empty' + spin(i), color: 'var(--empty)', side: e => e > middle },
          ].map(({ side, ...s }) => {
            const k = x.e.flatMap((e, n) => (side(e) ? [n] : []));
            return { ...s, x: k.map(n => x.e[n]), y: k.map(n => y[n]) };
          }),
    );
    const HOW = {
      spheres:
        'The orbital curves count the charge inside a small sphere around each atom, so they add up to less than the total. The rest lies between the atoms.',
      orbitals: 'The orbital curves are the shares of atomic orbitals in each state.',
    };
    const seen = [Math.max(x.e[0], -14), Math.min(x.e[x.e.length - 1], 10)];
    const highest = y => y.reduce((m, v, i) => (x.e[i] >= seen[0] && x.e[i] <= seen[1] && v > m ? v : m), 0);
    const whole = Math.max(...x.total.map(highest));
    /* orbitals that hardly show are switched off at first: their names stay in the legend */
    const picture = chart({
      series: [
        ...total,
        ...parts.map(([n, y], i) => ({
          name: n,
          x: x.e,
          y,
          slot: (i % 6) + 2,
          width: 1.6,
          hidden: i > 5 || highest(y) < 0.06 * whole,
        })),
      ],
      x: { label: `Energy from the ${g.metal ? 'Fermi level' : 'top of the filled bands'} (eV)`, lim: seen },
      y: { label: 'States per eV and cell', zero: true },
      vlines: g.metal ? [{ x: 0, label: 'Fermi level' }] : [],
      read: 'How many states the electrons can have at each energy. High means many states. Where the line is at zero there are none: that is a gap. The thin lines tell which orbitals the states belong to. Click a name to show or hide its line.',
      file: d.job.id + '-dos',
      height: 330,
    });
    return h('div', picture, h('p.muted.small', parts.length > 0 && (HOW[x.how] || '')));
  },
  optics(r, d) {
    const O = d.extra.optics;
    const dirs = Object.keys(O.dirs);
    const K = {
      elf: ['Loss function', 'Im(−1/ε)', D => [['', D.elf]]],
      eps: [
        'Dielectric function',
        'ε',
        D => [
          ['Real part', D.eps1],
          ['Imaginary part', D.eps2],
        ],
      ],
      alpha: ['Absorption', 'Absorption coefficient (1/cm)', D => [['', D.alpha_cm]], true],
      n: [
        'Refractive index',
        'n, k',
        D => [
          ['n', D.n],
          ['k (extinction)', D.k],
        ],
      ],
      R: ['Reflectivity', 'Reflected share', D => [['', D.R]]],
    };
    const box = h('div');
    const draw = k => {
      const [, label, get, log] = K[k];
      const series = [];
      dirs.forEach((a, i) =>
        get(O.dirs[a]).forEach(([n, y], j, all) =>
          series.push({
            name: [n, dirs.length > 1 && `along ${a}`].filter(Boolean).join(', ') || label,
            x: O.w,
            y: log ? y.map(v => (v > 1 ? v : null)) : y,
            slot: i * all.length + j,
          }),
        ),
      );
      clear(
        box,
        chart({
          series,
          x: {
            label: 'Photon energy (eV)',
            lim: [0, ['elf', 'eps'].includes(k) ? Math.min(40, O.w[O.w.length - 1]) : 12],
          },
          y: { label, log, span: 5 },
          read: READ_OPTICS[k],
          file: `${d.job.id}-${k}`,
          height: 320,
        }),
      );
    };
    draw('elf');
    return h(
      'div',
      seg(
        Object.entries(K).map(([k, v]) => [k, v[0]]),
        'elf',
        draw,
        'Quantity',
      ),
      box,
    );
  },
  excitons: (r, d) => pairLevels(d.extra.excitons, d.job.id),
  kernels(r, d) {
    const t = r.tddft;
    const box = h('div');
    /* the free electrons of a metal answer to slow fields without limit; the curve may leave the picture there */
    const free = (r.gap || {}).metal;
    const NAME = {
      RPA: 'RPA',
      ALDA: 'TDDFT local',
      LR: 'TDDFT long-range',
      Bootstrap: 'TDDFT bootstrap',
      BSE: 'Bethe-Salpeter',
    };
    const draw = k => {
      const series = d.extra.kernels.map((n, i) => ({
        name: NAME[n],
        x: t.kernels[n].w || t.w,
        y: Object.values(t.kernels[n]).find(v => v && v[k])[k],
        slot: i,
      }));
      const over = free && k === 'eps2';
      const most = Math.max(...series.flatMap(s => s.y.filter((_, i) => s.x[i] > 1 && s.x[i] < 12)));
      clear(
        box,
        chart({
          series,
          x: { label: 'Energy (eV)', lim: [0, k === 'elf' ? 40 : 12] },
          y: {
            label: k === 'elf' ? 'Loss function Im(−1/ε)' : 'Absorption Im ε',
            zero: true,
            lim: over ? [0, 1.1 * most] : null,
          },
          read:
            'The same spectrum with and without the pull between the excited electron and the hole it leaves behind. RPA leaves it out. Where the curves differ, that pull matters.' +
            (over
              ? ' Close to zero energy the free electrons of the metal answer, far more strongly than fits into the picture.'
              : ''),
          file: `${d.job.id}-kernels-${k}`,
          height: 320,
        }),
      );
    };
    draw('eps2');
    return h(
      'div',
      seg(
        [
          ['eps2', 'Absorption'],
          ['elf', 'Energy loss'],
        ],
        'eps2',
        draw,
        'Quantity',
      ),
      box,
    );
  },
  excitations(r, d) {
    const m = d.extra.molecule;
    const box = h('div');
    const names = Object.keys(m.kernels);
    const draw = k => {
      const v = m.kernels[m.main];
      const series =
        k === 'axes'
          ? Object.entries(v.axes).map(([a, y], i) => ({ name: 'Along ' + a, x: m.w, y, slot: i }))
          : names.map((n, i) => ({
              name: n === 'ALDA' ? 'TDDFT (local kernel)' : n,
              x: m.w,
              y: m.kernels[n][k],
              slot: n === m.main ? 0 : i + 1,
            }));
      clear(
        box,
        chart({
          series,
          x: { label: 'Photon energy (eV)', lim: [0, 30] },
          y: {
            label: k === 'sigma_Mb' ? 'Absorption cross section (Mb)' : 'Oscillator strength per eV',
            zero: true,
          },
          read: 'Each peak is a colour of light that lifts an electron of the molecule to a higher level. The higher the peak, the more light it takes. Where two curves are drawn, the step between them shows how much the pull between electron and hole matters.',
          file: `${d.job.id}-spectrum`,
          height: 330,
        }),
      );
    };
    draw('sigma_Mb');
    return h(
      'div',
      seg(
        [
          ['sigma_Mb', 'Cross section'],
          ['strength', 'Strength'],
          ['axes', 'By direction'],
        ],
        'sigma_Mb',
        draw,
        'Quantity',
      ),
      box,
    );
  },
  momentum(r, d) {
    const M = d.extra.momentum;
    const keV = M.q.map(q => q * 1.973269804);
    const cut = h('div');
    const at = x => {
      const i = keV.reduce((b, q, k) => (Math.abs(q - x) < Math.abs(keV[b] - x) ? k : b), 0);
      clear(
        cut,
        chart({
          series: [{ x: M.w, y: M.W[i] }],
          x: { label: 'Energy (eV)', lim: [0, 45] },
          y: { label: 'Loss function', zero: true },
          title: `At ${fmt(keV[i], 3)} keV (${fmt(M.q[i], 3)} per Å)`,
          read: 'How strongly the material takes energy from a particle that hands over this momentum. It is one upright cut through the map above.',
          file: `${d.job.id}-loss-q`,
          height: 230,
        }),
      );
    };
    at(2);
    return h(
      'div',
      heat({
        x: keV,
        y: M.w,
        z: M.W,
        xlabel: 'Momentum (keV)',
        ylabel: 'Energy (eV)',
        zlabel: 'Im(−1/ε)',
        read: 'A particle that hits the material hands over some momentum (across) and some energy (up). A strong colour means that the material takes that pair readily.',
        ymax: 50,
        on: at,
        file: `${d.job.id}-loss-map`,
      }),
      h('p.muted.small', 'Click a momentum to see the curve below.'),
      cut,
    );
  },
  loss_line(r, d) {
    return chart({
      series: r.loss_line.map((x, i) => ({
        name: `${x.kernel}, ${fmt(x.q_invA)} per Å`,
        x: x.w,
        y: x.elf,
        slot: i,
      })),
      x: { label: 'Energy (eV)' },
      y: { label: 'Loss function Im(−1/ε)', zero: true },
      read: 'How strongly the crystal takes energy from a fast electron or another particle. The highest peak is usually the plasmon: all outer electrons swinging together.',
      file: d.job.id + '-loss',
      height: 320,
    });
  },
  phonons(r, d) {
    const p = d.extra.phonons;
    const modes = h('div');
    const pick = async q => {
      const k = p.ticks.find(t => t[1] === q);
      const i = p.x.findIndex(x => Math.abs(x - k[0]) < 1e-6);
      const v = viewer(null, { height: 400 });
      const f = p.freq_meV[i];
      const show = guard(async b => {
        const m = await api('tools/mode', { job: d.job.id, q: p.kpts[i], band: b });
        const s = await api('structure', { structure: m.structure });
        const C = s.view.cell;
        const far = V.len(C[2]) > 9; // layers with empty space between them, or a cell that is long enough
        if (v.data) {
          v.set(s.view, true); // turned by hand: the next vibration is seen from the same side
        } else {
          v.repSel.value = far ? 'p' : '2';
          v.rep = CELLS[v.repSel.value];
          v.set(s.view);
          /* from the side of the longest diagonal, so that the wave is seen to run */
          const long = V.norm(V.add(V.add(C[0], C[1]), far ? [0, 0, 0] : C[2]));
          const side = V.cross(long, C[2]);
          v.look(
            V.add(V.norm(V.len(side) > 0.1 ? side : V.cross(long, C[0])), V.mul(C[2], 0.25 / V.len(C[2]))),
            C[2],
          );
          v.first = [...v.R];
          v.fit();
        }
        v.animate(
          m.re.map((a, n) => a.map((x, c) => [x, m.im[n][c]])),
          m.q,
        );
      });
      const first = f.length - 1;
      clear(
        modes,
        h(
          'div.gap',
          h(
            'div',
            h('b', `Vibrations at ${q === 'G' ? 'Γ' : q}`),
            h(
              'div.chips',
              { style: { marginTop: '8px' } },
              f.map((e, b) =>
                h(
                  'button.chip',
                  {
                    type: 'button',
                    'aria-pressed': String(b === first),
                    onclick: ev => {
                      ev.target.parentNode
                        .querySelectorAll('.chip')
                        .forEach(c => c.setAttribute('aria-pressed', String(c === ev.target)));
                      show(b);
                    },
                  },
                  `${Math.abs(e) < 0.005 ? 0 : fmt(e, 3)} meV`,
                ),
              ),
            ),
          ),
          v.el,
          h(
            'p.muted.small',
            q === 'G'
              ? 'The true pattern, enlarged so that you can see it. At Γ every cell does the same.'
              : 'The true pattern, enlarged so that you can see it. The wave runs from cell to cell: neighbouring cells swing one after the other, or against each other.',
          ),
        ),
      );
      await show(first);
    };
    const T = p.thermal;
    const pts = [...new Set(p.ticks.map(t => t[1]))].filter(t => !String(t).includes('|'));
    const zero = p.min_meV < -0.3;
    return h(
      'div.gap',
      bandChart({
        x: p.x,
        ticks: p.ticks,
        e: [p.freq_meV],
        unit: 'Energy (meV)',
        read: READ_VIBRATIONS,
        file: d.job.id + '-phonons',
        height: 340,
        lines: zero ? [{ y: 0, label: 'below: unstable' }] : [],
      }),
      h(
        'div.stack',
        more('Watch the atoms move', 'one vibration at a time', () => {
          pick(pts.includes('G') ? 'G' : pts[0]).catch(e => toast(e.message));
          return h(
            'div.gap',
            seg(
              pts.map(t => [t, t === 'G' ? 'Γ' : t]),
              pts.includes('G') ? 'G' : pts[0],
              q => pick(q).catch(e => toast(e.message)),
              'Point in the Brillouin zone',
            ),
            modes,
          );
        }),
        more('Density of vibrations', 'how many modes at each energy', () =>
          chart({
            series: [{ x: p.dos.e_meV, y: p.dos.dos, area: true }],
            x: { label: 'Energy (meV)', lim: zero ? null : [0, null] },
            y: { label: 'Modes per meV and cell', zero: true },
            read: 'How many ways to vibrate there are at each energy. Low energies are sound, where neighbouring atoms move together. High energies are vibrations of neighbours against each other.',
            file: d.job.id + '-phonon-dos',
          }),
        ),
        more('Heat capacity and entropy', 'from 0 to 1000 K', () =>
          chart({
            series: [
              { name: 'Heat capacity', x: T.T, y: T.Cv },
              { name: 'Entropy', x: T.T, y: T.S },
            ],
            x: { label: 'Temperature (K)' },
            y: { label: 'J per K and mol of cells', zero: true },
            read: 'The heat capacity is the heat that warms the crystal by one degree. It starts at zero, because a cold crystal cannot take small portions of energy, and levels off when every vibration takes part. The entropy counts how many ways to vibrate are open.',
            file: d.job.id + '-thermal',
          }),
        ),
      ),
    );
  },
  dfpt(r, d) {
    const I = d.extra.infrared;
    if (!I) return null;
    const a = Object.keys(I.directions);
    const same = ['y', 'z'].every(
      k => Math.abs(I.eps0[0][0] - I.eps0['xyz'.indexOf(k)]['xyz'.indexOf(k)]) < 0.02,
    );
    const dirs = same ? ['x'] : a;
    const w = I.w.map(x => 1000 * x);
    const box = h('div');
    const draw = k =>
      clear(
        box,
        chart({
          series: dirs.map((q, i) => ({
            name: same ? '' : 'Along ' + q,
            x: w,
            y: I.directions[q][k],
            slot: i,
          })),
          x: { label: 'Energy (meV)' },
          y: { label: k === 'elf' ? 'Loss function Im(−1/ε)' : k === 'eps2' ? 'Absorption Im ε' : 'Re ε' },
          read: 'The answer of the vibrating atoms to a slowly changing electric field. A peak is a vibration that light, or a passing particle, can set off.',
          file: `${d.job.id}-infrared-${k}`,
          height: 300,
        }),
      );
    draw('elf');
    return h(
      'div',
      h('h3', 'Infrared response'),
      seg(
        [
          ['elf', 'Energy loss'],
          ['eps2', 'Absorption'],
          ['eps1', 'Dielectric constant'],
        ],
        'elf',
        draw,
        'Quantity',
      ),
      box,
      h(
        'p.muted.small',
        `Line width ${100 * I.width} % (assumed; real widths depend on temperature). The loss peaks sit at the longitudinal modes: these are what a dark photon excites.`,
      ),
      more('All vibrations at long wavelength', `${I.modes.length} modes`, () =>
        table(
          ['Energy (meV)', 'Wavenumber (1/cm)', 'Infrared strength', ''],
          I.modes.map(m => [m.meV, m.cm, m.strength, m.active ? 'active' : '']),
          { num: [0, 1, 2], d: 4 },
        ),
      ),
    );
  },
  wannier(r, d) {
    const w = r.wannier;
    if (!w.orbitals) return null;
    const v = viewer(d.view, { height: 400 });
    const box = h('div');
    const show = guard(async n => {
      if (!S.mem.grids || S.mem.grids.id !== d.job.id)
        S.mem.grids = {
          id: d.job.id,
          data: await api('grids?id=' + encodeURIComponent(d.job.id)),
        };
      drawGrid(v, S.mem.grids.data['wannier ' + n], d, 0.28);
    });
    clear(
      box,
      h(
        'div.grid.view',
        v.el,
        h(
          'div',
          h('h3', 'Orbitals'),
          h(
            'div.chips',
            { style: { margin: '8px 0' } },
            w.functions.slice(0, w.orbitals).map((f, i) =>
              h(
                'button.chip',
                {
                  type: 'button',
                  'aria-pressed': String(i === 0),
                  onclick: e => {
                    e.target.parentNode
                      .querySelectorAll('.chip')
                      .forEach(c => c.setAttribute('aria-pressed', String(c === e.target)));
                    show(i + 1);
                  },
                },
                String(i + 1),
              ),
            ),
          ),
          h('p.muted.small', 'The two colours are the two signs of the orbital.'),
        ),
      ),
    );
    show(1);
    return box;
  },
  gw(r, d) {
    const P = d.extra.gw.points;
    const dots = (name, color, pick) => {
      const L = P.filter(pick);
      return { name, x: L.map(p => p[0]), y: L.map(p => p[1]), color, points: true };
    };
    return h(
      'div',
      chart({
        series: [
          dots('Filled states', 'var(--filled)', p => p[3] && p[4]),
          dots('Empty states', 'var(--empty)', p => !p[3] && p[4]),
        ],
        x: { label: 'Energy before (eV, from the highest filled state)' },
        y: { label: 'Shift by GW (eV)' },
        hlines: [{ y: 0, fit: true }],
        read: 'One dot for each state: how far GW moves it, against its energy before. The step at zero is what opens the gap.',
        file: d.job.id + '-gw-shifts',
        height: 280,
      }),
    );
  },
  migdal(r, d) {
    const x = d.extra.migdal;
    const many = Object.keys(x.curves).length > 1;
    const lines = (from, more_) =>
      Object.entries(from).map(([e, y], i) => ({
        x: x.w,
        y: y.map(v => (v > 0 ? v : null)),
        slot: i,
        ...more_(e),
      }));
    const box = h('div');
    const show = compare =>
      clear(
        box,
        chart({
          series: [
            ...lines(x.curves, e => ({ name: many || compare ? (many ? e : 'This run') : '' })),
            ...(compare
              ? lines(x.usual, e => ({
                  name: many ? `${e}, published formula` : 'Published formula',
                  dash: '5 4',
                }))
              : []),
          ],
          x: { label: 'Energy given to the electrons (eV)' },
          y: { label: `Chance per eV, at a recoil of ${x.recoil} eV`, log: true, span: 5 },
          vlines: [{ x: x.two, label: 'two electrons' }],
          read: 'When a nucleus is hit, its electrons can be shaken loose. The curve is the chance that they take a given energy, for one recoil. It falls steeply, so most events carry one or two electrons.',
          file: d.job.id + '-migdal',
          height: 300,
        }),
      );
    show(false);
    return h('div', box, check('Compare with the published formula', false, show));
  },
  coupling: (r, d) => couplingChart(r.coupling, d.extra.coupling, d.job.id),
  topology(r, d) {
    const t = r.topology;
    const x = d.extra.topology;
    const parts = [];
    if (t.points) parts.push(['parities', 'Parities', () => parityChart(t, x, d.job.id)]);
    if (t.planes && t.planes.length) parts.push(['flow', 'Wannier centres', () => flowChart(t, d.job.id)]);
    if (!parts.length) return null;
    const box = h('div');
    const show = k => clear(box, parts.find(p => p[0] === k)[2]());
    show(parts[0][0]);
    return h('div', parts.length > 1 && seg(parts, parts[0][0], show, 'Route'), box);
  },
  zone: (r, d) => zoneBody(d),
  fermi(r, d) {
    const box = h('div');
    into(box, async () => fermiView(await api('fermi?id=' + encodeURIComponent(d.job.id)), d));
    return box;
  },
  magnetic(r, d) {
    const x = d.extra.magnetic;
    const axis = x.axis && x.axis.settled ? x.axis.vector : null;
    const v = viewer(null, { height: 400 });
    const show = i => v.set({ ...x.views[i], axis });
    const most = Math.max(1e-9, ...x.meV.filter(e => e != null));
    const order = x.names.map((_, i) => i).sort((a, b) => (x.meV[a] ?? 1e9) - (x.meV[b] ?? 1e9));
    const list = h(
      'div.ranks',
      { role: 'radiogroup', 'aria-label': 'Arrangement' },
      order.map((i, n) =>
        h(
          'button',
          {
            type: 'button',
            role: 'radio',
            'aria-checked': String(n === 0),
            onclick: e => {
              for (const b of list.children) b.setAttribute('aria-checked', String(b === e.currentTarget));
              show(i);
            },
          },
          h('span', arrows(x.names[i])),
          h('b', x.meV[i] == null ? 'not found' : x.meV[i] ? `+${fmt(x.meV[i], 3)} meV` : 'lowest'),
          h('i', { style: { width: `${(100 * (x.meV[i] || 0)) / most}%` } }),
        ),
      ),
    );
    show(order[0]);
    return h(
      'div.grid.view',
      v.el,
      h(
        'div.gap',
        h('div', h('h3', 'Arrangements compared'), h('p.muted.small', 'Energy per magnetic atom')),
        list,
        h(
          'p.muted.small',
          'Arrows are the moments; atoms without one are pale. Choose an arrangement to see it.',
        ),
      ),
    );
  },
  exchange(r, d) {
    const w = d.extra.magnetic.magnons;
    if (!w) return null;
    return h(
      'div',
      h('h3', 'Spin waves'),
      bandChart({
        x: w.x,
        ticks: w.ticks,
        e: [w.E],
        unit: 'Energy (meV)',
        lim: [0, 1.08 * w.top],
        read: 'A spin wave is a ripple in the order of the moments. The line gives its energy for every wavelength. Where it starts above zero at Γ, the moments hold on to a direction in the crystal. The higher the line, the stronger the order.',
        file: d.job.id + '-spin-waves',
        height: 300,
      }),
    );
  },
  own: (r, d) => ownResults(d.extra.own, d),
  transport(r, d) {
    return transportView(d.extra.transport, d.job.id);
  },
  stability(r, d) {
    return stabilityView(d.extra.stability, d.job.id);
  },
  facets: (r, d) => facetsView(d.extra.facets, d.job.id),
  heat: (r, d) => heatView(d.extra.heat, d.job.id),
  conduct: (r, d) => conductView(d.extra.conduct, d.job.id),
  stm: (r, d) => stmView(d),
  adsorb: (r, d) => adsorbView(d),
  film: squeezeView,
  eos(r, d) {
    const e = r.eos;
    const fit = d.extra.eos;
    const low = fit ? e.E0 : Math.min(...e.E);
    const mev = E => E.map(x => 1000 * (x - low));
    return chart({
      series: [
        fit && { name: 'Fitted equation of state', x: fit.V, y: mev(fit.E), slot: 0 },
        { name: 'Computed', x: e.V, y: mev(e.E), points: true, line: !fit, slot: fit ? 1 : 0 },
      ].filter(Boolean),
      x: { label: 'Volume of the cell (Å³)' },
      y: { label: 'Energy above the lowest (meV)' },
      vlines: e.V0 ? [{ x: e.V0, label: 'Lowest energy' }] : [],
      read: 'The energy of the crystal when it is squeezed and stretched. The lowest point is the size it takes by itself. The narrower the valley, the harder the crystal.',
      file: d.job.id + '-eos',
      height: 280,
    });
  },
  relax(r, d) {
    const F = r.relax.frames;
    const v = viewer(null, { height: 330 });
    const put = guard(async (i, keepView) => v.set(await frameView(r.relax, i), keepView));
    const lab = h('span.muted.small', `Step ${F.length} of ${F.length}`);
    const move = later(i => put(i, true), 60);
    const range = h('input', {
      type: 'range',
      min: 0,
      max: F.length - 1,
      value: F.length - 1,
      'aria-label': 'Step',
      oninput: e => {
        lab.textContent = `Step ${+e.target.value + 1} of ${F.length}`;
        move(+e.target.value);
      },
    });
    put(F.length - 1);
    return h(
      'div.grid.g2',
      h('div', v.el, F.length > 1 && h('div', { style: { marginTop: '8px' } }, range, lab)),
      h('div.gap', relaxCharts(r.relax, d.job.id)),
    );
  },
  converge(r, d) {
    const c = r.converge;
    const rec = d.extra.recommend || {};
    const one = (k, label, X) => {
      const P = c[k] || [];
      if (!P.length) return null;
      const last = P[P.length - 1];
      const at = P.map(p => [X(p), fmt(X(p), 5)]);
      return h(
        'div',
        chart({
          series: [{ x: P.map(X), y: P.map(p => 1000 * (p[1] - last[1])), points: true, line: true }],
          x: { label, ticks: at, plain: true },
          y: { label: 'Energy change (meV/atom)' },
          bands: [{ y0: -1, y1: 1, label: '±1 meV', at: 'left' }],
          read: 'Each point is one calculation. When the points stop moving, a finer setting changes nothing any more. The shaded strip is one thousandth of an eV per atom, good enough for most purposes.',
          file: `${d.job.id}-${k}`,
          height: 230,
        }),
        P.some(p => p[2] != null) &&
          chart({
            series: [{ x: P.map(X), y: P.map(p => p[2]), points: true, line: true, slot: 1 }],
            x: { label, ticks: at, plain: true },
            y: { label: 'Gap (eV)' },
            read: 'The gap with the same settings. It often settles earlier or later than the energy, so look at both.',
            file: `${d.job.id}-${k}-gap`,
            height: 200,
          }),
        rec[k] &&
          h(
            'div.msg.' + (rec[k].converged ? 'ok' : 'warn'),
            rec[k].converged
              ? ['Enough: ', h('b', [].concat(rec[k].value).join(' × ') + (k === 'ecut' ? ' eV' : ''))]
              : 'Not settled within the range tried. Extend it.',
          ),
      );
    };
    return h(
      'div.grid.g2',
      one('ecut', 'Plane-wave cutoff (eV)', p => p[0]),
      one('kpts', 'k-points along the first vector', p => p[0][0]),
    );
  },
  elastic(r, d) {
    const E = d.extra.elastic;
    const L = E.layer ? ['xx', 'yy', 'xy'] : ['xx', 'yy', 'zz', 'yz', 'xz', 'xy'];
    const body = h('div');
    if (E.stable && !E.layer)
      into(body, async () => stiffnessView(await api('stiffness?id=' + encodeURIComponent(d.job.id))));
    return h(
      'div.stack',
      body,
      more(`Stiffness matrix (${E.layer ? 'N/m' : 'GPa'})`, `all ${L.length ** 2} constants`, () =>
        table(
          ['', ...L],
          E.C.map((r_, i) => [h('b', L[i]), ...r_.map(x => (Math.abs(x) < 0.05 ? '0' : fmt(x, 4)))]),
          { num: L.map((_, i) => i + 1) },
        ),
      ),
      E.directions &&
        !E.layer &&
        more('Sound along special directions', 'one compression and two shear waves', () =>
          table(
            ['Direction', 'Fast (m/s)', 'Shear (m/s)', 'Shear (m/s)'],
            Object.entries(E.directions).map(([k, v]) => {
              const s = [...v].map(Number).sort((a, b) => b - a);
              return [k, ...s.map(x => Math.round(x))];
            }),
            { num: [1, 2, 3] },
          ),
        ),
    );
  },
  slab: (r, d) => potential(r, d, d.extra.slab, []),
  interface(r, d) {
    const i = d.extra.interface;
    const A = d.job.extra.nameA;
    const B = d.job.extra.nameB;
    return h(
      'div.gap',
      lineup(i, A, B),
      h(
        'div.stack',
        more('Potential through the junction', 'where the offset comes from', () =>
          potential(r, d, i, [
            [r.profile.zA, A],
            [r.profile.zB, B],
          ]),
        ),
      ),
    );
  },
  defect(r, d) {
    const s = d.extra.defect;
    const Eg = s.gap || 1;
    const q = Object.keys(s.lines)
      .map(Number)
      .sort((a, b) => b - a);
    const x = Array.from({ length: 80 }, (_, i) => (i / 79) * Eg);
    const y = x.map(f => Math.min(...q.map(c => s.lines[c] + c * f)));
    return h(
      'div',
      chart({
        series: [
          ...q.map((c, i) => ({
            name: `Charge ${c > 0 ? '+' + c : fmt(c)}`,
            x,
            y: x.map(f => s.lines[c] + c * f),
            slot: i + 1,
            width: 1.4,
            dash: '5 4',
          })),
          { name: 'Most stable', x, y, slot: 0, width: 2.6 },
        ],
        x: { label: 'Fermi level above the valence band (eV)', lim: [0, Eg] },
        y: { label: s.formation ? 'Formation energy (eV)' : 'Energy (eV, arbitrary zero)' },
        vlines: s.levels
          .filter(l => l.above_vbm > 0 && l.above_vbm < Eg)
          .map(l => ({ x: l.above_vbm, label: `(${l.from}/${l.to})` })),
        read: 'Each dashed line is the defect with one charge; its slope is that charge. The defect takes the charge whose line is lowest, drawn bold. Where two lines cross the charge changes: that is a level in the gap. A level close to the left edge gives holes (an acceptor), one close to the right edge gives electrons (a donor), and one near the middle catches both.',
        file: d.job.id + '-defect',
        height: 320,
      }),
    );
  },
  barrier: (r, d) => barrierView(d),
  dynamics: (r, d) => motionView(d),
  plasmon: (r, d) => plasmonView(d),
  edges: (r, d) => edgeView(d, d.extra.edges.cut),
  berry: (r, d) => berryView(d),
  ribbon: (r, d) => ribbonView(d),
  dots: (r, d) => dotView(d),
  energy: () => null,
};

DRAW.gap = DRAW.bands;

const potential = (r, d, x, marks) =>
  chart({
    series: [
      { name: 'Average over planes', x: r.profile.z, y: r.profile.v, width: 1.4, slot: 0 },
      { name: 'Smoothed over one period', x: r.profile.z, y: x.macro, slot: 1, width: 2.4 },
    ],
    x: { label: 'Position across the layers (Å)' },
    y: { label: 'Potential (eV)' },
    vlines: marks.map(([z, t]) => ({ x: z, label: t })),
    read: 'The potential an electron feels on its way across the layers. The thin line goes up and down with every layer of atoms. The thick one averages that away: its level tells how the two sides, or the crystal and the vacuum, lie to each other.',
    file: d.job.id + '-potential',
    height: 300,
  });

/* band edges side by side */
function lineup(i, A, B) {
  const H = 250;
  const W = 520;
  const Ec = i.Ec || i.Ev.map((v, k) => v + (i.gap[k] || 0));
  const lo = Math.min(...i.Ev) - 0.6;
  const hi = Math.max(...Ec) + 0.6;
  const y = e => 14 + ((hi - e) / (hi - lo)) * (H - 28);
  const g = h('svg', {
    viewBox: `0 0 ${W} ${H}`,
    role: 'img',
    'aria-label': `Band alignment of ${A} and ${B}`,
    style: 'width:100%;max-width:560px;height:auto',
  });
  const T = (x, yy, t, a = {}) => {
    const e = h('text', { x, y: yy, 'font-size': 13, fill: 'var(--ink)', 'text-anchor': 'middle', ...a });
    e.textContent = t;
    return e;
  };
  [0, 1].forEach(k => {
    const x0 = k ? W / 2 : 40;
    const w = W / 2 - 40;
    g.append(
      h('rect', {
        x: x0,
        width: w,
        y: y(i.Ev[k]),
        height: H - 14 - y(i.Ev[k]),
        fill: 'var(--filled)',
        opacity: 0.22,
      }),
      h('line', {
        x1: x0,
        x2: x0 + w,
        y1: y(i.Ev[k]),
        y2: y(i.Ev[k]),
        stroke: 'var(--filled)',
        'stroke-width': 2.4,
      }),
      h('rect', {
        x: x0,
        width: w,
        y: 14,
        height: y(Ec[k]) - 14,
        fill: shadeOf('var(--empty)'),
        opacity: 0.18,
      }),
      h('line', {
        x1: x0,
        x2: x0 + w,
        y1: y(Ec[k]),
        y2: y(Ec[k]),
        stroke: 'var(--empty)',
        'stroke-width': 2.4,
      }),
      T(x0 + w / 2, (y(i.Ev[k]) + y(Ec[k])) / 2 + 4, `${k ? B : A}: gap ${fmt(i.gap[k], 3)} eV`),
    );
  });
  g.append(T(W / 2, y(Math.max(...i.Ev)) - 7, `${fmt(i.dEv, 3)} eV`, { 'font-size': 12 }));
  if (i.dEc != null) g.append(T(W / 2, y(Math.max(...Ec)) - 7, `${fmt(i.dEc, 3)} eV`, { 'font-size': 12 }));
  return h(
    'div',
    g,
    h(
      'p.muted.small',
      'Orange: empty bands. Blue: filled bands. Zero is the average potential of the whole cell.',
    ),
  );
}

/* topology: the levels at the momenta with k = -k, coloured by parity; each column is centred on its own gap */
function parityChart(t, x, id) {
  const kinds = t.points.filter((_, i) => x.kinds.indexOf(x.kinds[i]) === i);
  const bars = (name, sign, n) => {
    const s = { name, x: [], y: [], slot: n, width: 3 };
    kinds.forEach((p, i) =>
      p.levels.forEach(([e, q]) => {
        if (q !== sign) return;
        s.x.push(i - 0.32, i + 0.32, i + 0.32);
        s.y.push(e - p.gap / 2, e - p.gap / 2, null);
      }),
    );
    return s;
  };
  const label = p => {
    const i = t.points.indexOf(p);
    const n = x.kinds.filter(k => k === x.kinds[i]).length;
    const name = x.names[i] || p.k.join(' ');
    return n > 1 ? `${n} × ${name}` : name;
  };
  return h(
    'div',
    chart({
      series: [bars('Even', 1, 0), bars('Odd', -1, 1)],
      x: { ticks: kinds.map((p, i) => [i, label(p)]), lim: [-0.5, kinds.length - 0.5], label: 'Momentum' },
      y: { label: 'Energy (eV)', lim: [-6, 6] },
      hlines: [{ y: 0 }],
      read: 'Each bar is a level at one of the special momenta, coloured by how its wave behaves when the crystal is turned inside out: even stays the same, odd changes its sign. The dashed line is the middle of the gap: levels below it are filled. Counting the odd ones among them gives the topological class.',
      file: id + '-parities',
      height: 330,
      tipx: () => '',
    }),
  );
}

/* topology: how the centres of the Wannier functions move across half a plane of the Brillouin zone */
function flowChart(t, id) {
  const box = h('div');
  const name = p => {
    const v = p.value ? '½' : '0';
    return t.layer == null ? `k${'₁₂₃'[p.axis]} = ${v}` : 'Layer';
  };
  /* the middle of the widest space between the centres, on a circle */
  const middle = c => {
    const step = c.map((v, i) => (i + 1 < c.length ? c[i + 1] : c[0] + 1) - v);
    const i = step.indexOf(Math.max(...step));
    return (c[i] + step[i] / 2) % 1;
  };
  const draw = n => {
    const p = t.planes[+n];
    clear(
      box,
      chart({
        series: [
          {
            name: 'Wannier centres',
            x: p.k,
            ys: p.centres[0].map((_, i) => p.centres.map(c => c[i])),
            points: true,
            slot: 0,
          },
          { name: 'Widest empty space', x: p.k, y: p.centres.map(middle), points: true, line: true, slot: 1 },
        ],
        x: { label: `Momentum k${'₁₂₃'[p.across]}, from 0 to ½` },
        y: { label: 'Position in the cell', lim: [0, 1] },
        read: 'Each dot is the place in the cell where an electron sits on average, while the momentum goes from one side to the other. If the dots wind from one end of the cell to the other, the crystal is topological. The second curve marks the widest empty space and is used for counting.',
        file: `${id}-flow-${n}`,
        height: 320,
      }),
      h(
        'p.muted.small',
        `Counting the centres that the second curve jumps over gives an ${p.odd ? 'odd' : 'even'} number: ${p.odd ? 1 : 0} for this plane.`,
      ),
    );
  };
  draw('0');
  return h(
    'div',
    t.planes.length > 1 &&
      seg(
        t.planes.map((p, i) => [String(i), name(p)]),
        '0',
        draw,
        'Plane',
      ),
    box,
  );
}
