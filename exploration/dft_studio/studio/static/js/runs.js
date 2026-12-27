/* The page of one run (progress, results, checks, settings and files) and the property sheet of a whole recipe. The page of all runs is in runlist.js. */
'use strict';
const STATUS = {
  queued: ['Waiting', ''],
  running: ['Running', 'acc'],
  done: ['Done', 'ok'],
  failed: ['Failed', 'bad'],
  stopped: ['Stopped', 'warn'],
  draft: ['Draft', ''],
  exported: ['Input files only', ''],
};
const statusTag = s => tag((STATUS[s] || ['', ''])[1], (STATUS[s] || [s])[0]);
const progressBar = f =>
  h(
    'div',
    {
      class: 'bar' + (f == null ? ' ind' : ''),
      role: 'progressbar',
      'aria-valuenow': f == null ? null : Math.round(100 * f),
    },
    h('i', { style: f == null ? null : { width: Math.max(2, 100 * f) + '%' } }),
  );
const active = s => s === 'running' || s === 'queued';
const jobFile = (id, name) => `/api/file?id=${encodeURIComponent(id)}&name=${encodeURIComponent(name)}`;

/* deletes runs; the message offers them back */
const remove = guard(async L => {
  for (const { id } of L) await api('job', { id, action: 'delete' });
  toast(L.length === 1 ? 'Run deleted' : `${L.length} runs deleted`, {
    label: 'Undo',
    act: async () => {
      for (const { id } of L) await api('job', { id, action: 'restore' });
      show();
    },
  });
});

/* ---- charts used in several places */
const TICK = { G: 'Γ', GAMMA: 'Γ' };
/* two corners at one position, where the path jumps, share a label */
function joined(L) {
  const ticks = [];
  for (const [x, t] of L) {
    const l = TICK[t] || String(t).replace('-', '−');
    const last = ticks[ticks.length - 1];
    if (last && Math.abs(last[0] - x) < 1e-6) last[1] = last[1] === l ? l : `${last[1]}|${l}`;
    else ticks.push([x, l]);
  }
  return ticks;
}
/* where the path jumps to another line two k-points share one position: lift the pen between them */
function lifted(x, e) {
  const gaps = x.flatMap((v, i) => (i > 0 && v - x[i - 1] < 1e-9 ? [i] : []));
  if (!gaps.length) return { x, e };
  const none = e[0][0].map(() => null);
  const cut = (L, fill) => L.flatMap((v, i) => (gaps.includes(i) ? [fill(i), v] : [v]));
  return { x: cut(x, i => x[i]), e: e.map(s => cut(s, () => none)) };
}
const READ_BANDS =
  'Each line is a band: the energies an electron can have at each momentum. The letters are corners and centres of the Brillouin zone. Blue bands are filled and orange ones empty where the page can tell them apart; the space between them is the gap. A steep band means a light, fast electron, a flat one a heavy, slow electron.';
const READ_TWICE =
  'Each line is a band: the energies an electron can have at each momentum. The bands are drawn twice.';
const READ_VIBRATIONS =
  'Each line is a way the atoms can vibrate, from long waves at Γ to short ones at the corners. Lines that start at zero are sound, and their slope is its speed. A line below zero would mean that the crystal does not hold in this shape.';
/* band lines: {x, ticks, e[spin][k][band], ref, lim, unit, title, file, over: {name, x, e[k][band]}} */
function bandChart(b) {
  /* a view of a small gap is drawn in meV */
  const milli = b.gap && b.gap < 0.01 && b.lim && b.lim[1] - b.lim[0] < 0.1 ? 1000 : 1;
  b = { ...b, ...lifted(b.x, b.e) };
  const ref = b.ref || 0;
  const name = b.names || (b.e.length > 1 ? ['Spin up', 'Spin down'] : [null]);
  const curves = b.e.map(e => e[0].map((_, n) => e.map(k => (k[n] == null ? null : milli * (k[n] - ref)))));
  /* with a known gap and one kind of electron, colour tells filled from empty bands */
  const split = b.split != null && !b.over && b.e.length === 1;
  const series = split
    ? [
        ['Filled', y => y <= milli * b.split, 'var(--filled)'],
        ['Empty', y => y > milli * b.split, 'var(--empty)'],
      ].map(([t, side, color]) => ({
        name: t,
        x: b.x,
        ys: curves[0].filter(c => side(Math.max(...c.filter(v => v != null)) - 1e-6)),
        color,
        width: 1.8,
      }))
    : curves.map((ys, s) => ({ name: name[s], x: b.x, ys, slot: s, width: 1.7 }));
  if (b.over)
    series.push({
      name: b.over.name,
      x: b.over.x,
      ys: b.over.e[0].map((_, n) => b.over.e.map(k => milli * (k[n] - ref))),
      slot: 1,
      width: 1.6,
      dash: '5 3',
    });
  /* the size of the gap is written where the empty bands leave room */
  const texts = [];
  if (b.gap) {
    const low = b.x.map((_, i) =>
      Math.min(...curves.flat().map(c => (c[i] != null && c[i] > milli * b.split ? c[i] : 1e9))),
    );
    const end = b.x[b.x.length - 1];
    const room = i => Math.min(...low.filter((_, k) => Math.abs(b.x[k] - b.x[i]) < 0.09 * end));
    const inside = b.x.map((_, i) => i).filter(i => b.x[i] > 0.1 * end && b.x[i] < 0.9 * end);
    const at = inside.reduce((m, i) => (m == null || room(i) > room(m) ? i : m), null);
    if (at != null)
      texts.push({ x: b.x[at], y: milli * b.shade[0].y1, dy: -7, text: `gap ${gapText(b.gap)}`, halo: true });
  }
  return chart({
    series,
    x: {
      label: 'Path through the Brillouin zone',
      ticks: joined(b.ticks),
      lim: [b.x[0], b.x[b.x.length - 1]],
    },
    y: {
      label: (b.unit || 'Energy (eV)').replace('(eV)', milli > 1 ? '(meV)' : '(eV)'),
      lim: b.lim && b.lim.map(y => milli * y),
    },
    hlines: (b.lines || []).map(l => ({ ...l, y: milli * l.y })),
    bands: (b.shade || []).map(s => ({ ...s, y0: milli * s.y0, y1: milli * s.y1 })),
    texts,
    title: b.title,
    read: b.read || READ_BANDS,
    file: b.file || 'bands',
    height: b.height || 380,
    tipx: () => '',
  });
}

const gapText = g => (g < 0.01 ? fmt(1000 * g, 4) + ' meV' : fmt(g, 4) + ' eV');
/* the most useful window around the gap */
function bandWindow(r) {
  const g = r.gap_path || r.gap || {};
  return g.metal || g.vbm == null
    ? { ref: g.fermi || 0, lines: [{ y: 0, label: 'Fermi level' }] }
    : gapWindow(g, r.hamiltonian ? r.hamiltonian.zero : g.vbm);
}
const gapWindow = (g, ref) => {
  const [y0, y1] = [g.vbm - ref, g.cbm - ref];
  return {
    ref,
    lines: [y0, y1].map(y => ({ y, label: '', dash: '3 4' })),
    gap: g.cbm - g.vbm,
    split: (y0 + y1) / 2,
    shade: [{ y0, y1, color: 'var(--ink)', opacity: 0.05 }],
  };
};

/* 'Antiferromagnetic [1 1 1] ↑↓' without a line break inside the brackets */
const arrows = t => t.replace(/\[.*\]/, x => x.replace(/ /g, '\u00a0'));

/* ---- one section per kind of result: drawn from the same dictionary the numbers come from */
const READ_OPTICS = {
  elf: 'How strongly the crystal takes energy from light or from a passing particle. The highest peak is usually the plasmon: all outer electrons swinging together.',
  eps: 'How the electrons answer an electric field that swings at each photon energy. The imaginary part is what is absorbed. Where the real part goes through zero from below, the crystal can swing by itself: a plasmon.',
  alpha:
    'How quickly light dies out inside the crystal. At 10⁴ per cm it reaches about a thousandth of a millimetre deep. Below the gap there is nothing that could absorb it.',
  n: 'n tells how much slower light travels in the crystal, and so how strongly it is bent. k tells how quickly it dies out.',
  R: 'The share of light that a flat, clean surface sends back when it is hit straight on.',
};
const DRAW = {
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

/* density or orbital from grids.json into a viewer; level as a fraction of the largest value */
/* cut: {along: 0, 1, 2, at: 0 to 1} for a coloured plane in place of the surface */
/* where the surface starts: it holds the strongest twentieth of the cell, so that something can be seen of every field */
function firstLevel(G) {
  const D = Array.from(new Float32Array(bytes(G.data)), Math.abs).sort((a, b) => a - b);
  const x = D[Math.floor(0.95 * (D.length - 1))] / Math.max(Math.abs(G.min), Math.abs(G.max));
  return Math.min(0.6, Math.max(0.05, x));
}
function drawGrid(v, G, d, fraction, cut) {
  const D = new Float32Array(bytes(G.data));
  const top = Math.max(Math.abs(G.min), Math.abs(G.max));
  const cell = G.cell || d.job.structure.cell;
  const o = { origin: G.origin, periodic: G.periodic };
  if (cut) {
    G.ceiling = G.ceiling || ceiling(D);
    v.meshes = [painted(cutMesh(D, G, cell, cut.along, cut.at), G.ceiling, G.min < -0.05 * top)];
    v.draw();
    return;
  }
  const L = [];
  if (G.max > fraction * top)
    L.push({ ...isosurface(D, G.shape, cell, fraction * top, o), color: MORE, alpha: 0.62 });
  if (G.min < -fraction * top)
    L.push({ ...isosurface(D, G.shape, cell, -fraction * top, o), color: LESS, alpha: 0.62 });
  v.iso(L);
}
const FIELDS = {
  moved: 'Where electrons went',
  density: 'All valence electrons',
  elf: 'Electron pairs',
  atom: 'The space of one atom',
  spin: 'Spin',
  vbm: 'Highest filled state',
  cbm: 'Lowest empty state',
};
const FIELD_TEXT = {
  moved:
    'The density of the crystal minus that of the same atoms before they bonded. Blue: electrons gathered here. Orange: they left. The number on an atom is its charge in electrons.',
  density: 'The electrons that take part in bonds; the inner shells are left out.',
  elf: 'How strongly electrons keep to themselves in pairs: 1 is a perfect pair, as in a bond or a lone pair, 0.5 an even electron gas.',
  atom: 'Every point belongs to the atom that lies uphill in the density. The electrons inside this body make up the charge of the atom.',
  spin: 'Electrons with spin up minus those with spin down.',
};

const chargeText = x => (x > 0.005 ? '+' : x < -0.005 ? '−' : '') + Math.abs(x).toFixed(2);

/* the three-dimensional fields of a run: density, bonding, pairs, spin, states at the gap */
function densityBox(d) {
  const v = viewer(d.view, { height: 400 });
  const name = pinned(v);
  const side = h('div.gap', h('p.muted.small', 'Loading the density…'));
  const below = h('div.gap');
  guard(async () => {
    const id = 'id=' + encodeURIComponent(d.job.id);
    const [old, C] = await Promise.all([
      d.has_grids ? api('grids?' + id) : {},
      d.has_charges ? api('charges?' + id) : null,
    ]);
    const G = { ...old, ...(C && C.grids) };
    const names = Object.keys(FIELDS).filter(k => G[k] || (k === 'atom' && C && d.view.owner));
    const LEVEL = { elf: 0.75, atom: 0.5 };
    let field_ = names[0];
    let f = 0.35;
    let atom = C && C.atoms[0].atom;
    let cut = null;
    const info = h('p.muted.small');
    const key = h('div');
    const how = h('div');
    const which = h('div');
    const as = h('div');
    const file = h('p.small');
    const label = () => {
      const show = C && field_ === 'moved' && d.view.owner && d.view.atoms.length <= 40;
      const charge = new Map(C && C.atoms.map(a => [a.atom, a.bader]));
      /* atoms on a corner of the cell are drawn several times: the copy in front has the number */
      const front = new Map();
      const near = p => V.dot(p, [1, 0.55, 0.32]);
      if (show)
        d.view.atoms.forEach(([, ...p], i) => {
          const o = d.view.owner[i];
          if (!front.has(o) || near(p) > near(front.get(o))) front.set(o, p);
        });
      name([...front].map(([o, p]) => [chargeText(charge.get(C.same[o])), p]));
    };
    const draw = later(() => {
      const g = G[field_];
      if (!g) return;
      drawGrid(v, g, d, f, cut);
      const most = Math.max(Math.abs(g.min), Math.abs(g.max));
      const both = g.min < -0.05 * most;
      const text = FIELD_TEXT[field_] || ang(g.info) + '.';
      const at =
        field_ === 'atom'
          ? ` Its volume is ${fmt(g.volume, 3)} Å³.`
          : cut
            ? ''
            : ` The surface lies at ${fmt(f * most, 2)}${field_ === 'elf' ? '' : ' electrons per Å³'}.`;
      info.textContent = text + at;
      const top = cut && fmt(g.ceiling, 2);
      const over = cut && g.ceiling < 0.98 * most;
      clear(
        key,
        cut &&
          (both
            ? h('div.spots', spot(LESS, `−${top} and below`), spot(MORE, `${top} and above`))
            : rampKey('0', over ? `${top} and above` : top, ramp)),
      );
    }, 40);
    const level = () =>
      field(
        'Surface level',
        slider(
          f,
          x => {
            f = x;
            draw();
          },
          { min: 0.03, max: 0.97, step: 0.01, 'aria-label': 'Surface level' },
        ),
      );
    const place = () =>
      field(
        'Move the cut',
        slider(
          cut.at,
          x => {
            cut.at = x;
            draw();
          },
          { min: 0, max: 1, step: 0.005, 'aria-label': 'Place of the cut' },
        ),
      );
    const way = select(
      [
        ['', 'Surface of one value'],
        ['0', 'Cut across a'],
        ['1', 'Cut across b'],
        ['2', 'Cut across c'],
      ],
      '',
      x => {
        cut = x ? { along: +x, at: cut ? cut.at : 0.5 } : null;
        clear(how, cut ? place() : level());
        if (cut) {
          /* look at the plane from above, a little from the side */
          const E = (G[field_].cell || d.job.structure.cell).map(V.norm);
          const [p, q] = [0, 1, 2].filter(a => a !== cut.along).map(a => E[a]);
          v.look(V.add(V.norm(V.cross(p, q)), V.add(V.mul(p, 0.45), V.mul(q, 0.3))), E[cut.along]);
        }
        draw();
      },
    );
    const fetchAtom = guard(async a => {
      atom = +a;
      v.iso([]);
      clear(key);
      info.textContent = 'Finding the borders of this atom…';
      G.atom = await api(`territory?${id}&atom=${atom}`);
      if (field_ === 'atom') draw();
    });
    const turn = () => {
      f = LEVEL[field_] || firstLevel(G[field_]);
      if (field_ === 'atom') {
        cut = null;
        way.value = '';
      }
      clear(as, field_ !== 'atom' && field('As', way));
      clear(how, field_ !== 'atom' && (cut ? place() : level()));
      clear(
        which,
        field_ === 'atom' &&
          C.atoms.length > 1 &&
          field(
            'Atom',
            select(
              C.atoms.map(a => [
                String(a.atom),
                a.element +
                  (C.atoms.filter(b => b.element === a.element).length > 1 ? ' ' + (a.atom + 1) : ''),
              ]),
              String(atom),
              fetchAtom,
            ),
          ),
      );
      clear(
        file,
        C &&
          C.grids[field_] &&
          h('a', { href: `/api/cube?${id}&field=${field_}`, download: '' }, 'Download as .cube file'),
      );
      label();
      if (field_ === 'atom' && !G.atom) fetchAtom(atom);
      else draw();
    };
    clear(
      side,
      names.length > 1 &&
        field(
          'Show',
          select(
            names.map(n => [n, FIELDS[n]]),
            field_,
            x => {
              field_ = x;
              turn();
            },
          ),
        ),
      which,
      as,
      how,
      key,
      info,
      file,
    );
    turn();
    if (C) clear(below, chargeTable(C), C.bonds.length > 0 && bondBox(C, d));
  })();
  return h('div.gap', h('div.grid.view', v.el, side), below);
}

/* the charge of every kind of atom, in two ways of counting */
function chargeTable(C) {
  const twins = a => C.atoms.filter(b => b.element === a.element).length > 1;
  const spin = C.atoms.some(a => a.moment != null);
  return h(
    'div',
    h('h3', spin ? 'Charge and moment of the atoms' : 'Charge of the atoms'),
    table(
      [
        'Atom',
        'How many',
        'Valence electrons when free',
        'Charge (Bader)',
        'Charge (Hirshfeld)',
        ...(spin ? ['Moment (μB)'] : []),
      ],
      C.atoms.map(a => [
        a.element + (twins(a) ? ' ' + (a.atom + 1) : ''),
        String(a.count),
        String(a.free),
        chargeText(a.bader),
        chargeText(a.hirshfeld),
        ...(spin ? [chargeText(a.moment)] : []),
      ]),
      { num: [1, 2, 3, 4, 5] },
    ),
    more('Why two numbers?', 'there is no single right way to divide electrons', () =>
      h(
        'p',
        'Electrons of a crystal do not belong to atoms, so a charge depends on how space is divided. Bader cuts it along the valleys of the density. Hirshfeld shares every point among the atoms in the ratio of their free densities, which gives much smaller charges. Compare charges of the same kind only: between two materials, or with a published value that names its method.',
        ' ',
        h('a', { href: '#/guide/bonds' }, 'More in the guide'),
        '.',
        C.between > 0.05 &&
          ` ${fmt(C.between, 2)} electrons per cell sit on hills of their own between the atoms; each was given to the nearest atom.`,
      ),
    ),
  );
}

/* density and electron localisation along the line from one atom to the next */
function bondBox(C, d) {
  const box = h('div.gap');
  const title = b => `${b.names[0]}–${b.names[1]}, ${fmt(b.length, 4)} Å`;
  const draw = i => {
    const b = C.bonds[+i];
    const edge = [{ x: b.r[b.border], label: 'border' }];
    const x = { label: `Way from ${b.names[0]} to ${b.names[1]} (Å)`, lim: [0, b.length] };
    /* the inner parts of the atoms would hide what happens in the bond */
    const free = b.n.map((n, k) => n - b.moved[k]);
    const near = b.r.map((r, k) => (Math.abs(r - b.r[b.border]) < 0.45 ? Math.max(b.n[k], free[k]) : 0));
    const most = 1.3 * Math.max(...near);
    clear(
      box,
      b.kind && h('p', h('strong', b.kind + '. '), b.text),
      h('p.muted.small', 'The border is where the two atoms meet: the lowest density between them.'),
      h(
        'div.grid.g2',
        chart({
          title: 'Density',
          series: [
            { name: 'In the crystal', x: b.r, y: b.n, slot: 0 },
            {
              name: 'Free atoms, side by side',
              x: b.r,
              y: free,
              slot: 1,
              dash: '7 5',
            },
          ],
          x,
          y: { label: 'Electrons per Å³', lim: [0, most] },
          vlines: edge,
          height: 230,
          read: 'Where the full line is above the dashed one, bonding has brought electrons there. Between atoms that share electrons it lies clearly higher. Close to a nucleus only the outer electrons are shown, so the lines may drop to zero there.',
          file: d.job.id + '-bond-density',
        }),
        b.elf &&
          chart({
            title: 'Electron pairs',
            series: [{ x: b.r, y: b.elf, slot: 0 }],
            x,
            y: { label: 'Electron localisation', lim: [0, 1] },
            hlines: [{ y: 0.5, label: 'even electron gas' }],
            vlines: edge,
            height: 230,
            read: 'Near 1, two electrons keep others away: a bond in the middle, or a lone pair beside an atom. A deep valley between the atoms means that nothing is shared. The hills next to a nucleus are its own shells.',
            file: d.job.id + '-bond-localisation',
          }),
      ),
    );
  };
  draw(0);
  return h(
    'div.gap',
    h('h3', 'Along a bond'),
    C.bonds.length > 1
      ? field(
          'Bond',
          select(
            C.bonds.map((b, i) => [String(i), title(b)]),
            '0',
            draw,
          ),
        )
      : h('p.muted', title(C.bonds[0]) + `. Each ${C.bonds[0].names[0]} has ${C.bonds[0].count}.`),
    box,
  );
}

/* ---- effective masses */
function massBox(d) {
  const M = d.extra.masses;
  const P = d.extra.path_masses;
  const EDGE = { vbm: 'Holes (valence band)', cbm: 'Electrons (conduction band)' };
  if (M)
    return h(
      'div.gap',
      Object.entries(EDGE).map(([k, t]) => {
        const m = M[k];
        if (!m) return null;
        const f = x => (x == null ? '–' : fmt(x, 3));
        return h(
          'div',
          h('h3', t),
          m.principal
            ? items([
                { label: 'Along the three main axes', value: m.principal.map(f).join(' / ') },
                { label: 'For the density of states', value: m.m_dos },
                { label: 'For conduction', value: m.m_cond },
              ])
            : table(
                ['Band', 'x', 'y', 'z', 'xy', 'xz', 'yz'],
                m.bands.map(b => [String(b.band), ...['x', 'y', 'z', 'xy', 'xz', 'yz'].map(n => f(b[n]))]),
                { num: [1, 2, 3, 4, 5, 6] },
              ),
          m.degeneracy > 1 &&
            h(
              'p.muted.small',
              `${m.degeneracy} bands touch here, so the mass depends on the band and the direction.`,
            ),
          m.slope_warning &&
            h(
              'div.msg.warn',
              'The band edge is not exactly at this k-point, so treat these masses as rough.',
            ),
        );
      }),
      h(
        'p.muted.small',
        'In units of the free electron mass. Light masses mean mobile carriers and a small density of states at the edge.',
      ),
    );
  const rows = Object.entries(P || {}).flatMap(([k, r]) =>
    r.map(x => [EDGE[k], x.direction.map(v => fmt(v, 2)).join(' '), fmt(x.mass, 3)]),
  );
  return rows.length
    ? h(
        'div',
        table(['', 'Along (fractions)', 'Mass'], rows, { num: [2] }),
        h(
          'p.muted.small',
          'From the curvature along the path. A dedicated fit runs in the "Band structure" goal with GPAW.',
        ),
      )
    : null;
}

/* ---- checks */
const LEVEL = { ok: ['Fine', 'ok'], warn: ['Look', 'warn'], bad: ['Problem', 'bad'], info: ['Note', ''] };
/* run: the page of the run, whose settings are repeated with one thing changed */
const trustList = (T, run) =>
  h(
    'div.trust',
    T.map(t =>
      h(
        'div',
        tag(LEVEL[t.level][1], LEVEL[t.level][0]),
        h(
          'div',
          h('b', t.title),
          h('div.small.muted', ang(t.text)),
          t.fix && h('button.sm', { onclick: () => repeat(run.job, t.fix) }, t.fix.label),
        ),
      ),
    ),
  );
/* the page of a new calculation with the structure and settings of a run; fix: {params, goal} to change */
const repeat = guard(async (job, { params, goal: other, cores = job.cores, label } = {}) => {
  if (job.goal === 'hamiltonian') return go('own/hamiltonian/' + encodeURIComponent('run:' + job.id));
  if (job.engine === 'own') {
    S.mem.again = { goal: job.goal, options: job.extra.options };
    return go(`own/start/${job.goal}?base=${encodeURIComponent(job.extra.base)}`);
  }
  await structureFromRun(job.id);
  const g = other || job.goal;
  const old = repeatable(job).params;
  S.mem.reuse =
    g === job.goal
      ? { goal: g, params: { ...old, ...params }, extra: job.extra, cores }
      : { goal: g, params: { ...old, options: {}, ...params }, cores };
  for (const [k, v] of Object.entries(S.mem.reuse.params)) if (v === null) delete S.mem.reuse.params[k]; // suggested anew
  const change = label?.match(/^Repeat ((?:with|on) .+)$/);
  S.mem.reuse.note = `The settings of the run "${job.name}"${change ? ', but ' + change[1] : ''}.`;
  go('new?goal=' + g);
});

/* ---- superconductivity: which vibrations pair the electrons */
/* how strongly the vibrations of each energy couple to the electrons */
function couplingCurve(x, id) {
  const { w, a2f } = x.curve;
  return chart({
    series: [{ x: w, y: a2f, area: true }],
    x: { label: 'Energy of the vibration (meV)' },
    y: { label: 'Eliashberg function α²F', zero: true },
    read: 'High where vibrations couple strongly to the electrons at the Fermi level. Low energies count more for the coupling, high energies more for the temperature.',
    file: id + '-a2f',
    height: 260,
  });
}
function couplingChart(c, x, id) {
  const { w, lam } = x.curve;
  return h(
    'div.gap',
    couplingCurve(x, id),
    h(
      'div.stack',
      more('Where the coupling comes from', 'added up from low to high energy', () =>
        chart({
          series: [{ x: w, y: lam }],
          x: { label: 'Energy of the vibration (meV)' },
          y: { label: 'Coupling λ up to this energy', zero: true },
          read: 'The coupling added up from the left. A steep rise marks the vibrations that do most of the work. The value at the right end is the whole coupling.',
          file: id + '-lambda',
          height: 240,
        }),
      ),
      more('The Coulomb pseudopotential', 'how much the one unknown number matters', () =>
        h(
          'div',
          chart({
            series: [{ x: x.by_mu.map(p => p[0]), y: x.by_mu.map(p => p[1]) }],
            x: { label: 'Coulomb pseudopotential μ*' },
            y: { label: 'Critical temperature (K)', zero: true },
            read: 'The Coulomb pseudopotential stands for the repulsion between the electrons. It is not computed; 0.10 to 0.13 is usual. If the critical temperature has been measured, read off the value that gives it.',
            file: id + '-mu',
            height: 240,
          }),
        ),
      ),
      more('The width of the Fermi surface', 'is the coupling converged?', () =>
        h(
          'div',
          chart({
            series: [
              { name: 'Corrected', x: c.width_eV, y: x.by_width, points: true, line: true },
              x.corrected && {
                name: 'Before the correction',
                x: c.width_eV,
                y: c.direct.map(v => v.lam),
                points: true,
                line: true,
              },
            ].filter(Boolean),
            x: { label: 'Width (eV)' },
            y: { label: 'Coupling λ', zero: true },
            vlines: [{ x: x.width_eV, label: 'used here' }],
            read: `Too narrow a width sees single k-points, too wide a one washes out the Fermi surface. The flat part between them is the answer.${x.corrected ? ' The correction counts the pairs of electrons at the Fermi level again on a much denser grid, following Koretsune and Arita (2017).' : ''}`,
            file: id + '-width',
            height: 240,
          }),
          table(
            [
              'Width (eV)',
              'Coupling λ',
              'Before the correction',
              'Phonon energy (meV)',
              'States per eV',
              'Tc (K), μ* 0.10',
            ],
            x.widths,
            { num: [0, 1, 2, 3, 4, 5] },
          ),
        ),
      ),
      more('Put it next to a polarisable layer', 'resonant antishielding, a what-if', () =>
        neighbourTool(x.spectrum, x, id),
      ),
    ),
  );
}

/* a layer with one resonance next to the superconductor: the published formula against a causal response */
function neighbourTool(spectrum, x, id) {
  const q = { energy: Math.round(x.w_log), strength: 1, damping: 5, high: 1, mu: 0.1, coulomb: 0 };
  const out = h('div.gap');
  const K = v => (v == null ? 'below what can be resolved' : v < 0.01 ? '0 K' : `${fmt(v, 3)} K`);
  const draw = later(
    guard(async () => {
      const a = await api('tools/neighbour', { ...spectrum, ...q });
      const cold = a.causal.eliashberg == null ? `below ${fmt(a.coldest, 2)} K` : K(a.causal.eliashberg);
      clear(
        out,
        table(
          ['', 'Coupling λ', 'Critical temperature'],
          [
            ['Alone', fmt(a.before.lam, 3), K(a.before.eliashberg ?? a.before.allen_dynes)],
            ['Published formula: α²F / |ε(ω)|²', fmt(a.formula.lam, 3), K(a.formula.allen_dynes)],
            ['Causal response: λ(iν) / ε(iν)²', fmt(a.causal.lam, 3), cold],
          ],
          { num: [1, 2] },
        ),
        chart({
          series: [
            { name: 'Alone', x: a.w, y: a.before.a2f, slot: 0 },
            { name: 'Published formula', x: a.w, y: a.formula.a2f, slot: 1 },
            { name: 'Causal response', x: a.w, y: a.causal.a2f, slot: 2 },
          ],
          x: { label: 'Energy (meV)' },
          y: { label: 'α²F' },
          hlines: [{ y: 0 }],
          read: 'The same function as above, alone and with the neighbour next to it. Where a curve goes below zero, the neighbour makes the electrons push each other apart at that energy instead of pairing them.',
          file: id + '-neighbour',
          height: 260,
        }),
      );
    }),
    250,
  );
  const number = (label, key, options, hint) =>
    numField(
      label,
      q[key],
      v => {
        q[key] = v;
        draw();
      },
      options,
      hint,
    );
  draw();
  return h(
    'div.gap',
    h(
      'p',
      'Kempa and Naughton proposed that a superconductor pairs more strongly next to a material whose dielectric function passes through zero, for example a metal-organic framework. This is a hypothesis without experimental proof.',
    ),
    h(
      'div.fields',
      number('Resonance of the layer (meV)', 'energy', { min: 0.1 }),
      number(
        'Its strength',
        'strength',
        { min: 0, step: 0.1 },
        'What it adds to the static dielectric constant.',
      ),
      number('Its damping (meV)', 'damping', { min: 0.01 }),
      number('Coulomb pseudopotential μ*', 'mu', { min: 0, max: 0.3, step: 0.01 }),
      number(
        'Coulomb coupling through the layer',
        'coulomb',
        { min: 0, step: 0.05 },
        'Lets the layer pair electrons by its own vibration. 0 leaves this out; 0.2 to 0.5 is a usual size.',
      ),
    ),
    out,
    more('Why the two results differ', 'the resonance cancels itself', () =>
      h(
        'div.gap',
        h(
          'p',
          'Dividing by |ε|² keeps only the energies where the field is enhanced. Its gain grows without limit as the damping goes to zero, which no real response can do.',
        ),
        h(
          'p',
          'Pairing depends on the interaction at imaginary frequencies. There the dielectric function of a stable layer is a real number of at least 1, with no resonance. Seen at real energies, the enhancement is followed by an equally strong reversal of sign, and what is left is λ/ε(0)².',
        ),
        h(
          'p',
          'What can still help: the layer can pair the electrons through its own vibrations (last field above), and a dielectric function that is negative even for static fields of short wavelength is not excluded by causality. Neither follows from a resonance alone.',
        ),
        h('p.muted.small', 'This is our own derivation, in exploration/physics. It has not been reviewed.'),
      ),
    ),
  );
}

/* ---- topology: the levels at the momenta with k = -k, coloured by parity; each column is centred on its own gap */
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

/* ---- topology: how the centres of the Wannier functions move across half a plane of the Brillouin zone */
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

/* ---- what to do with a finished run */
function nextSteps(d) {
  if (d.state.collect_error) return null; // first its own results
  const { job } = d;
  const id = job.id;
  const L = [];
  const use = (label, g, why) =>
    L.push([
      h(
        'button',
        {
          onclick: guard(async () => {
            await structureFromRun(id);
            go('new?goal=' + g);
          }),
        },
        label,
      ),
      why,
    ]);
  const g = job.goal;
  if (g === 'relax')
    use(
      'Compute with this structure',
      'bands',
      'Bands, optics and phonons should start from the relaxed crystal.',
    );
  if (g === 'scf' && !(d.results || {}).bands)
    use('Draw the bands', 'bands', 'Shows where in momentum the gap lies and how heavy the carriers are.');
  if (['bands', 'wannier', 'edges', 'berry'].includes(g))
    use('Loss function', 'optics', 'What the crystal absorbs, and the start of a rate estimate.');
  if (['wannier', 'edges', 'berry', 'hamiltonian'].includes(g) && !S.snapshot)
    L.push([
      h('a.btn', { href: '#/own/hamiltonian?base=' + encodeURIComponent(id) }, 'Add terms to these bands'),
      'A field, strain, magnetism, pairing or your own: see at once what it does.',
    ]);
  if (g === 'topology')
    use('GW gap', 'gw', 'Shows whether the order of the levels at the gap survives a better theory.');
  if (g === 'gw')
    use(
      'Loss function',
      'optics',
      'Give the GW gap as the true gap there, and the absorption starts at the right energy.',
    );
  if (g === 'magnetic' && d.extra.magnetic && d.extra.magnetic.kind !== 'none')
    use(
      'Bands in this order',
      'bands',
      'Starts from the arrangement that came out lowest. The gap of a magnet depends on its order.',
    );
  if (g === 'stability' && d.extra.stability && d.extra.stability.elements.length > 1)
    L.push([
      h('a.btn', { href: '#/synthesis?run=' + encodeURIComponent(id) }, 'Can it be made?'),
      'Adds heat, gases, starting materials and the first small crystals to these energies.',
    ]);
  if (g === 'stability')
    use(
      'Phonons',
      'phonons',
      'Low energy is one half of stability; the crystal must not fall apart by vibrating either.',
    );
  if (g === 'facets')
    use(
      'Relax the cell first',
      'relax',
      'A crystal at the lattice constant of its own functional has no strain that a slab could release.',
    );
  if (g === 'adsorb')
    use(
      'Bonds and charges',
      'scf',
      'The guest at its best place: how much charge it takes or gives, and what holds it.',
    );
  if (g === 'stm')
    use('Levels against vacuum', 'slab', 'The same surface: its work function, and where its bands lie.');
  if (g === 'eos') use('Relax the atoms', 'relax', 'The equation of state only scales the cell.');
  if (g === 'tc')
    use('Density of states', 'dos', 'Shows which orbitals carry the electrons at the Fermi level.');
  if (g === 'phonons')
    use(
      'Heat and expansion',
      'heat',
      'Vibrations at several sizes: the length at room temperature, and why it grows.',
    );
  if (['phonons', 'heat'].includes(g))
    use('Heat conduction', 'conduct', 'How vibrations collide, and how much heat they carry.');
  if (g === 'phonons' || g === 'dfpt') use('Elastic constants', 'elastic', 'Checks the sound speeds.');
  if (g === 'converge') {
    const found = Object.entries(d.extra.recommend || {}).filter(([, v]) => v.converged);
    if (found.length)
      L.push([
        h(
          'button',
          {
            onclick: () =>
              repeat(job, { goal: 'scf', params: Object.fromEntries(found.map(([k, v]) => [k, v.value])) }),
          },
          'Run with the settings found',
        ),
        found
          .map(([k, v]) => (k === 'ecut' ? `Cutoff ${v.value} eV` : `${v.value.join(' × ')} k-points`))
          .join(', ') + '.',
      ]);
  }
  if (
    d.extra.optics ||
    d.extra.momentum ||
    d.extra.migdal ||
    (d.extra.dots || {}).momentum ||
    (d.extra.phonons && g !== 'tc' && g !== 'dynamics')
  )
    L.unshift([
      h('a.btn', { href: '#/rates?m=' + encodeURIComponent('job:' + id) }, 'Dark-matter rates'),
      'Uses this response in the Rate Lab.',
    ]);
  if (
    ['phonons', 'heat', 'conduct', 'dfpt', 'dynamics'].includes(g) ||
    (g === 'magnetic' && (d.extra.magnetic || {}).kind !== 'none')
  )
    L.push([
      h('a.btn', { href: '#/neutrons?run=' + encodeURIComponent(id) }, 'Neutrons'),
      'What a spectrometer or a diffractometer would record.',
    ]);
  const fits = calcList().filter(x => suits(x, d.holds || []));
  if (fits.length && !['own', 'hamiltonian'].includes(job.engine))
    L.push([
      h('a.btn', { href: '#/own/calculation?base=' + encodeURIComponent(id) }, 'Own calculation'),
      `${fits.length > 1 ? `${fits.length} ready ones fit` : 'One ready one fits'} this run.`,
    ]);
  return L.length
    ? [
        h('h2', 'What next'),
        h(
          'div.next',
          L.map(([b, t]) => h('div', b, h('p.muted.small', t))),
        ),
      ]
    : null;
}
async function structureFromRun(id) {
  const d = await api('structure', { job: id, ops: [] });
  const j = allRuns().find(x => x.id === id) || {};
  const m = S.boot.materials.find(x => x.id === j.material_id) || {};
  S.mem.structure = {
    structure: d.structure,
    info: d.info,
    view: d.view,
    character: d.character,
    name: m.name || d.info.formula,
    id: j.material_id,
    gap: m.gap_exp,
    computed: true,
  };
  S.mem.draft = null;
}

/* ---- relaxations: the forces and the energy step by step, and the atoms of one step */
const READ_STEPS = {
  forces:
    'The largest force on any atom, after each step. The run is done when it falls below the dashed line.',
  pressure:
    'The pressure the crystal exerts on its cell, after each step. At zero the cell has the size it takes by itself.',
  energy: 'The energy after each step, compared with the end. It should fall and level off.',
};
function relaxCharts({ frames: F, target, cell }, id) {
  if (F.length < 2) return [h('div.msg', 'The structure was at rest from the start: nothing had to move.')];
  const last = F[F.length - 1];
  const steps = (y, name, more) =>
    chart({
      series: [{ x: F.map((_, i) => i + 1), y: F.map(y), points: true, line: true }],
      x: { label: 'Step', whole: true },
      read: READ_STEPS[name],
      file: `${id}-${name}`,
      height: 200,
      ...more,
    });
  const still = F.every(f => f.fmax != null && f.fmax < 1e-5);
  const climbs = F.some((f, i) => i && f.e > F[i - 1].e + 5e-4);
  return [
    still
      ? h('p.muted.small', 'The forces on the atoms are zero by symmetry. Only the cell is adjusted.')
      : steps(f => f.fmax, 'forces', {
          y: { label: 'Largest force (eV/Å)', log: true },
          hlines: target ? [{ y: target, label: 'target', at: 'left', fit: true }] : [],
        }),
    cell &&
      last.pressure_GPa != null &&
      steps(f => f.pressure_GPa, 'pressure', {
        y: { label: 'Pressure in the cell (GPa)' },
        hlines: [{ y: 0, label: 'at rest', at: 'left', fit: true }],
      }),
    steps(f => 1000 * (f.e - last.e), 'energy', { y: { label: 'Energy above the end (meV)' } }),
    cell &&
      climbs &&
      h(
        'p.muted.small',
        'The energy may rise by some meV on the way. A cell that changes its size gains or loses plane waves, and the energy jumps with them. The forces and the pressure decide when the crystal is at rest.',
      ),
  ];
}
const frameView = async ({ frames, symbols }, i) =>
  (
    await api('structure', {
      structure: { cell: frames[i].cell, atoms: frames[i].pos.map((p, k) => [symbols[k], ...p]) },
    })
  ).view;

/* ---- live tracking */
/* the numbers of a running calculation: change at every look */
function liveFacts(d) {
  const { state: s, progress: p, job } = d;
  const relax = d.results.relax;
  const now = relax && relax.frames[relax.frames.length - 1];
  const guess = p.expected && `${dur(p.expected[0])} to ${dur(p.expected[1])}`;
  const all =
    guess &&
    (p.elapsed_s > p.expected[1]
      ? { label: 'Time left', value: 'Unknown', note: `Longer than the first guess of ${guess}.` }
      : { label: 'Expected in all', value: guess, note: 'A rough guess from the size of the problem.' });
  if (s.status === 'queued' && s.remote)
    return [
      h('h2', s.remote.job ? 'Waiting in the queue' : `Sending it to ${s.remote.cluster}`),
      remoteFacts(d),
      all && items([all]),
    ];
  if (s.status === 'queued')
    return [
      h('h2', 'Waiting for its turn'),
      h(
        'p.muted',
        job.after
          ? 'It starts when the relaxation before it has finished.'
          : 'Studio runs a few calculations at a time (Settings). This one starts as soon as there is room.',
      ),
      all && items([all]),
    ];
  const [part, parts] = p.part || [];
  return [
    h('h2', now ? 'Moving the atoms' : ang(p.label || 'Running')),
    progressBar(p.fraction),
    items(
      [
        now && now.fmax != null
          ? {
              label: 'Largest force now',
              value: now.fmax,
              unit: 'eV/Å',
              note: relax.target
                ? `Step ${relax.frames.length}. It stops below ${fmt(relax.target, 3)}.`
                : `Step ${relax.frames.length}.`,
            }
          : p.fraction
            ? { label: 'Done', value: Math.round(100 * p.fraction), unit: '%' }
            : null,
        { label: 'Running for', value: dur(p.elapsed_s || 0) },
        p.eta_s != null ? { label: 'Time left', value: 'about ' + dur(p.eta_s) } : all,
        parts > 1 && { label: 'Part', value: `${part} of ${parts}` },
      ].filter(Boolean),
    ),
    remoteFacts(d),
    p.warnings.map(w => h('div.msg.warn', w)),
  ];
}

/* the charts of a running calculation: change when the program has written something new */
function liveCharts(d) {
  const { progress: p, job } = d;
  const relax = d.results.relax;
  const C = (p.scf || []).slice(-3);
  const last = C[C.length - 1];
  return [
    relax && relax.frames.length > 1 && h('div.grid.g2', relaxCharts(relax, job.id)),
    last &&
      last.iters.filter(i => i[3] != null).length > 1 &&
      h(
        'div',
        h('h3', p.ncycles > 1 ? `Electrons, round ${p.ncycles}` : 'Electrons'),
        chart({
          series: C.map(c => ({
            name: C.length === 1 ? '' : c === last ? 'This round' : `Round ${c.n}`,
            x: c.iters.map(q => q[0]),
            y: c.iters.map(q => q[3]),
            points: c === last,
            line: true,
            width: c === last ? 2 : 1.5,
            color: c === last ? 'var(--ink)' : c.n % 2 ? 'var(--ink3)' : 'var(--line2)',
          })),
          x: { label: 'Iteration', whole: true },
          y: { label: 'Remaining error (power of ten)' },
          hlines: last.target != null ? [{ y: last.target, label: 'goal', fit: true }] : [],
          height: 230,
          read: 'The electrons and the potential they create are adjusted to each other until nothing changes. A steady fall is healthy. Flat or zigzag means trouble.',
          file: job.id + '-convergence',
        }),
      ),
  ];
}

/* .el: the panel; .crystal: the atoms where they are now; look(d): bring both up to date */
class Live {
  constructor() {
    this.facts = h('div.gap.lead');
    this.charts = h('div.gap');
    this.el = h('div.card.gap', this.facts, this.charts);
    this.view = viewer(null, { bare: true, height: 250 });
    this.crystal = this.view.el;
  }

  look(d) {
    clear(this.facts, liveFacts(d));
    const relax = d.results.relax;
    const steps = relax ? relax.frames.length : 0;
    const key = JSON.stringify([d.progress.scf, steps]);
    if (key !== this.key) {
      this.key = key;
      clear(this.charts, liveCharts(d));
    }
    if (steps !== this.steps) {
      const first = this.steps == null;
      this.steps = steps;
      const put = v => {
        this.view.set(v, !first);
        this.view.spin = !matchMedia('(prefers-reduced-motion: reduce)').matches;
        this.view.loop();
      };
      if (steps) frameView(relax, steps - 1).then(put, () => put(d.view));
      else put(d.view);
    }
  }
}

/* ---- page of one run */
page('run', async (box, r) => {
  const id = r.args[0];
  const body = h('div');
  add(box, body);
  const kept = { part: r.args[1], live: null }; // what stays when the page is drawn again after a step of a running calculation
  let was = null;
  const load = async () => {
    const d = await api('job?id=' + encodeURIComponent(id));
    const key = `${d.state.status}/${(d.sections || []).length}`;
    if (key !== was || !active(d.state.status)) {
      was = key;
      if (!d.view) d.view = (await api('structure', { structure: d.job.structure })).view;
      new RunPage(body, d, load, kept).draw();
    } else if (kept.live) kept.live.look(d);
    return d;
  };
  let last = await load();
  every(2500, async () => {
    if (!active(last.state.status)) return;
    last = await load().catch(() => last);
    if (!active(last.state.status)) watch();
  });
});

/* the program that made the numbers; results from elsewhere name it themselves */
const program = (j, version) => {
  const m = j.imported;
  return m && m.program ? m.program + (version && m.version ? ' ' + m.version : '') : engine(j.engine).name;
};
/* settings for a new run: what the imported file did not say is left to Studio */
function repeatable(job) {
  if (!job.imported) return { params: job.params };
  const p = Object.fromEntries(Object.entries(job.params).filter(([, v]) => v != null));
  if (p.functional === 'unknown') delete p.functional;
  if (!p.smearing) delete p.smearing; // tetrahedron method: no width
  if (!engine(p.engine).runs) {
    delete p.engine; // Studio picks one it can run; the cutoff belongs to the program
    delete p.ecut;
  }
  return { params: p };
}

/* every setting of a run, for the table of its page and of a report */
function settingsTable(job) {
  const p = job.params;
  const skip = new Set([
    'options',
    'functional',
    'engine',
    'quality',
    '_disp',
    'own',
    '_strain',
    '_cubic',
    'ecut_nc',
    fromNothing(p) && 'kpts',
  ]);
  const moves = optionsOf(job.goal).find(o => o[0] === 'relax');
  if (job.goal !== 'relax') {
    skip.add('relax_cell');
    if (!((p.options || {}).relax ?? (moves && moves[2]))) skip.add('fmax');
  }
  const NAME = {
    ecut: 'Cutoff (eV)',
    kpts: 'k-points',
    smearing: 'Smearing (eV)',
    conv: 'Convergence',
    fmax: 'Force target (eV/Å)',
    soc: 'Spin-orbit',
    spin: 'Magnetic',
    U: 'Hubbard U',
    relax_cell: 'Relax the cell',
    xc: 'libxc parts',
    unpaired: 'Unpaired electrons',
    careful: 'Smaller steps',
  };
  const show = v =>
    v === true
      ? 'yes'
      : v === false
        ? 'no'
        : Array.isArray(v)
          ? v.join(' × ')
          : v && typeof v === 'object'
            ? Object.entries(v)
                .map(([k, x]) => `${k} ${x}`)
                .join(', ') || 'none'
            : fmt(v);
  return kv([
    ['Functional', xcName(p)],
    ['Program', program(job, true)],
    ...Object.entries(p)
      .filter(([k, v]) => !skip.has(k) && v != null)
      .map(([k, v]) => [NAME[k] || k, show(v)]),
    ...Object.entries(p.options || {}).map(([k, v]) => {
      /* the words of the form in which it was chosen */
      const [, label, , , , choices] = optionsOf(job.goal).find(o => o[0] === k) || [];
      const word = x => (choices.find(c => c[0] === x) || [x, x])[1];
      return [
        label || ang((job.extra.labels || {})[k] || k.replace(/_/g, ' ')),
        choices ? [v].flat().map(word).join(', ') : show(v),
      ];
    }),
  ]);
}

/* what a run is asked for; it stands first on its page */
const FIRST = {
  scf: ['gap', 'dm'],
  bands: ['gap', 'dm'],
  dos: ['dos'],
  relax: ['relax'],
  eos: ['eos'],
  optics: ['optics-x', 'momentum'],
  phonons: ['phonons'],
  heat: ['heat', 'phonons'],
  conduct: ['conduct', 'widths', 'phonons'],
  elastic: ['elastic'],
  slab: ['slab'],
  interface: ['interface'],
  defect: ['defect'],
  converge: ['converge'],
  tddft: ['excitations', 'states', 'excitons', 'kernels', 'momentum', 'loss_line'],
  dfpt: ['dfpt', 'phonons'],
  wannier: ['wannier', 'gap'],
  gw: ['gap', 'gw'],
  topology: ['topology'],
  magnetic: ['magnetic', 'exchange', 'axis', 'gap'],
  tc: ['coupling', 'phonons'],
  stability: ['stability'],
  facets: ['facets'],
  stm: ['stm'],
  adsorb: ['adsorb'],
  migdal: ['migdal'],
  transport: ['transport'],
  barrier: ['barrier'],
  dynamics: ['dynamics'],
  plasmon: ['plasmon'],
  edges: ['edges', 'gap', 'wannier'],
  berry: ['berry', 'gap', 'wannier'],
  hamiltonian: ['hamiltonian', 'vary', 'own', 'levels', 'gap'],
  ribbon: ['ribbon'],
  dots: ['dots'],
};
const firstOf = goal => (goal.startsWith('own_') ? ['own'] : FIRST[goal] || []);
/* the sections of a run in reading order: {list, first(section): is it the answer?, draw(id): its charts, each set only once} */
function sectionsOf(d) {
  const { results: r } = d;
  /* the live panel shows a relaxation while it runs */
  const list = (d.sections || []).filter(s => !(active(d.state.status) && s.id === 'relax'));
  if (r.dos && !list.some(s => s.id === 'dos'))
    list.push({ id: 'dos', title: 'Density of states', items: [] });
  if (r.converge && !list.some(s => s.id === 'converge'))
    list.push({ id: 'converge', title: 'Convergence', items: [] });
  const order = firstOf(d.job.goal);
  const first = s => order.includes(s.id);
  const rank = s => (first(s) ? order.indexOf(s.id) : order.length);
  list.sort((a, b) => rank(a) - rank(b));
  /* some sections share a picture: the first of them shows it, in whatever order they are opened */
  const pictureOf = id => {
    const key = id.startsWith('optics')
      ? 'optics'
      : id === 'hamiltonian'
        ? r.bands
          ? 'bands'
          : 'levels'
        : id;
    return DRAW[key] === DRAW.bands ? 'bands' : key;
  };
  const owner = new Map();
  for (const { id } of list) if (!owner.has(pictureOf(id))) owner.set(pictureOf(id), id);
  const draw = id => {
    const f = DRAW[pictureOf(id)];
    if (!f || owner.get(pictureOf(id)) !== id) return null;
    try {
      return f(r, d);
    } catch (e) {
      console.error(e);
      return errorBox(e);
    }
  };
  return { list, first, draw };
}

/* how many checks want a look */
const openChecks = ({ open }) =>
  open?.length > 0 &&
  h('span.count', { class: open.some(x => x.level === 'bad') ? 'bad' : null }, open.length);

/* One part of the run is on the page at a time. The list of the parts stands next to the page, in a narrow window above the part. */
class RunPage {
  constructor(box, d, reload, kept) {
    this.box = box;
    this.d = d;
    this.reload = reload;
    this.kept = kept;
    this.part = kept.part;
  }

  act(action, text) {
    return guard(async () => {
      await api('job', { id: this.d.job.id, action, text });
      return this.reload();
    });
  }

  buttons() {
    const { job, state } = this.d;
    const s = state.status;
    const B = [];
    if (active(s)) {
      B.push(h('button.danger', { onclick: this.act('stop') }, 'Stop'));
      if (!notifies() && 'Notification' in window)
        B.push(
          h(
            'button',
            { onclick: guard(async () => (await setNotify(true)) && this.reload()) },
            'Tell me when it ends',
          ),
        );
    }
    if (['failed', 'stopped', 'draft'].includes(s) && engine(job.engine).runs && !job.imported)
      B.push(
        h(
          'button',
          { class: this.d.state.error?.do?.length ? null : 'primary', onclick: this.act('start') },
          s === 'draft' ? 'Start' : 'Start again',
        ),
      );
    B.push(
      h(
        'button',
        {
          onclick: () => repeat(job),
        },
        'Repeat with changes',
      ),
      s === 'done' && h('button', { onclick: () => compareWith({ ...job, status: s }) }, 'Compare'),
      s === 'done' && h('a.btn', { href: '#/report/' + encodeURIComponent(job.id) }, 'Report'),
      s !== 'draft' && !S.snapshot && h('button', { onclick: () => this.exporting() }, 'Export'),
    );
    return B;
  }

  link(what, text, more_ = '', style = '') {
    const href = `/api/${what}?id=${encodeURIComponent(this.d.job.id)}${more_}`;
    return h('a.btn' + style, { href, download: '' }, text);
  }

  bundle() {
    return this.link('bundle', 'Download bundle');
  }

  /* everything that can leave the page, in one place */
  exporting() {
    const { d } = this;
    const L = d.tables || [];
    const line = (title, text, ...actions) =>
      h('div.export', h('div', h('b', title), h('p.muted.small', text)), h('div.row', actions));
    dialog(
      'Export',
      h(
        'div',
        L.length > 0 &&
          line(
            'Numbers',
            `${L.length > 1 ? L.length + ' tables' : 'One table'} as CSV for Excel, Origin or Python`,
            this.link('tables', 'Download'),
          ),
        line(
          'Crystal structure',
          'As it is at the end of the run',
          [
            ['cif', 'CIF'],
            ['vasp', 'POSCAR'],
            ['xyz', 'XYZ'],
          ].map(([k, t]) => this.link('crystal', t, '&format=' + k)),
        ),
        line(
          'Whole run',
          'All inputs, outputs and results in one .zip, with the script that repeats it elsewhere',
          this.link('bundle', 'Download'),
        ),
        !isExample(d.job.id) &&
          line(
            'Folder on this computer',
            h('span.mono', d.folder),
            folderButtons(d.folder, { id: d.job.id }),
          ),
        L.length > 1 &&
          more('Single tables', L.length + ' files', () =>
            h(
              'div.row',
              L.map(t => this.link('csv', t.replace(/_/g, ' '), '&table=' + encodeURIComponent(t), '.sm')),
            ),
          ),
        h(
          'p.muted.small',
          { style: { marginTop: '14px' } },
          'Every chart and map on the page has buttons of its own for CSV, SVG or PNG. "Report" gives a page to print or to save as PDF.',
        ),
      ),
    );
  }

  /* notes, name, removal */
  own() {
    const { job, state } = this.d;
    return h(
      'div.gap',
      field(
        'Notes',
        h('textarea', {
          rows: 3,
          value: job.note || '',
          onchange: e => this.act('note', e.target.value)(),
        }),
      ),
      state.status !== 'running' &&
        h('div', h('button.danger', { onclick: () => remove([job]).then(() => go('runs')) }, 'Delete')),
    );
  }

  /* the name, with a star and a pen */
  title() {
    const { job } = this.d;
    if (isExample(job.id) || S.snapshot) return formulas(job.name);
    const starred = !!job.star;
    return [
      ...formulas(job.name),
      h(
        'span.marks',
        h(
          'button.quiet',
          {
            'aria-pressed': String(starred),
            title: starred ? 'Remove the star' : 'Star: keep it at hand under Runs, Starred',
            onclick: this.act('star', !starred),
          },
          icon(
            `<path d="M12 4l2.5 5.2 5.5.8-4 4 1 5.7-5-2.7-5 2.7 1-5.7-4-4 5.5-.8z"${starred ? ' fill="currentColor"' : ''}/>`,
          ),
        ),
        h(
          'button.quiet',
          {
            title: 'Rename',
            onclick: async () => {
              const t = await ask('Name of this run', job.name);
              if (t) this.act('rename', t)();
            },
          },
          icon('<path d="M5 19l1-4L16 5l3 3L9 18z"/>'),
        ),
      ),
    ];
  }

  draw() {
    const { d } = this;
    const { job, state } = d;
    const sum = [
      goal(job.goal).name,
      xcName(job.params),
      program(job),
      job.params.ecut && `${fmt(job.params.ecut, 5)} eV`,
      grid(job.params) && `${grid(job.params)} k-points`,
    ].filter(Boolean);
    if (job.params.soc && !fromNothing(job.params)) sum.push('spin-orbit');
    if (job.params.spin) sum.push('magnetic');
    const live = active(state.status) ? new Live() : null;
    this.kept.live = live;
    this.parts = this.contents(live);
    if (!this.parts.some(p => p.id === this.part)) this.part = 'results';
    this.strip = h('div.parts', { role: 'group', 'aria-label': 'Parts of this run' });
    this.shown = h('div.part');
    this.made = {};
    clear(
      this.box,
      h(
        'p.crumb',
        { class: job.group ? null : 'narrow' },
        link('#/runs', 'Runs'),
        job.group && [
          ' / ',
          link('#/sheet/' + encodeURIComponent(job.group), formulas(job.group_name || 'Property sheet')),
        ],
      ),
      head(
        this.title(),
        h(
          'span',
          this.material(),
          sum.map(t => [' · ', h('span.whole', t)]),
          ' ',
          statusTag(state.status),
        ),
        this.buttons(),
      ),
      job.note && h('p.remark', job.note),
      this.strip,
      this.shown,
    );
    this.show();
    if (live) live.look(d);
  }

  address(id) {
    return '#/run/' + encodeURIComponent(this.d.job.id) + (id === 'results' ? '' : '/' + id);
  }

  /* goes to another part; what was open once is kept as it was left */
  open(id) {
    this.part = id;
    history.replaceState(null, '', this.address(id));
    this.show();
    const { top } = this.strip.getBoundingClientRect();
    if (top < 0) window.scrollBy(0, top - 12);
  }

  show() {
    const { parts, part } = this;
    const at = parts.findIndex(p => p.id === part);
    const next = parts[at + 1];
    this.kept.part = part;
    clear(
      this.strip,
      parts.map(p =>
        h(
          'button',
          {
            type: 'button',
            'aria-pressed': String(p.id === part),
            'data-id': p.id,
            onclick: () => this.open(p.id),
          },
          p.title,
          openChecks(p),
        ),
      ),
    );
    clear(
      this.shown,
      (this.made[part] ??= h('div', parts[at].make())),
      next &&
        !(this.d.state.error && part === parts[0].id) &&
        h(
          'p.onward',
          h('span.muted', 'Next: '),
          h('button.quiet', { type: 'button', onclick: () => this.open(next.id) }, next.title, ' ›'),
        ),
    );
    if (S.list?.name === 'contents') S.list.show(this);
  }

  /* the parts [{id, title, say, make, open, about}], open: the checks that want a look: the answer first, then what else was found, then the run itself (about) */
  contents(live) {
    const { d } = this;
    const { status, error } = d.state;
    const { list, first, draw } = sectionsOf(d);
    const L = [];
    const lead = list.length > 0 && (!live || first(list[0])) ? list.shift() : null;
    const T = d.trust || [];
    const open = T.filter(x => ['bad', 'warn'].includes(x.level));
    const waiting = live
      ? 'Progress'
      : error
        ? 'What went wrong'
        : ['draft', 'exported'].includes(status)
          ? 'Before it runs'
          : 'Results';
    L.push({
      id: 'results',
      title: lead && !live && !error ? lead.title : waiting,
      say: d.state.error ? d.state.error.title : lead ? gist([lead]) : (STATUS[status] || [status])[0],
      make: () => this.answers(live, open, lead && this.lead(lead, draw)),
    });
    const card = (title, ...inside) => h('div.card.gap.lead', h('h2', title), inside);
    for (const s of list)
      L.push({
        id: s.id,
        title: s.title,
        say: gist([s]),
        make: () =>
          card(
            s.title,
            s.items.length > 0 && items(s.items),
            draw(s.id),
            s.table && sectionTable(s.table),
            s.note && h('p.note', ang(s.note)),
          ),
      });
    const mass = list.length + !!lead > 0 && (d.extra.masses || d.extra.path_masses) && massBox(d);
    if (mass)
      L.push({
        id: 'masses',
        title: 'Effective masses',
        say: 'how electrons and holes respond to a push',
        make: () => card('Effective masses', mass),
      });
    if (d.has_charges || (d.has_grids && !d.results.wannier)) {
      const title = d.has_charges ? 'Bonds and charges' : 'Electron density in 3D';
      const say = d.has_charges
        ? 'where the electrons are, and what each atom holds'
        : 'and the states at the band edges';
      L.push({ id: 'density', title, say, make: () => card(title, densityBox(d)) });
    }
    if (T.length)
      L.push({
        id: 'checks',
        about: true,
        title: 'Checks',
        say: open.length ? 'can it be trusted?' : 'all passed',
        open,
        make: () => this.checks(T),
      });
    L.push(
      {
        id: 'settings',
        about: true,
        title: 'Settings',
        say: 'and a methods paragraph for your paper',
        make: () => this.settings(),
      },
      {
        id: 'files',
        about: true,
        title: 'Files',
        say: `${d.files.length} files, or all in one`,
        make: () => card('Files', this.files()),
      },
    );
    if (!isExample(d.job.id) && !S.snapshot)
      L.push({
        id: 'notes',
        about: true,
        title: 'Notes, delete',
        say: '',
        make: () => card('Notes', this.own()),
      });
    return L;
  }

  /* the formula, which leads to the page of the material where the library has it */
  material() {
    const { job } = this.d;
    const known = S.boot.materials.some(m => m.id === job.material_id);
    return known ? link('#/material/' + job.material_id, chem(job.formula)) : chem(job.formula);
  }

  answers(live, open, lead) {
    const { d } = this;
    const next = d.state.status === 'done' && nextSteps(d);
    const names = open.map((x, i) =>
      i ? x.title.replace(/^[A-Z](?=[a-z])/, c => c.toLowerCase()) : x.title,
    );
    return h(
      'div.gap',
      open.length > 0 &&
        !d.state.error &&
        h(
          'p.verdict',
          open.some(x => x.level === 'bad')
            ? tag('bad', 'Not to be trusted yet: ')
            : tag('warn', 'Look at this first: '),
          names.join(', '),
          h('button.quiet', { onclick: () => this.open('checks') }, 'Why, and what to do'),
        ),
      live && h('div.grid.live', live.el, live.crystal),
      d.state.error && this.error(d.state.error),
      lead || (!live && !d.state.error && this.empty()),
      next && h('div.card.gap', next),
    );
  }

  error(e) {
    return h(
      'div.card',
      h('div.msg.bad', h('b', e.title), h('p', { style: { margin: '4px 0 0' } }, ang(e.text))),
      e.fix && h('p', { style: { margin: '12px 0 0' } }, h('b', 'What to try: '), e.fix),
      h(
        'div.row',
        { style: { margin: '14px 0 6px' } },
        !S.snapshot && (e.do || []).map((x, i) => this.remedy(x, !i)),
        h('a.small', { href: '#/guide/trouble' }, 'When something goes wrong'),
      ),
      e.raw && more('What the program said', '', () => h('pre.code', e.raw)),
    );
  }

  /* a button that puts it right, or leads to where one can. x: {label, params, cores} repeats the run with these, {label, to} opens a place */
  remedy({ to, ...change }, first) {
    const { label } = change;
    const { job } = this.d;
    const open = {
      files: () => this.open('files'),
      structure: guard(async () => {
        const known = S.boot.materials.some(m => m.id === job.material_id);
        if (known) return go('material/' + job.material_id);
        await structureFromRun(job.id);
        return go('new/question');
      }),
    };
    const act = to ? open[to] || (() => go(to)) : () => repeat(job, change);
    return h('button', { class: first ? 'primary' : null, onclick: act }, label);
  }

  empty() {
    const { job, state } = this.d;
    if (state.collect_error)
      return h(
        'div.card.gap',
        h('h2', 'The results could not be read'),
        h(
          'p',
          'The calculation ended normally, but Studio failed to read its output: ',
          h('code', state.collect_error),
        ),
        h(
          'p',
          'This is an error in Studio, not in your calculation. Nothing is lost: all files of the run are kept. After an update of Studio, read them again.',
        ),
        h('div.row', h('button.primary', { onclick: this.act('read') }, 'Read again')),
      );
    if (this.d.analysis_error)
      return h(
        'div.card.gap',
        h('h2', 'The results could not be read'),
        h(
          'p',
          'The run ended and its files are complete, but Studio failed to evaluate them: ',
          h('code', this.d.analysis_error),
        ),
        h('p.muted.small', 'The numbers are in results.json, under Files.'),
      );
    if (!['draft', 'exported'].includes(state.status))
      return h('div.card', h('p.muted', 'No results were written.'));
    return h(
      'div.card.gap',
      h('h2', 'Nothing has run yet'),
      h(
        'p.muted',
        state.status === 'draft'
          ? 'Start it here, or run it elsewhere:'
          : 'Studio cannot run this program itself.',
      ),
      h(
        'ol',
        h('li', 'Download the bundle and copy it to the computer or cluster where it should run.'),
        state.status === 'draft'
          ? h(
              'li',
              'Unpack it, add the lines your cluster needs to ',
              h('span.mono', 'run.sh'),
              ' and submit that script.',
            )
          : h('li', 'Unpack it, add the POTCAR and run VASP. README.txt lists the steps.'),
        h(
          'li',
          'Bring back ',
          h('span.mono', state.status === 'draft' ? 'results.tgz' : 'vasprun.xml'),
          ' and open it here.',
        ),
      ),
      h(
        'div.row',
        this.bundle(),
        !S.snapshot && h('button', { onclick: () => openResults(job) }, 'Open its results'),
      ),
    );
  }

  /* the answer: up to three numbers, the picture, and the rest folded away */
  lead(s, draw) {
    const n = s.id === 'gap' ? 2 : 3;
    return h(
      'div.card.gap.lead',
      h('h2', s.title),
      s.items.length > 0 && s.id !== 'edges' && headline(s.items, n), // its picture comes with the numbers of the cut chosen there
      draw(s.id),
      s.table && !s.folded && sectionTable(s.table),
      h(
        'div.stack',
        s.folded && more('Table', s.folded, () => sectionTable(s.table, true)),
        meaning(s.items, s.note, n),
      ),
    );
  }

  settings() {
    const { d } = this;
    return h(
      'div.gap',
      h('div.card.gap.lead', h('h2', 'Settings'), settingsTable(d.job)),
      h(
        'div.card.stack',
        more('Methods and references', 'a paragraph for your paper', async () =>
          methodsBox(await api('report?id=' + encodeURIComponent(d.job.id))),
        ),
      ),
    );
  }

  files() {
    const { d } = this;
    const text = h('div');
    const size = n => (n > 1e6 ? fmt(n / 1e6, 3) + ' MB' : n > 1e3 ? fmt(n / 1e3, 3) + ' kB' : n + ' B');
    const open = n => () =>
      into(text, async () => {
        const t = await (await fetch(jobFile(d.job.id, n))).text();
        return h(
          'div',
          h('div.row.between', h('b', n), h('button.sm', { onclick: () => copy(t) }, 'Copy')),
          h('pre.code', { style: { maxHeight: '460px' } }, t.length > 60000 ? '…\n' + t.slice(-60000) : t),
        );
      });
    const readable = n => /\.(txt|out|in|py|json|cif|sh|win|wout|csv|xyz|yaml|nnkp|eig|dyn\d*|fc)$/.test(n);
    return h(
      'div.gap',
      h(
        'div.row',
        this.bundle(),
        h('span.muted.small', 'Everything in one file, with the script that runs it elsewhere.'),
      ),
      table(
        ['File', 'Size', ''],
        d.files.map(f => [
          h('span.mono', f.name),
          size(f.size),
          h(
            'span.row',
            readable(f.name) && f.size < 4e6 && h('button.sm.quiet', { onclick: open(f.name) }, 'Read'),
            h('a.small', { href: jobFile(d.job.id, f.name) + '&download=1', download: '' }, 'Download'),
          ),
        ]),
        { scroll: true, num: [1] },
      ),
      text,
    );
  }

  /* the verdict in one line, then every check and its remedy */
  checks(T) {
    const RANK = ['bad', 'warn', 'info', 'ok'];
    const L = [...T].sort((a, b) => RANK.indexOf(a.level) - RANK.indexOf(b.level));
    const n = level => L.filter(x => x.level === level).length;
    return h(
      'div.gap',
      h('h2', 'Can I trust it?'),
      h(
        'p',
        n('bad')
          ? 'Not yet. The first points below change the result.'
          : n('warn')
            ? 'With care. The first points below can change the result.'
            : 'All checks passed.',
      ),
      trustList(L, this.d),
    );
  }
}
const sectionTable = (t, opened) =>
  t.rows.length > 12 && !opened
    ? more('Full table', `${t.rows.length} rows`, () => table(t.cols.map(ang), t.rows, { scroll: true }))
    : table(
        t.cols.map(ang),
        t.rows.map(r => r.map(x => (x == null ? '–' : x))),
        { scroll: t.rows.length > 12 },
      );

/* the same quantities from several runs: one row per run */
function compared(L) {
  const labels = [...new Set(L.flatMap(s => s.items.map(i => i.label)))];
  const of = (s, l) => s.items.find(i => i.label === l);
  const unitOf = l => unit((L.map(s => of(s, l)).find(i => i && i.unit) || {}).unit);
  const box = h('div');
  /* a press on a column sorts by it, a second one turns the order round; runs without the number stay at the end */
  const draw = (by, up) => {
    const key = s => (of(s, by) || {}).value;
    const order = (a, b) => {
      const [x, y] = [key(a), key(b)];
      if (x == null || y == null) return (x == null) - (y == null);
      return (
        (up ? 1 : -1) * (typeof x === 'number' && typeof y === 'number' ? x - y : String(x).localeCompare(y))
      );
    };
    const header = l =>
      h(
        'button.sort',
        { type: 'button', title: 'Sort by this column', onclick: () => draw(l, by === l ? !up : true) },
        l + (unitOf(l) ? ` (${unitOf(l)})` : ''),
        by === l && (up ? ' ↑' : ' ↓'),
      );
    clear(
      box,
      table(
        [
          'Run',
          ...labels.map(L.length > 2 ? header : l => l + (unitOf(l) ? ` (${unitOf(l)})` : '')),
          'Method',
        ],
        (by ? [...L].sort(order) : L).map(s => [
          link('#/run/' + s.job, s.step),
          ...labels.map(l => {
            const i = of(s, l) || {};
            return typeof i.value === 'number' ? [fmt(i.value, 4), plusMinus(i)] : (i.value ?? '–');
          }),
          s.by,
        ]),
        { scroll: true },
      ),
    );
  };
  draw(null, true);
  return box;
}

/* ---- structures of one compound, lowest energy first */
function rankingCard(R) {
  const [a, b] = R;
  const close = b.above < 20;
  return h(
    'div.card.gap',
    h(
      'h2',
      b.same_as ? 'Two of them became the same structure' : close ? 'Too close to call' : 'Lowest energy',
    ),
    h(
      'p',
      link('#/run/' + a.job, a.name),
      b.same_as
        ? ' is lowest, and another one relaxed into it.'
        : close
          ? ` is lowest, but only by ${fmt(b.above, 2)} meV per atom. DFT cannot decide so small a difference.`
          : ` is ${fmt(b.above, 3)} meV per atom below the next one.`,
    ),
    table(
      ['Structure', 'Energy (meV per atom)', 'Space group now', 'Volume (Å³ per atom)'],
      R.map(x => [
        [link('#/run/' + x.job, x.name), x.same_as && h('div.small.muted', `The same as ${x.same_as}`)],
        x.above ? '+' + fmt(x.above, 3) : '0',
        spaceGroup(x.sg_symbol),
        fmt(x.volume, 3),
      ]),
    ),
    h(
      'p.muted.small',
      'Only these structures were compared. For numbers to rely on, repeat the lowest two or three with Standard accuracy.',
    ),
  );
}

/* ---- property sheet: everything a recipe found out about one material */
page('sheet', async (box, r) => {
  const group = r.args[0];
  const body = h('div.gap');
  let d;
  const load = async () => {
    d = await api('sheet?group=' + encodeURIComponent(group));
    if (!d.jobs.length)
      return clear(body, h('div.empty', h('p', 'This set of calculations no longer exists.')));
    const busy = d.jobs.filter(j => active(j.status));
    const text = () =>
      [
        'quantity,value,uncertainty,unit,functional and settings,run',
        ...d.sections.flatMap(s =>
          s.items.map(i =>
            [i.label, i.value, i.error, i.unit, s.by, s.job]
              .map(x => `"${String(x ?? '').replace(/"/g, '""')}"`)
              .join(),
          ),
        ),
      ].join('\n');
    /* the finished runs of the kind that occurs most often, without the relaxations before them */
    const ended = d.jobs.filter(j => j.status === 'done' && j.goal !== 'relax');
    const kinds = [...new Set(ended.map(j => j.goal))].map(g => ended.filter(j => j.goal === g));
    const curves = (kinds.sort((a, b) => b.length - a.length)[0] || []).slice(0, MOST);
    const by = new Map();
    for (const s of d.sections) {
      if (s.id === 'energy') continue;
      const k = s.title;
      if (!by.has(k)) by.set(k, []);
      by.get(k).push(s);
    }
    return clear(
      body,
      head(
        d.name,
        'Everything these calculations found. Open a line for all numbers and the method behind each.',
        curves.length > 1 &&
          h(
            'a.btn',
            { href: '#/compare/' + curves.map(j => encodeURIComponent(j.id)).join('/') },
            'Compare curves',
          ),
        h('button', { onclick: () => save(`${group}.csv`, text(), 'text/csv') }, 'Download table'),
        d.jobs.some(j => j.status === 'done') &&
          h('a.btn', { href: '#/report/sheet/' + encodeURIComponent(group) }, 'Report'),
      ),
      busy.length > 0 &&
        h(
          'div.card.gap',
          h('h2', `${busy.length} of ${d.jobs.length} still to come`),
          busy.map(j =>
            h(
              'div.row.between',
              link('#/run/' + j.id, j.step_label || j.name),
              j.status === 'running'
                ? h('div', { style: { width: '40%' } }, progressBar(j.fraction))
                : statusTag(j.status),
            ),
          ),
        ),
      d.ranking && rankingCard(d.ranking),
      by.size > 0 &&
        h(
          'div.card.stack',
          [...by].map(([title, L]) =>
            more(title, gist(L) + (L.length > 1 ? `, ${L.length} runs` : ''), () =>
              h(
                'div.gap',
                L.length > 1
                  ? compared(L)
                  : [
                      items(L[0].items),
                      h('p.muted.small', L[0].by, '. ', link('#/run/' + L[0].job, 'Charts and details')),
                    ],
              ),
            ),
          ),
        ),
      d.warnings.length > 0 &&
        h(
          'div.card.stack',
          more('Points to check', `${d.warnings.length} from all runs`, () =>
            h(
              'div.trust',
              d.warnings.map(t =>
                h(
                  'div',
                  tag(LEVEL[t.level][1], t.step),
                  h(
                    'div',
                    h('b', t.title),
                    h('div.small.muted', ang(t.text), ' ', link('#/run/' + t.job, 'Open')),
                  ),
                ),
              ),
            ),
          ),
        ),
      h(
        'div.card.stack',
        more('All runs of this set', `${d.jobs.length}`, () =>
          h(
            'div.gap',
            d.jobs.map(j =>
              h(
                'div.row.between',
                link('#/run/' + j.id, j.step_label || j.name),
                h('span.muted.small', ang(j.headline || j.error || '')),
                statusTag(j.status),
              ),
            ),
          ),
        ),
      ),
    );
  };
  add(box, body);
  await load();
  every(5000, () => d.jobs.some(j => active(j.status)) && load().catch(() => {}));
});
