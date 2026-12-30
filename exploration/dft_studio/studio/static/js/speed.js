/* Speed: what a run costs and why, and which settings make it cheaper without changing the answer. */
import { api } from './api.js';
import { bars, chart } from './charts.js';
import { add, clear, h } from './dom.js';
import { check } from './fields.js';
import { head, link, more, table } from './pieces.js';
import { page } from './route.js';
import { S } from './state.js';
import { chem, dur, fmt } from './text.js';

page('speed', async box => {
  const d = await api('speed');
  add(box, [
    head(
      'Speed',
      'What makes a calculation slow, and what helps. All timings were measured for this page, on four cores.',
    ),
    h('div.card.gap', h('h2', 'Where the time goes'), costExplorer(d.cost)),
    h(
      'div.card.stack',
      h('h2', 'Cheaper routes to the same number'),
      d.composite &&
        more('Split one big run into small ones', 'errors add up, costs multiply', () =>
          composite(d.composite),
        ),
      d.shifted_symmetry &&
        more('Every symmetry of the crystal', 'fewer k-points, and better forces, in GPAW', () =>
          shiftedSymmetry(d.shifted_symmetry),
        ),
      d.relaxation &&
        more('Fewer steps in a relaxation', 'start from how stiff the bonds are', () =>
          relaxations(d.relaxation),
        ),
      more(
        'Interpolate instead of calculating',
        'bands on any k-point grid from Wannier functions',
        wannierRoute,
      ),
      d.mixed_precision &&
        more('An idea for the programs', 'single precision for the early iterations', () =>
          mixedPrecision(d.mixed_precision),
        ),
    ),
    h(
      'div.card.stack',
      h('h2', 'Settings of the programs'),
      d.qe_scf_large &&
        more('Solvers, pools and threads', 'the same Quantum ESPRESSO run, one setting changed', () =>
          solverTimes(d),
        ),
      more('What Studio does without being asked', 'seven savings you get for free', automatic),
    ),
  ]);
});

/* The cost of one self-consistent run from the fitted law: transforms ~ bands x plane waves x log, algebra ~ bands^2 x plane waves. */
const COST_START = { atoms: 8, ecut: 400, k: 20, soc: false, hybrid: false };
const VOLUME_PER_ATOM = 20; // cubic angstrom, a typical solid
const ELECTRONS_PER_ATOM = 6;
function costOf(q, c) {
  const n = (q.atoms * VOLUME_PER_ATOM * (q.ecut / 3.80998212) ** 1.5) / (6 * Math.PI ** 2);
  const bands = Math.max(4, (q.atoms * ELECTRONS_PER_ATOM * 1.2) / 2 + 4);
  const all = 1e-9 * q.k * c.steps * (q.soc ? 8 : 1) * (q.hybrid ? 430 : 1);
  const fft = all * c.a * bands * n * Math.log2(n);
  const algebra = all * c.b * bands * bands * n;
  return { n, bands, fft, algebra, fixed: 1e9 * all * c.c, total: fft + algebra + 1e9 * all * c.c };
}
function costExplorer(cost) {
  const c = cost.gpaw;
  const q = (S.mem.speed = S.mem.speed || { ...COST_START });
  const out = h('div.gap');
  const RANGE = {
    atoms: ['Atoms in the cell', 1, 200, 1, v => v],
    ecut: ['Plane-wave cutoff', 200, 1000, 25, v => v + ' eV'],
    k: ['k-points left by symmetry', 1, 200, 1, v => v],
  };
  const slider = key => {
    const [name, lo, hi, step, text] = RANGE[key];
    const value = h('b.num', text(q[key]));
    const input = h('input', {
      type: 'range',
      min: lo,
      max: hi,
      step,
      value: q[key],
      'aria-label': name,
      oninput: () => {
        q[key] = +input.value;
        clear(value, text(q[key]));
        draw();
      },
    });
    return h('label.f', h('div.row.between', name, value), input);
  };
  const draw = () => {
    const now = costOf(q, c);
    const times = (label, change, why) => {
      const f = costOf({ ...q, ...change }, c).total / now.total;
      return [label, `×\u00a0${fmt(f, 2)}`, why];
    };
    const share = [
      ['Fourier transforms', now.fft, 'var(--s1)'],
      ['Keeping bands apart (matrix algebra)', now.algebra, 'var(--s2)'],
      ['Fixed work per k-point', now.fixed, 'var(--s3)'],
    ];
    clear(
      out,
      h(
        'p',
        'One ground state takes about ',
        h('b', dur(now.total)),
        ' on one core: ',
        `${Math.round(now.bands)} bands of ${fmt(Math.round(now.n), 5)} plane waves, at ${q.k} k-points, ${c.steps} times over.`,
      ),
      bars(
        share.map(([n, v, col]) => [n, (100 * v) / now.total, col]),
        { unit: '%', max: 100 },
      ),
      h(
        'div.stack',
        more('What makes it slower', 'more atoms, a higher cutoff, spin-orbit coupling, hybrids', () =>
          table(
            ['Change', 'Time', 'Why'],
            [
              times(
                'Twice the atoms',
                { atoms: 2 * q.atoms },
                'Twice the bands, each with twice the plane waves. In practice half as many k-points then suffice.',
              ),
              times(
                'Cutoff 50 % higher',
                { ecut: 1.5 * q.ecut },
                'Plane waves grow with the cutoff to the power 3/2.',
              ),
              times(
                'Twice the k-points',
                { k: 2 * q.k },
                'They are independent of each other, and share well over cores.',
              ),
              !q.soc &&
                times(
                  'Spin-orbit coupling in every step',
                  { soc: true },
                  'Two components and twice the bands. GPAW adds it at the end instead, for almost nothing.',
                ),
              !q.hybrid &&
                times(
                  'A hybrid functional',
                  { hybrid: true },
                  'Every pair of bands and k-points needs its own transform.',
                ),
            ].filter(Boolean),
            { num: [1] },
          ),
        ),
      ),
    );
  };
  draw();
  return h(
    'div.gap',
    h('div.fields', slider('atoms'), slider('ecut'), slider('k')),
    h(
      'div.row',
      check('Spin-orbit coupling in every step', q.soc, v => {
        q.soc = v;
        draw();
      }),
      check('Hybrid functional', q.hybrid, v => {
        q.hybrid = v;
        draw();
      }),
    ),
    out,
    h(
      'p.muted.small',
      `${c.runs ? `A law with three constants, fitted to ${c.runs} GPAW runs. Eight of ten took between ${fmt(c.spread[0], 2)} and ${fmt(c.spread[1], 2)} times the estimate.` : 'A law with three constants, not yet fitted to runs on this computer.'} A typical solid with ${VOLUME_PER_ATOM} Å³ and ${ELECTRONS_PER_ATOM} valence electrons per atom is assumed. New calculation gives the estimate for a real material.`,
    ),
  );
}

/* Quantum ESPRESSO variants: time relative to the baseline of each system */
function solverTimes(d) {
  const systems = [
    ['qe_scf_large', '64 silicon atoms, one k-point', 'as in a defect or an interface'],
    [
      'qe_scf_heavy',
      'SrSn₂As₂ with spin-orbit coupling',
      '5 atoms, 4 k-points: the kind of cell this project runs most',
    ],
  ].filter(([k]) => d[k]);
  return h(
    'div.gap',
    h(
      'p',
      'Each bar is the same Quantum ESPRESSO ground state with one setting changed. The first bar of each group is the default. Every run ended at the same total energy, or it is marked.',
    ),
    h(
      'div.grid.g2',
      systems.map(([k, name, why]) => {
        const R = Object.entries(d[k].runs);
        return h(
          'div.gap',
          h('div', h('h3', name), h('p.muted.small', why)),
          bars(
            R.filter(([, r]) => r.ok).map(([n, r], i) => [
              r.same_answer === false ? n + ' (other energy)' : n,
              r.wall_s,
              i ? 'var(--s1)' : 'var(--ink3)',
              `${r.steps} steps`,
            ]),
            { unit: 's' },
          ),
          R.some(([, r]) => !r.ok) &&
            h(
              'p.muted.small',
              'Did not finish: ',
              R.filter(([, r]) => !r.ok)
                .map(([n, r]) => n + (r.note ? ` (${r.note})` : ''))
                .join(', '),
              '.',
            ),
        );
      }),
    ),
    h(
      'ul',
      lessons(d).map(t => h('li', t)),
    ),
  );
}

/* What the bars mean for the next calculation; every number is taken from the measurements */
function lessons(d) {
  const [big, soc] = [d.qe_scf_large, d.qe_scf_heavy].map(x => (x ? x.runs : {}));
  const ratio = (runs, a, b) => (runs[a]?.ok && runs[b]?.ok ? runs[a].wall_s / runs[b].wall_s : null);
  const base = 'Baseline: 4 processes, no pools';
  const gamma = ratio(big, base, 'Gamma-point tricks (real wave functions)');
  const threads = ratio(big, '4 threads, one process', base);
  const pools = ratio(soc, '4 k-point pools', base);
  const mixing = [soc['4 k-point pools'], soc['4 pools, local Thomas-Fermi mixing']];
  return [
    gamma &&
      `With Γ as the only k-point, real wave functions are enough: ${fmt(gamma, 2)} times faster, half the memory. Studio does this for you.`,
    threads &&
      `Processes beat threads: one process with four threads took ${fmt(threads, 2)} times as long as four processes.`,
    pools &&
      `On one small machine, k-point pools change little (here ${pct(pools - 1)}). They pay off on many cores, and each pool needs its own memory.`,
    mixing.every(r => r?.ok) &&
      `Local Thomas–Fermi mixing needed ${mixing[1].steps} steps where the default needed ${mixing[0].steps}.`,
    'The standard Davidson solver is hard to beat. The other solvers were slower or gained a few percent.',
  ].filter(Boolean);
}
const pct = x => `${x < 0 ? '−' : '+'}${Math.round(100 * Math.abs(x))} %`;

/* composite.json: what the sum of three cheap runs misses */
function composite(C) {
  const names = o => Object.entries(o.crystals);
  const ck = C.cutoff_and_k;
  const so = C.spin_orbit;
  const hy = C.hybrid;
  return h(
    'div.gap',
    h(
      'p',
      'A dense k-point grid at a high cutoff costs dense × high. The error of a coarse grid hardly depends on the cutoff, so the two corrections can be found separately and added:',
    ),
    h('p.mono.small', 'X(high, dense) ≈ X(low, dense) + X(high, coarse) − X(low, coarse)'),
    ck && [
      h('h3', `Cutoff ${ck.low_eV} → ${ck.high_eV} eV and grid ${ck.coarse}³ → ${ck.dense}³`),
      table(
        [
          '',
          'Gap: only the low cutoff (meV)',
          'only the coarse grid',
          'sum of three',
          'Time: direct (s)',
          'three runs (s)',
        ],
        names(ck).map(([n, r]) => [
          chem(n),
          fmt(r.gap_error_low_meV, 2),
          fmt(r.gap_error_coarse_meV, 2),
          h('b', fmt(r.gap_error_meV, 2)),
          r.seconds_direct,
          r.seconds_sum,
        ]),
        { num: [1, 2, 3, 4, 5] },
      ),
      table(
        ['', 'Energy per atom: only the low cutoff (meV)', 'only the coarse grid', 'sum of three'],
        names(ck).map(([n, r]) => [
          chem(n),
          fmt(r.energy_error_low_meV_per_atom, 2),
          fmt(r.energy_error_coarse_meV_per_atom, 2),
          h('b', fmt(r.energy_error_meV_per_atom, 2)),
        ]),
        { num: [1, 2, 3] },
      ),
    ],
    so && [
      h('h3', 'Spin-orbit coupling from a coarse grid'),
      table(
        ['', 'Shift of the direct gap (eV)', `Error with the shift from ${so.coarse}³ (meV)`],
        names(so).map(([n, r]) => [chem(n), fmt(r.shift_eV, 3), h('b', fmt(r.error_meV, 2))]),
        { num: [1, 2] },
      ),
    ],
    hy && [
      h('h3', 'Hybrid functional from a coarse grid'),
      h(
        'p.small',
        `HSE06 minus PBE is calculated on a coarse grid and added to PBE on ${hy.dense}³. The numbers are for the direct gap at Γ.`,
      ),
      table(
        [
          '',
          'Coarse grid',
          'HSE06 on it alone (meV off)',
          'as a correction to PBE (meV off)',
          'Time (s)',
          'Direct (s)',
        ],
        names(hy).flatMap(([n, r]) =>
          Object.entries(r.coarse).map(([k, x]) => [
            chem(n),
            `${k}³`,
            fmt(x.error_plain_meV, 2),
            h('b', fmt(x.error_meV, 2)),
            x.seconds,
            r.seconds_direct,
          ]),
        ),
        { num: [2, 3, 4, 5] },
      ),
    ],
    h(
      'p.muted.small',
      'To use it in Studio: run the three cheap calculations, then compare them on the Runs page. exploration/speed/composite.py does all of it in one go.',
    ),
  );
}

/* relaxation.json: force calls against the size of the cell */
function relaxations(R) {
  const kinds = [...new Set(R.classical.map(r => r.method))];
  const BONDS = 'BFGS from stiff bonds';
  const quicker = x => (x < 1.1 ? 'the same' : fmt(x, 2) + ' times faster');
  const tried = ['BFGS', 'BFGS with line search', BONDS];
  const panel = crystal =>
    chart({
      title: `${crystal === 'Si' ? 'Silicon' : 'Copper'} with a vacancy`,
      height: 240,
      read: 'Each line is one way to find the resting place of the atoms. Lower is better: fewer force calculations for the same result.',
      file: 'relaxation-' + crystal,
      x: { label: 'Atoms', log: true },
      y: { label: 'Force calculations', zero: true },
      series: kinds.map((m, i) => {
        const L = R.classical.filter(r => r.crystal === crystal && r.method === m);
        return {
          name: m,
          x: L.map(r => r.atoms),
          y: L.map(r => r.force_calls),
          points: true,
          line: true,
          slot: i,
        };
      }),
    });
  return h(
    'div.gap',
    h(
      'p',
      "Nearly all the time of a relaxation goes into the forces, so the number of force calculations is the price. The usual optimiser (BFGS) starts with the same stiffness in every direction and learns the true one step by step. Studio starts from a guess for every bond: a bond is as stiff as the electrons that its two atoms can give it. That is Pauling's rule, and it gives the bulk moduli of ten common crystals, from NaCl to diamond, within a quarter (tungsten and sodium: within a factor of three). The first step is then nearly right, and what is left to learn does not grow with the size of the crystal.",
    ),
    h('div.grid.g2', panel('Si'), panel('Cu')),
    R.dft &&
      table(
        ['With DFT', ...tried, 'Time against BFGS'],
        [...new Set(R.dft.map(r => r.case))].map(c => {
          const of = m => R.dft.find(r => r.case === c && r.method === m);
          return [
            c,
            ...tried.map(m => (of(m) ? of(m).force_calls : '–')),
            of(BONDS) ? quicker(of(tried[0]).seconds / of(BONDS).seconds) : '–',
          ];
        }),
        { num: [1, 2, 3, 4] },
      ),
    h(
      'p.muted.small',
      'Force calculations with each method. The last column compares the time of the first and the last method. Rutile gains nothing: one of its directions is much softer than its bonds suggest.',
    ),
    h(
      'p.muted.small',
      'Charts: counted with classical potentials (Tersoff for silicon, effective medium for copper), where a force costs nothing. A real vacancy rearranges its bonds and needs more steps. All methods stop at 0.02 eV/Å. The preconditioned method starts from a network of springs between neighbours.',
    ),
  );
}

function wannierRoute() {
  const ex = S.boot.examples.find(j => j.goal === 'wannier');
  return h(
    'div.gap',
    h(
      'p',
      'Densities of states, effective masses, transport and optical spectra need very many k-points, and every one of them costs as much as the first. Wannier functions turn the bands of a coarse grid into a small matrix for each neighbour in the crystal. From that, the bands at any other point follow in microseconds. The error falls exponentially with the coarse grid: in silicon from 217 to 30 meV when 4³ points become 6³.',
    ),
    ex &&
      h(
        'p',
        link('#/run/' + ex.id, 'See a finished example'),
        ', or read ',
        link('#/guide/wannier', 'the guide page'),
        '.',
      ),
  );
}

/* mixed_precision.json */
function mixedPrecision(M) {
  const R = M.runs;
  return h(
    'div.gap',
    h(
      'p',
      'Plane-wave programs do all their arithmetic with 16 digits. Early in a run the bands are wrong in the third digit, so 7 digits are plenty, and take half the memory traffic. A small eigenvalue solver was written to test this on silicon crystals of growing size: it works in single precision until the residual reaches ',
      h('span.mono', `${M.switch_Ha} Ha`),
      ', and finishes in double precision.',
    ),
    table(
      [
        'Atoms',
        'Bands',
        'Plane waves',
        'Double (s)',
        'Mixed (s)',
        'Faster by',
        'Largest change of a level (eV)',
        'Single only (eV)',
      ],
      R.map(r => [
        r.atoms,
        r.bands,
        r.plane_waves,
        fmt(r.double.seconds, 3),
        fmt(r.mixed.seconds, 3),
        h('b', `${fmt(r.speedup, 3)} ×`),
        fmt(r.mixed.max_error_eV, 2),
        fmt(r.single.max_error_eV, 2),
      ]),
      { num: [0, 1, 2, 3, 4, 5, 6, 7] },
    ),
    h(
      'p.muted.small',
      'One core, no projectors and no self-consistency: this shows what the solver can gain, not what a whole program would. Code: exploration/speed/mixed_precision.py.',
    ),
  );
}

/* screw axes and glide planes, which GPAW leaves out unless it is asked */
function shiftedSymmetry({ count, crystals, hybrid }) {
  const NAME = { quartz: 'Quartz', wurtzite: 'Wurtzite ZnO', rutile: 'Rutile TiO₂', hcp: 'Magnesium' };
  const pair = (L, digits) => (L ? L.map(v => fmt(v, digits)).join(' → ') : '–');
  return h(
    'div.gap',
    h(
      'p',
      'Many crystals look the same only after a turn combined with a shift: screw axes and glide planes. GPAW ignores these unless told otherwise, and then calculates k-points that symmetry already knows. Its real-space grid also misses them, which puts an error into the forces. Studio switches them on.',
    ),
    table(
      ['Crystal', 'k-points', 'Time (s)', 'Error of the forces (meV/Å)'],
      Object.entries(crystals).map(([k, r]) => [
        NAME[k] || k,
        pair(r.k, 3),
        pair(r.seconds, 3),
        pair(r.force_error_meV_A, 2),
      ]),
    ),
    h(
      'p.muted.small',
      `Without → with. Of ${count.materials} crystals in the library, ${count.fewer} need fewer k-points, half of these at least ${fmt(count.median, 2)} times fewer, the best ${fmt(count.most, 2)} times. Crystals without such symmetries gain nothing.`,
    ),
    h(
      'p',
      h('b', 'Not for hybrids. '),
      `There GPAW applies the turn but forgets the shift. For selenium with HSE06 the energy then comes out ${fmt(hybrid.on.energy - hybrid.off.energy, 2)} eV wrong, without any warning. Studio keeps them off for hybrids and response calculations.`,
    ),
  );
}
function automatic() {
  return h(
    'ul',
    [
      'Reduces the k-points by every symmetry of the crystal, screw axes and glide planes included, and shares the rest over the cores.',
      'Works with real wave functions when Γ is the only k-point (Quantum ESPRESSO): half the plane waves, same energy.',
      'Uses one thread per process. Threads were slower in every test here.',
      'Adds spin-orbit coupling after the electron cycle where the program allows it (GPAW).',
      'Offers the smallest cell of a crystal when you load a larger one.',
      'Lowers the cutoff of the density response until the matrix fits in memory, and tells you.',
      'Runs one calculation after the other, because two at once on the same cores take longer than both in turn.',
    ].map(t => h('li', t)),
  );
}
