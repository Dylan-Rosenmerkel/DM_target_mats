/* Builders: junctions of two materials, and defects or dopants in a supercell. Both end in the New calculation page. */
'use strict';
const cellOf = async id =>
  id.startsWith('job:') ? api('structure', { job: id.slice(4) }) : api('structure', { id });
const nameOf = id => (S.boot.materials.find(m => m.id === id) || {}).name || id;
/* rounding noise is zero */
const tidy = x => (Math.abs(x) < 1e-6 ? 0 : x);

/* where each builder keeps its choices while Studio is open */
const BENCH = {
  slab: 'surface',
  stm: 'surface',
  adsorb: 'landing',
  interface: 'interface',
  defect: 'defect',
  barrier: 'hop',
  ribbon: 'ribbon',
  dots: 'dot',
};

/* hand a built cell over to the New calculation page. Some cells answer one question only; the others are crystals like any other */
function compute(goalId, d, name, extra, gap) {
  S.mem.structure = {
    structure: d.structure,
    info: d.info,
    view: d.view,
    character: d.character,
    name,
    gap,
    computed: true,
    build: BUILT[goalId] ? { goal: goalId, kpts: d.kpts, extra } : null,
    from: BUILDER[goalId] && BUILDER[goalId] + (S.mem[BENCH[goalId]]?.id || ''), // the way back
  };
  S.mem.draft = null;
  go(BUILT[goalId] ? 'new' : 'new?goal=' + goalId);
}

const MILLER = [
  ['0 0 1', '(001)'],
  ['1 1 0', '(110)'],
  ['1 1 1', '(111)'],
  ['1 0 0', '(100)'],
  ['1 1 -2', '(11−2)'],
  ['other', 'Other…'],
];
function millerField(label, value, on) {
  const box = h('div');
  const text = h('input', {
    value: value.join(' '),
    'aria-label': label + ', Miller indices',
    oninput: () => {
      const v = text.value
        .trim()
        .split(/[\s,]+/)
        .map(Number);
      const ok = v.length === 3 && v.every(Number.isInteger) && v.some(Boolean);
      text.setAttribute('aria-invalid', String(!ok));
      if (ok) on(v);
    },
  });
  const known = MILLER.some(m => m[0] === value.join(' '));
  text.hidden = known;
  add(box, [
    select(
      MILLER,
      known ? value.join(' ') : 'other',
      v => {
        text.hidden = v !== 'other';
        if (v !== 'other') {
          text.value = v;
          on(v.split(' ').map(Number));
        }
      },
      { 'aria-label': label },
    ),
    text,
  ]);
  return h('div.f', h('span', label), box);
}

/* ---- interfaces */
page('interfaces', (box, r) => {
  const one = r.q.one || r.q.tip;
  if (one) {
    const m = S.boot.materials.find(x => x.id === one);
    if (m)
      S.mem.surface = {
        hkl: null, // the server knows which face the crystal shows most readily
        thickness: 14,
        vacuum: 14,
        passivate: 'auto',
        cut: 0,
        ...(S.mem.surface && S.mem.surface.id === m.id && S.mem.surface),
        id: m.id,
        tip: !!r.q.tip,
      };
  }
  const asked = ['ribbon', 'dot', 'land', 'one', 'tip'].find(key => key in r.q);
  const start = asked === 'tip' ? 'one' : asked || 'two';
  const body = h('div', { style: { marginTop: '14px' } });
  const draw = v => {
    clear(body);
    if (v === 'one') add(body, surfaceBuilder());
    else if (v === 'ribbon') add(body, ribbonBuilder(r.q.ribbon));
    else if (v === 'dot') add(body, dotBuilder(r.q.dot));
    else if (v === 'land') add(body, landingBuilder(r.q.land));
    else junctionBuilder(body, r);
  };
  add(box, [
    head(
      'Interfaces',
      'Join two materials and find out whether electrons and holes roll across or get stuck. Or cut one open: a surface against vacuum, a place for an atom or a molecule to land, a ribbon of a single layer, or a quantum dot.',
    ),
    seg(
      [
        ['two', 'Two crystals'],
        ['one', 'One surface'],
        ['land', 'A guest on it'],
        ['ribbon', 'A ribbon'],
        ['dot', 'Quantum dots'],
      ],
      start,
      draw,
      'What to build',
    ),
    body,
  ]);
  draw(start);
});

function junctionBuilder(box, r) {
  const q = (S.mem.interface = S.mem.interface || {
    A: 'cur-GaAs-zincblende',
    B: 'cur-AlAs-zincblende',
    hklA: [1, 1, 0],
    hklB: [1, 1, 0],
    tA: 12,
    tB: 12,
    max_strain: 0.05,
    max_area: 150,
    gap: null,
    index: 0,
  });
  if (r.q.a && q.asked !== r.q.a) Object.assign(q, { A: r.q.a, asked: r.q.a, index: 0 });
  const known = id => id.startsWith('job:') || S.boot.materials.some(m => m.id === id);
  if (!known(q.A)) q.A = S.boot.materials[0].id;
  if (!known(q.B)) q.B = q.A;
  const out = h('div');
  const pickers = h('div.grid.g2.tight');
  let built = null;
  const build = later(
    () =>
      into(
        out,
        async () => {
          const [a, b] = await Promise.all([cellOf(q.A), cellOf(q.B)]);
          const d = await api('tools/interface', {
            ...q,
            structure: a.structure,
            structureB: b.structure,
            nameA: nameOf(q.A),
            nameB: nameOf(q.B),
          });
          built = d;
          return result(d, a, b);
        },
        'Looking for a common cell…',
      ),
    350,
  );
  const one = (k, title) => {
    const m = S.boot.materials.find(x => x.id === q[k]) || {};
    return h(
      'div.panel.gap',
      h(
        'div.row.between',
        h('div', h('span.muted.small', title), h('h2', m.name || q[k])),
        h(
          'button',
          {
            onclick: () =>
              pickDialog(title, x => {
                q[k] = x.id;
                q.index = 0;
                draw();
              }),
          },
          'Change',
        ),
      ),
      h(
        'div.fields',
        millerField('Surface', q['hkl' + k], v => {
          q['hkl' + k] = v;
          q.index = 0;
          build();
        }),
        numField(
          'Thickness (Å)',
          q['t' + k],
          v => {
            if (v > 3) q['t' + k] = v;
            build();
          },
          { min: 4, step: 1 },
        ),
      ),
    );
  };
  const draw = () => {
    clear(pickers, one('A', 'Lower side, sets the in-plane size'), one('B', 'Upper side, strained to fit'));
    build();
  };
  const result = (d, a, b) => {
    const i = d.extra.info;
    const v = viewer(d.view, { height: 400 });
    v.look([0, 1, 0], [0, 0, 1]);
    const size = i.strain < 0.01 ? 'ok' : i.strain < 0.04 ? '' : 'warn';
    const rows = d.matches.map((m, k) =>
      h(
        'tr.click',
        {
          'aria-selected': String(k === q.index),
          onclick: () => {
            q.index = k;
            build();
          },
        },
        h('td', k === q.index ? h('span.tag.acc', 'Used') : ''),
        h('td.num', `${m.na} : ${m.nb}`),
        h('td.num', fmt(m.area, 4)),
        h('td.num', fmt(tidy(100 * m.strain), 3)),
      ),
    );
    const metal = [a, b].some(
      (x, k) => (S.boot.materials.find(m => m.id === q[k ? 'B' : 'A']) || {}).gap_exp === 0,
    );
    return h(
      'div.grid.view',
      h('div', v.el),
      h(
        'div.gap',
        h('h2', `${nameOf(q.A)} | ${nameOf(q.B)}`),
        items([
          { label: 'Size', value: ATOMS(i.natoms) },
          { label: 'Strain put on the upper side', value: tidy(100 * i.strain), unit: '%' },
        ]),
        size === 'warn' &&
          h(
            'div.msg.warn',
            'This much strain moves the band edges by tenths of an eV. Look for another match below, or treat the offset as that of the strained film.',
          ),
        i.natoms > 150 &&
          h(
            'div.msg.warn',
            'A cell this big takes hours on a desktop. Thinner layers or another match help.',
          ),
        metal &&
          h('div.msg', 'One side is a metal: the result is a Schottky barrier, read from its Fermi level.'),
        h(
          'div.row',
          h(
            'button.primary',
            {
              onclick: () =>
                compute(
                  'interface',
                  built,
                  `${nameOf(q.A)} | ${nameOf(q.B)} (${q.hklA.join('')})`,
                  built.extra,
                ),
            },
            'Calculate the band offset',
          ),
          h(
            'button',
            {
              onclick: guard(async () =>
                save(
                  'interface.cif',
                  (await api('tools/export', { structure: d.structure, format: 'cif' })).text,
                ),
              ),
            },
            'Download CIF',
          ),
        ),
        h(
          'div.stack',
          more('Other ways to match the two lattices', `${d.matches.length} found`, () =>
            h(
              'div',
              h(
                'p.muted.small',
                'Smaller cells run faster; less strain is closer to a real junction. Click a line to use it.',
              ),
              h(
                'div.wide',
                h(
                  'table',
                  h(
                    'thead',
                    h(
                      'tr',
                      h('th'),
                      ['Cells A : B', 'Area (Å²)', 'Strain (%)'].map(t => h('th.num', t)),
                    ),
                  ),
                  h('tbody', rows),
                ),
              ),
              h('p.muted.small', `The cell on screen is ${fmt(i.height, 4)} Å high.`),
            ),
          ),
          more('Limits and contact distance', 'for difficult pairs', () =>
            h(
              'div.fields',
              numField('Largest strain (%)', 100 * q.max_strain, v => {
                q.max_strain = v / 100;
                q.index = 0;
                build();
              }),
              numField('Largest area (Å²)', q.max_area, v => {
                q.max_area = v;
                q.index = 0;
                build();
              }),
              numField(
                'Distance at the contact (Å)',
                q.gap,
                v => {
                  q.gap = v;
                  build();
                },
                {},
                'Empty: from the atomic radii',
              ),
              numField(
                'Slide along x (fraction)',
                (q.shift || [0, 0])[0],
                v => {
                  q.shift = [v || 0, (q.shift || [0, 0])[1]];
                  build();
                },
                { step: 0.05 },
              ),
              numField(
                'Slide along y (fraction)',
                (q.shift || [0, 0])[1],
                v => {
                  q.shift = [(q.shift || [0, 0])[0], v || 0];
                  build();
                },
                { step: 0.05 },
              ),
            ),
          ),
          more('How the offset is found', 'three calculations', () =>
            h(
              'div',
              h(
                'p',
                'A periodic crystal has no absolute energy zero, so two bulk calculations cannot be compared directly. The junction itself provides the common ruler:',
              ),
              h(
                'ol',
                h(
                  'li',
                  'The junction gives the step of the average electric potential between the two sides.',
                ),
                h(
                  'li',
                  'A bulk calculation of each side gives its valence-band top above its own average potential.',
                ),
                h('li', 'Offset = potential step + difference of the two bulk values.'),
              ),
              h(
                'p.muted.small',
                'Van de Walle and Martin, Phys. Rev. B 35, 8154 (1987). Valence offsets from PBE are usually within 0.1 to 0.2 eV. For the conduction offset add measured gaps, because PBE gaps are too small.',
              ),
            ),
          ),
        ),
      ),
    );
  };
  add(box, [
    pickers,
    h('div', { style: { marginTop: '28px' } }, out),
    h(
      'div.card.stack',
      { style: { marginTop: '36px' } },
      more('Band diagram of a real junction', 'doping, depletion width, bending over many nanometres', () =>
        bandBending(),
      ),
    ),
  ]);
  draw();
}

/* one crystal cut along a plane, with empty space on both sides */
function surfaceBuilder() {
  const q = (S.mem.surface = S.mem.surface || {
    id: S.boot.materials[0].id,
    hkl: null,
    thickness: 14,
    vacuum: 14,
    passivate: 'auto',
    cut: 0,
    tip: false,
  });
  const out = h('div');
  const top = h('div.panel.gap');
  const where = h('div.gap');
  const name = () => nameOf(q.id);
  const build = later(
    () =>
      into(out, async () => {
        const a = await cellOf(q.id);
        const { id, ...request } = q;
        const { tip } = q;
        const d = await api('tools/slab', { ...request, structure: a.structure });
        const { cuts, capped, surplus } = d.extra;
        clear(
          where,
          cuts.length > 1 &&
            field(
              'Where to cut',
              select(
                cuts.map((x, i) => [String(i), x]),
                String(Math.min(q.cut, cuts.length - 1)),
                k => {
                  q.cut = +k;
                  build();
                },
              ),
              'The same plane can be cut at several heights. The first choice leaves two equal sides if there are any, and breaks the fewest bonds.',
            ),
          field(
            'Hydrogen on the cut bonds',
            seg(
              [
                ['no', 'None'],
                ['below', 'Lower side'],
                ['both', 'Both sides'],
              ],
              capped,
              v => {
                q.passivate = v === 'both' ? true : v === 'no' ? false : v;
                build();
              },
              'Hydrogen on the cut bonds',
            ),
            'Ends the bonds that a cut leaves open in crystals such as silicon. On the lower side alone it leaves the upper surface bare, as a microscope sees it. None for metals, ionic and layered crystals.',
          ),
          capped !== 'no' &&
            Math.max(...surplus.slice(capped === 'below' ? 1 : 0).map(Math.abs)) > 0.01 &&
            h(
              'div.msg.warn',
              'Hydrogen does not settle this surface. Its open bonds hold more or less than one electron each (Ga 3/4, As 5/4), and a whole hydrogen atom leaves the difference behind, so the surface will conduct. A plane with both kinds of atoms, such as (110), has no such charge.',
            ),
        );
        const run = (goalId, name_) => () => compute(goalId, d, name_, d.extra, m.gap_exp);
        const plane = `${name()} (${q.hkl.join('')})`;
        const v = viewer(d.view, { height: 400 });
        v.look([0.35, 1, 0.12], [0, 0, 1]);
        const { info } = d.extra;
        const m = S.boot.materials.find(x => x.id === id) || {};
        return h(
          'div.grid.view',
          h('div', v.el),
          h(
            'div.gap',
            h('h2', plane),
            items(
              [
                { label: 'Size', value: ATOMS(d.info.natoms) },
                {
                  label: 'Repeat distance',
                  value: d.extra.period,
                  unit: 'A',
                  note: 'of the crystal along the normal',
                },
                { label: 'k-points', value: d.kpts.join(' × ') },
                info.dangling != null && { label: 'Capped bonds', value: info.dangling },
              ].filter(Boolean),
            ),
            h(
              'p.muted.small',
              'The slab must be thick enough to look like the crystal in its middle, and the empty space wide enough that the two surfaces do not see each other. Repeat with a thicker slab before you quote a number.',
            ),
            h(
              'div.row',
              h(
                tip ? 'button' : 'button.primary',
                { onclick: run('slab', `${plane} surface`) },
                'Calculate the levels',
              ),
              h(
                tip ? 'button.primary' : 'button',
                { onclick: run('stm', `${plane} under the microscope`) },
                'See it with a microscope',
              ),
              h(
                'button',
                {
                  onclick: guard(async () =>
                    save(
                      'surface.cif',
                      (await api('tools/export', { structure: d.structure, format: 'cif' })).text,
                    ),
                  ),
                },
                'Download CIF',
              ),
            ),
          ),
        );
      }),
    300,
  );
  const draw = guard(async () => {
    if (!q.hkl) q.hkl = (await api('tools/face', { structure: (await cellOf(q.id)).structure })).hkl;
    clear(
      top,
      h(
        'div.row.between',
        h('h2', name()),
        h(
          'button',
          {
            onclick: () =>
              pickDialog('Crystal', m => {
                Object.assign(q, { id: m.id, hkl: null, cut: 0 });
                draw();
              }),
          },
          'Change the crystal',
        ),
      ),
      h(
        'div.fields',
        millerField('Surface', q.hkl, v => {
          q.hkl = v;
          q.cut = 0;
          build();
        }),
        numField(
          'Thickness (Å)',
          q.thickness,
          v => {
            if (v > 3) {
              q.thickness = v;
              build();
            }
          },
          { min: 5, step: 1 },
        ),
        numField(
          'Empty space (Å)',
          q.vacuum,
          v => {
            if (v > 3) {
              q.vacuum = v;
              build();
            }
          },
          { min: 8, step: 1 },
        ),
      ),
      where,
    );
    build();
  });
  draw();
  return h('div', top, h('div', { style: { marginTop: '28px' } }, out));
}

/* macroscopic junction: Poisson equation with the user's numbers */
function bandBending() {
  const d = (S.mem.bend = S.mem.bend || {
    A: { gap: 1.42, chi: 4.07, me: 0.067, mh: 0.5, eps: 12.9, doping: 1e17 },
    B: { gap: 1.8, chi: 3.74, me: 0.09, mh: 0.55, eps: 12, doping: -5e16 },
    T: 300,
  });
  const out = h('div');
  const run = later(
    () =>
      into(out, async () => {
        const j = await api('tools/junction', d);
        const z = [...j.A.z, null, ...j.B.z];
        const two = k => [...j.A[k], null, ...j.B[k]];
        return h(
          'div.gap',
          chart({
            series: [
              { name: 'Conduction band', x: z, y: two('Ec'), slot: 1 },
              { name: 'Valence band', x: z, y: two('Ev'), slot: 0 },
            ],
            x: { label: 'Distance from the junction (nm)' },
            y: { label: 'Energy from the Fermi level (eV)' },
            hlines: [{ y: 0, label: 'Fermi level' }],
            read: 'The highest filled and the lowest empty energy on the way through the junction. Electrons roll down the upper line, holes float up the lower one. The bent region near the middle is where the built-in field is.',
            file: 'band-bending',
            height: 320,
          }),
          items([
            { label: 'Total bending', value: Math.abs(j.bending_eV), unit: 'eV' },
            { label: 'Bent region, left', value: j.width_A_nm, unit: 'nm' },
            { label: 'Bent region, right', value: j.width_B_nm, unit: 'nm' },
            { label: 'Conduction step', value: j.dEc, unit: 'eV' },
            { label: 'Valence step', value: j.dEv, unit: 'eV' },
          ]),
          !j.converged && h('div.msg.warn', 'The solver did not settle. Try less extreme doping.'),
        );
      }),
    400,
  );
  const side = (k, t) =>
    h(
      'div',
      h('h3', t),
      h(
        'div.fields',
        { style: { marginTop: '8px' } },
        [
          ['gap', 'Gap (eV)'],
          ['chi', 'Electron affinity (eV)'],
          ['me', 'Electron mass'],
          ['mh', 'Hole mass'],
          ['eps', 'Dielectric constant'],
        ].map(([p, l]) =>
          numField(
            l,
            d[k][p],
            v => {
              if (v != null) {
                d[k][p] = v;
                run();
              }
            },
            { step: 0.01 },
          ),
        ),
        sciField(
          'Doping (cm⁻³)',
          d[k].doping,
          v => {
            d[k].doping = v;
            run();
          },
          'Positive: donors. Negative: acceptors',
        ),
      ),
    );
  run();
  return h(
    'div.gap',
    h('div.grid.g2', side('A', 'Left'), side('B', 'Right')),
    out,
    h(
      'p.muted.small',
      'To use a computed offset, change the electron affinity of one side until the conduction step matches it. One-dimensional Poisson equation with Fermi-Dirac carriers; no interface charge.',
    ),
  );
}

/* ---- defects and doping */
const DOPANT = {
  4: ['P', 'As', 'B', 'Ga', 'S'],
  3: ['Si', 'Zn', 'Mg', 'C'],
  5: ['Te', 'Se', 'C', 'Si'],
  2: ['Al', 'Ga', 'Na'],
  6: ['Cl', 'N', 'F'],
};
page('defects', async (box, r) => {
  const id = r.q.m || (S.mem.defect && S.mem.defect.id) || 'cur-Si-diamond';
  const q =
    S.mem.defect && S.mem.defect.id === id
      ? S.mem.defect
      : (S.mem.defect = { id, kind: 'substitute', index: 0, element: null, length: 10 });
  let host;
  try {
    const p = await cellOf(id);
    host = await api('structure', { structure: p.structure, ops: [{ op: 'conventional' }] });
  } catch (e) {
    add(box, [head('Defects and doping'), errorBox(e)]);
    return;
  }
  const rec = S.boot.materials.find(m => m.id === id) || {};
  const { sites } = host; /* one per symmetry class */
  if (!sites.some(s => s.index === q.index)) q.index = sites[0].index;
  const out = h('div');
  const form = h('div.panel.gap');
  let voids = null;
  const build = later(
    () =>
      into(out, async () => {
        const d = await api('tools/defect', { ...q, structure: host.structure, conventional: false });
        const x = d.extra;
        const v = viewer(d.view, { height: 400 });
        const at = nearest(d, x.site);
        if (at != null) {
          v.mark.add(at);
          v.faded = true;
          v.build();
        }
        const eV = x.charges.map(c => (c > 0 ? '+' + c : fmt(c))).join(', ');
        return h(
          'div.grid.view',
          h(
            'div',
            v.el,
            h(
              'p.muted.small',
              { style: { marginTop: '8px' } },
              q.kind === 'vacancy'
                ? 'The missing atom leaves an empty place.'
                : 'The orange atom is the foreign one.',
            ),
          ),
          h(
            'div.gap',
            h('h2', sentenceCase(x.title)),
            items([
              { label: 'Supercell', value: ATOMS(d.info.natoms) },
              { label: 'Charge states to calculate', value: eV },
            ]),
            d.info.natoms > 130 &&
              h('div.msg.warn', 'A cell this big, in several charge states, takes many hours on a desktop.'),
            h(
              'div.row',
              h(
                'button.primary',
                { onclick: () => compute('defect', d, `${rec.name || id}: ${x.title}`, x, rec.gap_exp) },
                'Calculate the levels',
              ),
              h(
                'button',
                { onclick: () => compute('scf', d, `${rec.name || id}: ${x.title}`) },
                'Another question about this cell',
              ),
            ),
            h(
              'div.stack',
              more(
                'Concentration',
                `${fmt(x.concentration_cm3, 2)} ${unit('cm^-3')}, more than in a real sample`,
                () =>
                  h(
                    'p',
                    `One defect in ${x.n.join(' × ')} cells is ${fmt(100 * x.fraction, 2)} % of the atoms. Real doping is 10¹⁴ to 10²⁰ cm⁻³, far more dilute. The supercell must only be big enough that the defect does not feel its own copies. Compare two sizes before quoting a level.`,
                  ),
              ),
              more('What the calculation does', 'and how far to trust it', () =>
                h(
                  'div',
                  h(
                    'p',
                    'The pure supercell and the defect cell are computed in every charge state. The Fermi level at which one charge state becomes cheaper than the next is the donor or acceptor level.',
                  ),
                  h(
                    'p',
                    'A charged cell repeats itself forever, so its copies repel each other. Studio subtracts two thirds of the point-charge energy (Lany and Zunger, 2008) for deep levels and nothing for shallow ones, whose charge is spread over the whole cell.',
                  ),
                  h(
                    'p',
                    'With PBE, levels inherit the too small gap. Shallow levels keep their distance to the band edge; deep ones need a hybrid functional (HSE06).',
                  ),
                ),
              ),
            ),
          ),
        );
      }),
    300,
  );
  const drawForm = () => {
    const elements = DOPANT[
      {
        Si: 4,
        Ge: 4,
        C: 4,
        Sn: 4,
        Ga: 3,
        Al: 3,
        In: 3,
        As: 5,
        P: 5,
        N: 5,
        Sb: 5,
        Zn: 2,
        Cd: 2,
        O: 6,
        S: 6,
        Se: 6,
        Te: 6,
      }[(sites.find(s => s.index === q.index) || {}).element]
    ] || ['B', 'P', 'Al', 'Na', 'Cl'];
    if (q.kind !== 'vacancy' && !q.element)
      q.element = elements.find(e => !host.info.elements.includes(e)) || 'P';
    const el = h('input', {
      value: q.element || '',
      maxlength: 2,
      size: 4,
      'aria-label': 'Element',
      style: { width: '74px' },
      oninput: () => {
        const v = el.value.trim();
        if (/^[A-Z][a-z]?$/.test(v)) {
          q.element = v;
          build();
        }
      },
    });
    clear(
      form,
      h(
        'div.row.between',
        h('h2', rec.name || id),
        h(
          'button',
          { onclick: () => pickDialog('Host crystal', m => go('defects?m=' + m.id)) },
          'Change the crystal',
        ),
      ),
      seg(
        [
          ['substitute', 'Replace an atom'],
          ['vacancy', 'Remove an atom'],
          ['interstitial', 'Add an atom'],
        ],
        q.kind,
        v => {
          q.kind = v;
          drawForm();
          build();
        },
        'Kind of defect',
      ),
      h(
        'div.fields',
        q.kind === 'interstitial'
          ? h(
              'div.f',
              h('span', 'Place'),
              voids
                ? select(
                    voids.map((x, i) => [i, `${i + 1}: ${x.neighbours.replace(/ A$/, ' Å')}`]),
                    q.void || 0,
                    v => {
                      q.void = +v;
                      q.pos = voids[+v].pos;
                      build();
                    },
                  )
                : h('span.muted.small', 'Looking for empty places…'),
            )
          : field(
              'Site',
              select(
                sites.map(s => [
                  s.index,
                  `${s.element} (${s.count === 1 ? 'one' : `${s.count} alike`} in the cell)`,
                ]),
                q.index,
                v => {
                  q.index = +v;
                  q.element = null;
                  drawForm();
                  build();
                },
              ),
            ),
        q.kind !== 'vacancy' &&
          h(
            'div.f',
            h('span', 'New element'),
            h(
              'div.row',
              el,
              h(
                'div.chips',
                elements.map(e =>
                  h(
                    'button.chip',
                    {
                      type: 'button',
                      onclick: () => {
                        el.value = q.element = e;
                        build();
                      },
                    },
                    e,
                  ),
                ),
              ),
            ),
          ),
        numField(
          'Supercell edge (Å)',
          q.length,
          v => {
            if (v >= 4) {
              q.length = v;
              build();
            }
          },
          { min: 5, step: 1 },
          'At least this long',
        ),
      ),
    );
    if (q.kind === 'interstitial' && !voids)
      guard(async () => {
        voids = (await api('tools/voids', { structure: host.structure })).sites;
        if (!voids.length) {
          clear(out, h('div.msg.warn', 'This crystal has no hole that is large enough for an extra atom.'));
          return;
        }
        q.void = 0;
        q.pos = voids[0].pos;
        drawForm();
        build();
      })();
  };
  add(box, [
    head(
      'Defects and doping',
      'Put a foreign atom, a hole or an extra atom into a crystal and see whether it gives or takes electrons.',
    ),
    form,
    h('div', { style: { marginTop: '28px' } }, out),
    h(
      'div.card.stack',
      { style: { marginTop: '36px' } },
      more('How many carriers does doping give?', 'Fermi level and freeze-out against temperature', () =>
        carrierBox(rec),
      ),
    ),
  ]);
  drawForm();
  if (q.kind !== 'interstitial') build();
});
function nearest(d, site) {
  let best = null;
  let m = 1e9;
  const C = d.structure.cell;
  d.structure.atoms.forEach((a, i) => {
    const f = [a[1], a[2], a[3]].map((x, k) => x - site[k]);
    const r = V.len(
      V.frac(
        f.map(x => x - Math.round(x)),
        C,
      ),
    );
    if (r < m) [m, best] = [r, i];
  });
  return m < 0.4 ? best : null;
}
function carrierBox(rec = {}) {
  const old = S.mem.carriers;
  const d = (S.mem.carriers = {
    gap: 1.17,
    me: 0.32,
    valleys: 6,
    mh: 0.55,
    eps: 11.7,
    Nd: 1e16,
    Na: 0,
    Ed: 0.045,
    Ea: 0.045,
    Tmin: 10,
    Tmax: 1000,
    ...old,
    of: rec.id,
    ...(rec.gap_exp && (!old || old.of !== rec.id) && { gap: rec.gap_exp }), // another crystal brings its own gap
  });
  const out = h('div');
  const run = later(
    () =>
      into(out, async () => {
        const c = await api('tools/carriers', d);
        const pos = L => L.map(x => (x > 1 ? x : null));
        const mott = d.Nd > c.mott_n || d.Na > c.mott_p;
        return h(
          'div.gap',
          h(
            'div.grid.g2',
            chart({
              series: [
                { name: 'Electrons', x: c.T, y: pos(c.n) },
                { name: 'Holes', x: c.T, y: pos(c.p), slot: 1 },
                { name: 'Pure crystal', x: c.T, y: pos(c.ni), slot: 2, dash: '5 4' },
              ],
              x: { label: 'Temperature (K)', log: true },
              y: { label: 'Carriers per cm³', log: true, span: 16 },
              read: 'Free electrons and holes at each temperature. At low temperature they stay on their donors. In the flat part every donor has given its electron. At high temperature the crystal makes its own pairs, and all lines meet.',
              file: 'carriers',
              height: 290,
            }),
            chart({
              series: [{ x: c.T, y: c.Ef }],
              x: { label: 'Temperature (K)', log: true },
              y: { label: 'Fermi level above the valence band (eV)', lim: [-0.05, c.gap + 0.05] },
              hlines: [
                { y: 0, label: 'valence band' },
                { y: c.gap, label: 'conduction band' },
              ],
              read: 'Where the Fermi level lies between the two bands. Close to the conduction band the crystal conducts by electrons, close to the valence band by holes. With heat it moves to the middle.',
              file: 'fermi-level',
              height: 290,
            }),
          ),
          items([
            { label: 'Size of a donor state', value: c.bohr_n, unit: 'A', note: 'effective Bohr radius' },
            { label: 'Size of an acceptor state', value: c.bohr_p, unit: 'A' },
            { label: 'Turns metallic above', value: c.mott_n, unit: 'cm^-3', note: 'donors, Mott criterion' },
          ]),
          mott &&
            h(
              'div.msg.warn',
              'Above the Mott density the dopant states merge into a band: the crystal conducts at any temperature and freeze-out as drawn does not happen.',
            ),
        );
      }),
    350,
  );
  const n = (k, l, step) =>
    numField(
      l,
      d[k],
      v => {
        d[k] = v ?? '';
        run();
      },
      { step },
    );
  run();
  return h(
    'div.gap',
    h(
      'div.fields',
      n('gap', 'Gap (eV)', 0.01),
      n('me', 'Electron mass, one valley', 0.01),
      n('valleys', 'Conduction valleys', 1),
      n('mh', 'Hole mass', 0.01),
      n('eps', 'Dielectric constant', 0.1),
      sciField('Donors (cm⁻³)', d.Nd, v => {
        d.Nd = v;
        run();
      }),
      n('Ed', 'Donor depth (eV)', 0.001),
      sciField('Acceptors (cm⁻³)', d.Na, v => {
        d.Na = v;
        run();
      }),
      n('Ea', 'Acceptor depth (eV)', 0.001),
    ),
    out,
    h(
      'p.muted.small',
      'The starting values are for silicon, whose conduction band has six equal valleys (germanium 4, GaAs 1). An empty depth uses 13.6 eV × mass / ε².',
    ),
  );
}
