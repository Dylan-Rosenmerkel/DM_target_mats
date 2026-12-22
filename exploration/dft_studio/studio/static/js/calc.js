/* New calculation: material -> question -> method -> settings -> run. One page, every choice explained, everything editable. */
'use strict';

const FIT = { best: 'Suggested', good: 'Good choice', ok: '', avoid: 'Not advised', no: 'Not possible' };
const FIT_ORDER = { best: 0, good: 1, ok: 2, avoid: 3, no: 4 };
const COST = ['', 'about as fast as PBE', '2 to 3 times PBE', '5 to 10 times PBE', '30 to 100 times PBE'];
const BUILT = {
  slab: 'Surface slab',
  interface: 'Junction of two crystals',
  defect: 'Crystal with a defect',
};

/* Options that only some goals have: [key, label, default, hint, kind]. An empty field means "use the default". */
const GOAL_OPTIONS = {
  bands: [
    ['npoints', 'Points along the path', 120, 'More points give smoother lines.'],
    ['empty', 'Empty bands', 12, 'How many bands above the gap are computed.'],
    ['path', 'Path', '', 'Leave empty for the standard path. Example: GXWKGL', 'text'],
  ],
  dos: [
    ['width', 'Broadening (eV)', 0.1, 'Each state becomes a Gaussian of this width.'],
    ['emax', 'Highest energy above the gap (eV)', 10, ''],
  ],
  relax: [['max_steps', 'Stop after this many steps', 60, '']],
  eos: [
    ['npoints', 'Number of volumes', 7, ''],
    ['range', 'Largest change of length', 0.04, '0.04 means from −4 % to +4 %.'],
  ],
  optics: [
    [
      'gap_target',
      'True gap (eV)',
      '',
      'If you know it: empty bands are shifted so that the gap becomes this value. DFT gaps are too small.',
    ],
    ['scissor', 'Or: shift of the empty bands (eV)', '', 'Overrides the line above.'],
    ['eta', 'Broadening (eV)', 0.1, ''],
    ['omegamax', 'Highest frequency (eV)', 60, ''],
    ['nbands', 'Number of bands', '', 'Empty: chosen from the number of atoms.'],
    ['all_bands', 'Use all bands', false, 'Most accurate, slowest.', 'check'],
    [
      'q_steps',
      'Finite momentum',
      '',
      'Steps on the k-point grid along the first reciprocal vector, for example 1 2 3. Gives the loss function at finite q, which heavy dark matter needs.',
      'list',
    ],
  ],
  phonons: [
    [
      'supercell',
      'Supercell',
      '2 2 2',
      'Repeats of the cell. Forces should have died out at its edge, about 10 Å.',
      'list',
    ],
    ['displacement', 'Displacement (Å)', 0.02, ''],
  ],
  elastic: [['strain', 'Strain amplitude', 0.006, 'Small enough to stay in the linear range.']],
  slab: [['relax', 'Relax the atoms first', false, 'Surfaces with cut bonds rebuild. Slower.', 'check']],
  interface: [
    [
      'relax',
      'Relax the atoms first',
      false,
      'Matters when the bond lengths of the two sides differ.',
      'check',
    ],
  ],
  defect: [
    [
      'eps_static',
      'Static dielectric constant of the crystal',
      '',
      'For the image-charge correction. Si 11.7, GaAs 12.9.',
    ],
    [
      'relax',
      'Relax the atoms around the defect',
      true,
      'Needed for real levels: neighbours move by 0.1 Å or more.',
      'check',
    ],
  ],
  tddft: [
    [
      'kernels',
      'Theory',
      ['RPA', 'ALDA'],
      'Computing several costs little: they share the expensive part. Only the Bethe-Salpeter equation adds much time.',
      'pick',
      [
        ['RPA', 'RPA', 'Electrons respond to the average field only. The baseline.'],
        [
          'ALDA',
          'TDDFT, local kernel',
          'Good for molecules, plasmons and energy loss at finite momentum. No excitons in crystals.',
        ],
        ['LR', 'TDDFT, long-range kernel', 'Cheap excitons for semiconductors. Needs the true gap.'],
        ['Bootstrap', 'TDDFT, bootstrap kernel', 'Like the one above, with its strength found by itself.'],
        [
          'BSE',
          'Bethe-Salpeter (excitons)',
          'The reference for absorption edges and excitons. Small cells only.',
        ],
      ],
    ],
    [
      'momenta',
      'Loss function at every momentum',
      false,
      'For dark-matter rates without a momentum model, and for rates that change with direction through the day. One response calculation per k-point.',
      'check',
    ],
    [
      'states',
      'Molecules: list this many excited states',
      0,
      'One by one, including dark ones, with the orbitals they connect. 0 switches it off.',
    ],
    [
      'gap_target',
      'Crystals: true gap (eV)',
      '',
      'Empty bands are shifted so that the gap becomes this value.',
    ],
    [
      'eta',
      'Broadening (eV)',
      0.1,
      'Its tail reaches below real transitions: use 0.05 or less for rates close to the threshold.',
    ],
    ['omegamax', 'Highest energy (eV)', '', 'Empty: 60 for crystals, 40 for molecules.'],
    [
      'ecut_resp',
      'Response cutoff (eV)',
      '',
      'Sets the largest momentum stored and how finely the electrons can screen. Empty: 60.',
    ],
    [
      'empty_energy',
      'Empty bands up to (eV)',
      '',
      'Above the bottom of the potential. Empty: 60 for crystals, 25 for molecules.',
    ],
    ['alpha', 'Strength of the long-range kernel', '', 'Empty: from the dielectric constant.'],
    ['bse_valence', 'BSE: filled bands', 4, ''],
    ['bse_conduction', 'BSE: empty bands', 4, ''],
    ['q_list', 'Quantum ESPRESSO: momenta (1/Å)', '0.1 0.3 0.6', 'One run each.', 'list'],
    ['q_dir', 'Quantum ESPRESSO: direction', '1 0 0', '', 'list'],
    ['lanczos', 'Quantum ESPRESSO: Lanczos steps', 600, 'More steps resolve sharper lines.'],
  ],
  dfpt: [
    [
      'qgrid',
      'Momentum grid',
      '2 2 2',
      'Vibrations are computed on this grid and interpolated between. 1 1 1 gives only the long waves: infrared and dielectric constants.',
      'list',
    ],
    [
      'fields',
      'Electric fields and Born charges',
      true,
      'For materials with a gap. Switch off for metals.',
      'check',
    ],
    ['tr2_ph', 'Convergence limit', 1e-14, '', 'sci'],
    ['mixing', 'Mixing', 0.7, 'Lower it if the response does not converge.'],
  ],
  wannier: [
    [
      'bands',
      'Which bands',
      'valence',
      '',
      'choice',
      [
        [
          'valence',
          'Filled bands',
          'One orbital per bond or lone pair. Always works for a material with a gap.',
        ],
        [
          'frontier',
          'Bands around the gap',
          'Atomic-like orbitals that describe filled and lowest empty bands. This is the tight-binding model.',
        ],
      ],
    ],
    [
      'wkpts',
      'Grid for the orbitals',
      '',
      'Empty: from the k-points above. 6 6 6 or more for smooth bands in small cells.',
      'list',
    ],
    ['orbitals', 'Draw the orbitals', true, 'Stores them for the 3D viewer.', 'check'],
    [
      'num_wann',
      'Number of orbitals',
      '',
      'Empty: from the elements (s and p shells, d for transition metals).',
    ],
    [
      'projections_text',
      'Starting orbitals',
      '',
      'Empty: found automatically. Otherwise in the notation of Wannier90, for example Si:sp3',
      'text',
    ],
    ['skip', 'Lowest bands to leave out', 0, 'For semicore states far below the others.'],
    [
      'froz_max',
      'Exact up to (eV)',
      '',
      'Bands below this energy, on the scale of the run, are reproduced exactly. Empty: 2 eV above the gap.',
    ],
    ['npoints', 'Points along the path', 100, ''],
  ],
  converge: [
    ['ecuts', 'Cutoffs to try (eV)', '', 'Empty: five values around the chosen cutoff.', 'list'],
    ['kgrids', 'k-point counts to try', '', 'Along the shortest direction, for example 4 6 8 10.', 'list'],
  ],
};

/* When an option applies: (params, material) -> yes or no. Options not listed always apply. */
const molecule = m => m.character === 'molecule';
const withKernel =
  (...names) =>
  (p, m) =>
    p.engine === 'gpaw' && !molecule(m) && ((p.options || {}).kernels || []).some(k => names.includes(k));
const inGPAW = p => p.engine === 'gpaw';
const inQE = p => p.engine === 'qe';
const APPLIES = {
  tddft: {
    momenta: inGPAW,
    states: (p, m) => inGPAW(p) && molecule(m),
    gap_target: (p, m) => inGPAW(p) && !molecule(m),
    ecut_resp: inGPAW,
    empty_energy: inGPAW,
    alpha: withKernel('LR'),
    bse_valence: withKernel('BSE'),
    bse_conduction: withKernel('BSE'),
    q_list: inQE,
    q_dir: inQE,
    lanczos: inQE,
  },
};
const KERNEL_APPLIES = (id, p, m) => ['RPA', 'ALDA'].includes(id) || (inGPAW(p) && !molecule(m));
/* Options behind "More options", so that the common ones stand out. */
const FINE = {
  bands: ['empty', 'path'],
  optics: ['scissor', 'eta', 'omegamax', 'nbands', 'all_bands', 'q_steps'],
  tddft: ['eta', 'omegamax', 'ecut_resp', 'empty_energy', 'alpha', 'q_dir', 'lanczos'],
  dfpt: ['tr2_ph', 'mixing'],
  wannier: ['num_wann', 'projections_text', 'skip', 'froz_max', 'npoints'],
};
const SECTIONS = [
  ['start', 'Start here'],
  ['property', 'Properties'],
];

/* ---- state of the page; survives visits to other pages */
class Draft {
  constructor(material, reuse) {
    this.material = material;
    this.build = material.build || null;
    this.mode = 'single';
    this.goal = this.build ? this.build.goal : 'scf';
    this.recipe = 'all';
    this.quality = keep.get('quality', 'standard');
    this.params = null;
    this.touched = {};
    this.advice = null;
    this.name = null;
    this.cores = null;
    this.files = null;
    this.xc = [];
    if (reuse) this.adopt(reuse);
  }

  /* start from the settings of an earlier run instead of the suggested ones */
  adopt({ goal: g, params, extra, cores }) {
    const { options, xc, ...rest } = params;
    this.goal = g;
    this.touched = rest;
    this.params = { ...rest, options: { ...options } };
    this.xc = xc || [];
    this.cores = cores;
    if (BUILT[g]) this.build = { goal: g, extra, kpts: rest.kpts };
  }

  /* ask for suggested settings; what the user has set by hand stays */
  async advise() {
    const { structure, gap, computed } = this.material;
    this.advice = await api('advise', { structure, goal: this.goal, quality: this.quality, gap, computed });
    const options = (this.params && this.params.options) || {};
    this.params = { ...this.advice.params, ...this.touched, options: { ...this.defaults(), ...options } };
    if (this.build && !this.touched.kpts) this.params.kpts = this.build.kpts;
    if (this.params.functional === 'libxc') this.params.xc = this.xc;
  }

  defaults() {
    return this.goal === 'defect' ? { relax: true } : {};
  }

  set(key, value) {
    this.params[key] = value;
    this.touched[key] = value;
  }

  request() {
    const m = this.material;
    const options = Object.fromEntries(
      Object.entries(this.params.options || {}).filter(([, v]) => v !== '' && v != null),
    );
    return {
      name: this.name || `${m.name}: ${sentence(goal(this.goal).name)}`,
      goal: this.goal,
      structure: m.structure,
      params: { ...this.params, options },
      extra: this.build ? this.build.extra : {},
      cores: this.cores || undefined,
      material_id: m.id,
      gap_exp: m.gap,
    };
  }
}

const stepBox = (title, sub, ...body) =>
  h('section.step', h('h2.name', title), h('div.gap', sub && h('p', sub), body));

page('new', async (box, r) => {
  const chosen = S.mem.structure;
  if (r.q.m && (!chosen || chosen.id !== r.q.m)) await chooseMaterial(r.q.m);
  if (!S.mem.structure) {
    add(box, [
      head('New calculation', 'First pick the material. You can also start from the page of any material.'),
      matPicker(async m => {
        await chooseMaterial(m.id);
        show();
      }),
    ]);
    return;
  }
  if (!S.mem.draft || S.mem.draft.material !== S.mem.structure || S.mem.reuse)
    S.mem.draft = new Draft(S.mem.structure, S.mem.reuse);
  S.mem.reuse = null;
  if (r.q.goal) S.mem.draft.goal = r.q.goal;
  await new CalcPage(box, S.mem.draft).start();
});

/* load a library entry as the material of the next calculation, in its smallest cell */
async function chooseMaterial(id) {
  const d = await api('structure', { id, ops: [{ op: 'primitive' }] });
  const m = S.boot.materials.find(x => x.id === id) || {};
  S.mem.structure = {
    structure: d.structure,
    info: d.info,
    view: d.view,
    character: d.character,
    name: m.name || d.info.formula,
    id,
    gap: m.gap_exp,
  };
  S.mem.draft = null;
  return S.mem.structure;
}

/* recipes that make sense for this kind of material */
const recipesFor = m =>
  S.boot.recipes.filter(x => (x.for ? x.for.includes(m.character) : m.character !== 'molecule'));

class CalcPage {
  constructor(box, draft) {
    this.box = box;
    this.d = draft;
    this.steps = h('div');
    this.side = h('div.panel.stick.gap');
    this.preview = later(() => this.review(), 350);
  }

  async start() {
    const material = this.d.material;
    add(this.box, [head('New calculation', null), h('div.grid.side', this.steps, this.side)]);
    this.materialStep = this.stepMaterial(material);
    this.goalStep = h('div');
    this.methodStep = h('div');
    this.settingStep = h('div');
    clear(this.steps, this.materialStep, this.goalStep, this.methodStep, this.settingStep);
    this.drawGoal();
    await this.update();
  }

  /* new goal or quality: ask for advice, then redraw what depends on it */
  async update() {
    this.d.files = null;
    if (this.d.mode === 'single') {
      await this.d.advise();
      this.drawMethod();
      this.drawSettings();
    } else {
      await this.drawRecipe();
    }
    this.review();
  }

  stepMaterial(m) {
    const change = h(
      'button.sm',
      {
        onclick: () =>
          pickDialog('Choose a material', async x => {
            await chooseMaterial(x.id);
            show();
          }),
      },
      'Change',
    );
    const smallest = guard(async () => {
      const s = await api('structure', { structure: m.structure, ops: [{ op: 'primitive' }] });
      S.mem.structure = { ...m, structure: s.structure, info: s.info, view: s.view, character: s.character };
      S.mem.draft = null;
      show();
    });
    return stepBox(
      'Material',
      null,
      h(
        'div.row',
        { style: { gap: '18px' } },
        m.id &&
          !this.d.build &&
          h('div.shot', { style: { width: '104px', height: '88px' } }, crystal(m.id, m.name)),
        h(
          'div',
          h('h3', m.name),
          h('div.muted', chem(m.info.formula), `, ${ATOMS(m.info.natoms)}`),
          h('div.muted.small', this.d.build ? BUILT[this.d.build.goal] : KIND[m.character]),
        ),
        change,
        m.info.reducible > 1 &&
          !this.d.build &&
          h(
            'button.sm',
            { onclick: smallest, title: 'The same crystal, described with fewer atoms' },
            `Use the smallest cell (${ATOMS(m.info.natoms_primitive)})`,
          ),
      ),
      m.info.warnings.map(w => h('div.msg.warn', ang(w))),
    );
  }

  drawGoal() {
    const d = this.d;
    if (d.build) {
      const g = goal(d.goal);
      clear(this.goalStep, stepBox('Question', g.q, h('p.small.muted', ang(g.what))));
      return;
    }
    const body = h('div');
    const tile = (x, on, pressed, sub) =>
      h(
        'button.pick',
        { type: 'button', 'aria-pressed': String(pressed), onclick: on },
        h('b', x.name),
        h('small', sub),
      );
    const draw = () => {
      if (d.mode === 'single') {
        const tiles = group =>
          h(
            'div.picks',
            S.boot.goals.filter(g => g.group === group).map(g => askButton(g, choose(g), g.id === d.goal)),
          );
        const choose = g =>
          guard(async () => {
            d.goal = g.id;
            d.touched = {};
            d.params = null;
            draw();
            await this.update();
          });
        clear(
          body,
          SECTIONS.map(([id, title]) => [h('h4', { style: { margin: '20px 0 9px' } }, title), tiles(id)]),
          h(
            'div.stack',
            { style: { marginTop: '10px' } },
            more(
              'Beyond the basics',
              'excitations, response theory, Wannier functions',
              () => tiles('advanced'),
              goal(d.goal).group === 'advanced',
            ),
          ),
          h('p.muted.small', { style: { margin: '10px 0 0' } }, ang(goal(d.goal).what)),
          h(
            'p.small',
            { style: { margin: '8px 0 0' } },
            'Surfaces, junctions and dopants have their own builders: ',
            link('#/interfaces?one=' + (d.material.id || ''), 'surfaces'),
            ', ',
            link('#/interfaces?a=' + (d.material.id || ''), 'interfaces'),
            ', ',
            link('#/defects?m=' + (d.material.id || ''), 'defects and doping'),
            '.',
          ),
        );
      } else {
        const choose = x =>
          guard(async () => {
            d.recipe = x.id;
            draw();
            await this.update();
          });
        clear(
          body,
          h(
            'div.picks',
            recipesFor(d.material).map(x => tile(x, choose(x), x.id === d.recipe, x.what)),
          ),
        );
      }
    };
    const mode = seg(
      [
        ['single', 'One calculation'],
        ['recipe', 'A complete set'],
      ],
      d.mode,
      guard(async v => {
        d.mode = v;
        const fitting = recipesFor(d.material);
        if (!fitting.some(x => x.id === d.recipe)) d.recipe = fitting[0].id;
        draw();
        await this.update();
      }),
      'How many calculations',
    );
    draw();
    clear(this.goalStep, stepBox('Question', null, mode, body));
  }

  qualityRow() {
    const d = this.d;
    const note = h('span.muted.small', S.boot.quality[d.quality].note);
    return h(
      'div.row',
      seg(
        Object.entries(S.boot.quality).map(([k, v]) => [k, v.name]),
        d.quality,
        guard(async v => {
          d.quality = v;
          keep.set('quality', v);
          note.textContent = S.boot.quality[v].note;
          for (const k of ['ecut', 'kpts', 'conv', 'fmax']) delete d.touched[k];
          await this.update();
        }),
        'Quality',
      ),
      note,
    );
  }

  drawMethod() {
    const d = this.d;
    const fits = d.advice.functionals;
    const all = [...S.boot.functionals].sort((a, b) => FIT_ORDER[fits[a.id].fit] - FIT_ORDER[fits[b.id].fit]);
    const short = all.filter(f => ['best', 'good'].includes(fits[f.id].fit)).slice(0, 5);
    const current = fn(d.params.functional);
    if (!short.some(f => f.id === current.id)) short.push(current);
    const choose = f => {
      d.set('functional', f.id);
      if (f.needs_U && !Object.keys(d.params.U || {}).length) d.set('U', this.defaultU());
      if (f.id === 'libxc') d.params.xc = d.xc;
      if (!this.runsWith(f, d.params.engine)) {
        const e = S.boot.engines.find(x => this.runsWith(f, x.id) && x.goals.includes(d.goal));
        if (e) d.set('engine', e.id);
      }
      this.drawMethod();
      this.drawSettings();
      this.preview();
    };
    clear(
      this.methodStep,
      stepBox(
        'Method',
        null,
        this.qualityRow(),
        h('h3', 'Functional'),
        h(
          'p.muted.small',
          'The recipe for how electrons avoid each other. It decides what the result can be trusted for.',
        ),
        h(
          'div.picks',
          short.map(f => functionalPick(f, fits[f.id], f.id === current.id, () => choose(f))),
        ),
        this.functionalDetail(current),
        more(
          'All functionals',
          `${S.boot.functionals.length} selected ones, or any of the ${libxcCount()} in libxc`,
          () => functionalList(all, fits, current.id, choose),
        ),
        h('h3', 'Program'),
        h(
          'div.picks',
          S.boot.engines.map(e => this.enginePick(e, current)),
        ),
      ),
    );
  }

  runsWith(f, engineId) {
    return !!f[engineId];
  }

  enginePick(e, f) {
    const d = this.d;
    const status = S.boot.status[e.id] || {};
    const can = this.runsWith(f, e.id) && e.goals.includes(d.goal);
    const state = !can
      ? h('span.tag', this.runsWith(f, e.id) ? 'Not for this question' : `No ${f.name}`)
      : status.ok
        ? h('span.tag.ok', e.runs ? 'Ready' : 'Writes input files')
        : h('span.tag.warn', 'Not installed here');
    return h(
      'button.pick',
      {
        type: 'button',
        'aria-pressed': String(d.params.engine === e.id),
        'aria-disabled': String(!can),
        onclick: () => {
          if (!can) return toast(`${e.name} cannot do this combination in Studio.`);
          d.set('engine', e.id);
          this.drawMethod();
          this.drawSettings();
          return this.preview();
        },
      },
      h('div.row.between', h('b', e.name), state),
      h('small', ang(e.short)),
    );
  }

  functionalDetail(f) {
    const d = this.d;
    const parts = [functionalFacts(f)];
    if (f.id === 'libxc')
      parts.unshift(
        libxcPicker(d.xc, () => {
          d.params.xc = d.xc;
          this.preview();
        }),
      );
    return h('div.note', parts);
  }

  defaultU() {
    const els = this.d.material.info.elements.filter(e => S.boot.hubbard.U[e]);
    return Object.fromEntries(els.map(e => [e, S.boot.hubbard.U[e]]));
  }

  drawSettings() {
    const d = this.d;
    const p = d.params;
    const why = Object.fromEntries(d.advice.reasons.map(x => [x.key, x.text]));
    const changed = (k, v) => {
      d.set(k, v);
      this.preview();
    };
    const kpts = [0, 1, 2].map(i =>
      h('input', {
        type: 'number',
        min: 1,
        max: 60,
        value: p.kpts[i],
        'aria-label': `k-points along vector ${i + 1}`,
        oninput: e => {
          const k = [...p.kpts];
          k[i] = +e.target.value;
          changed('kpts', k);
        },
      }),
    );
    const f = fn(p.functional);
    const main = h(
      'div.fields',
      field('k-points', h('div.tri', kpts), ang(why.kpts)),
      numField(
        'Plane-wave cutoff (eV)',
        p.ecut,
        v => changed('ecut', v),
        { min: 100, step: 50 },
        ang(
          why.ecut ||
            (p.engine === 'gpaw'
              ? 'How fine the waves are resolved.'
              : `${fmt(p.ecut / 13.6057, 3)} Ry. Norm-conserving pseudopotentials need more than PAW.`),
        ),
      ),
      numField(
        'Smearing (eV)',
        p.smearing,
        v => changed('smearing', v),
        { min: 0.001, step: 0.01 },
        ang(why.smearing),
      ),
    );
    const flags = h(
      'div.gap',
      (['scf', 'bands'].includes(d.goal) || (d.goal === 'wannier' && inQE(p))) &&
        check(
          'Spin-orbit coupling',
          p.soc,
          v => {
            changed('soc', v);
            this.drawSettings();
          },
          ang(why.soc || 'Matters for elements from about silver onwards.'),
        ),
      goal(d.goal).group !== 'advanced' &&
        check(
          'Magnetic (spin-polarised)',
          p.spin,
          v => changed('spin', v),
          ang(why.spin || 'For open shells: Cr, Mn, Fe, Co, Ni, rare earths, radicals. Doubles the time.'),
        ),
      d.goal === 'relax' &&
        check(
          'Also relax the cell',
          p.relax_cell,
          v => changed('relax_cell', v),
          'On when the lattice constants are guessed or computed; off when they are measured.',
        ),
    );
    clear(
      this.settingStep,
      stepBox(
        'Settings',
        'Suggested for this material and question. Change anything.',
        main,
        flags,
        f.needs_U && this.hubbardFields(p, changed),
        GOAL_OPTIONS[d.goal] && this.optionFields(p),
        more('Expert settings', 'convergence limits, cores, extra files', () =>
          this.expertFields(p, changed),
        ),
      ),
    );
  }

  hubbardFields(p, changed) {
    const els = this.d.material.info.elements;
    return h(
      'div',
      h('h3', 'Hubbard U (eV)'),
      h(
        'div.fields',
        els
          .filter(e => S.boot.hubbard.L[e])
          .map(e =>
            numField(
              `${e}, ${S.boot.hubbard.L[e]} shell`,
              (p.U || {})[e],
              v => {
                const U = { ...p.U };
                if (v == null) delete U[e];
                else U[e] = v;
                changed('U', U);
              },
              { min: 0, step: 0.5 },
              'Common value: ' + S.boot.hubbard.U[e] + ' eV',
            ),
          ),
      ),
    );
  }

  optionFields(p) {
    const d = this.d;
    const rules = APPLIES[d.goal] || {};
    const fine = new Set(FINE[d.goal] || []);
    const L = GOAL_OPTIONS[d.goal].filter(([key]) => !rules[key] || rules[key](p, d.material));
    if (!L.length) return null;
    const common = L.filter(([key]) => !fine.has(key));
    const rest = L.filter(([key]) => fine.has(key));
    return h(
      'div.gap',
      h('h3', goal(d.goal).name),
      common.length > 0 && this.optionGroup(p, common),
      rest.length > 0 &&
        h(
          'div.stack',
          more('More options', '', () => this.optionGroup(p, rest)),
        ),
    );
  }

  optionGroup(p, list) {
    const o = p.options;
    const put = (k, v) => {
      o[k] = v;
      this.preview();
    };
    const fields = [];
    const choices = [];
    const checks = [];
    for (const option of list) {
      const [key, label, standard, hint, kind, picks] = option;
      const value = o[key] ?? standard;
      const set = v => put(key, v);
      if (kind === 'check') checks.push(check(label, value, set, hint));
      else if (kind === 'choice') choices.push(this.optionChoice(label, value, picks, set));
      else if (kind === 'pick') choices.push(this.optionPick(p, option, value, set));
      else if (kind === 'sci') fields.push(sciField(label, value, set, hint));
      else if (kind === 'text' || kind === 'list') {
        const read = x =>
          kind === 'text' || !x.trim()
            ? x.trim()
            : x
                .trim()
                .split(/[\s,x×]+/)
                .map(Number);
        const shown = Array.isArray(value) ? value.join(' ') : value;
        fields.push(
          field(label, h('input', { value: shown, oninput: e => set(read(e.target.value)) }), hint),
        );
      } else fields.push(numField(label, value, set, {}, hint));
    }
    return h('div.gap', choices, fields.length > 0 && h('div.fields', fields), checks);
  }

  /* one of a few */
  optionChoice(label, value, picks, set) {
    const why = h('span.hint', picks.find(q => q[0] === value)[2]);
    return h(
      'div.f',
      h('span', label),
      seg(
        picks.map(q => [q[0], q[1]]),
        value,
        v => {
          why.textContent = picks.find(q => q[0] === v)[2];
          set(v);
        },
        label,
      ),
      why,
    );
  }

  /* any of a few; other options can depend on them */
  optionPick(p, [, label, , hint, , picks], value, set) {
    const on = new Set(value);
    const flip = (id, v) => {
      if (v) on.add(id);
      else on.delete(id);
      set(picks.map(q => q[0]).filter(q => on.has(q)));
      this.drawSettings();
    };
    return h(
      'div.gap',
      h('div', h('b', label), h('p.muted.small', hint)),
      picks
        .filter(q => KERNEL_APPLIES(q[0], p, this.d.material))
        .map(([id, name, why]) => check(name, on.has(id), v => flip(id, v), why)),
    );
  }

  expertFields(p, changed) {
    const d = this.d;
    return h(
      'div.gap',
      h(
        'div.fields',
        sciField(
          'Convergence limit',
          p.conv,
          v => changed('conv', v),
          'Relative energy change at which the electron cycle stops.',
        ),
        numField(
          'Largest force left (eV/Å)',
          p.fmax,
          v => changed('fmax', v),
          { step: 0.005 },
          'For relaxations.',
        ),
        numField(
          'Processor cores',
          d.cores ?? S.boot.cores,
          v => {
            d.cores = v;
            this.preview();
          },
          { min: 1 },
          `This computer has ${S.boot.cores} free for Studio.`,
        ),
      ),
      check(
        'Keep wavefunctions and scratch files',
        !!p.options.keep_files,
        v => {
          p.options.keep_files = v;
          this.preview();
        },
        'They can take many gigabytes. Needed only to continue by hand.',
      ),
    );
  }

  /* ---- a set of calculations */
  async drawRecipe() {
    const d = this.d;
    const m = d.material;
    clear(this.settingStep);
    clear(
      this.methodStep,
      stepBox(
        'Method',
        'Each step gets the settings that suit it. Untick what you do not need.',
        this.qualityRow(),
        h('p.muted.small', 'Working…'),
      ),
    );
    const { steps } = await api('recipe', {
      recipe: d.recipe,
      structure: m.structure,
      quality: d.quality,
      gap: m.gap,
    });
    d.plan = steps.map(s => ({ ...s, on: !s.skip }));
    const row = s => {
      const p = s.params;
      return h(
        'div',
        { style: { padding: '9px 0', borderTop: '1px solid var(--line)' } },
        h(
          'label.c',
          h('input', {
            type: 'checkbox',
            checked: s.on,
            disabled: !!s.skip,
            onchange: e => {
              s.on = e.target.checked;
              this.review();
            },
          }),
          h(
            'span',
            h('b', s.label),
            h(
              'span.hint',
              s.skip
                ? ang(s.skip)
                : `${fn(p.functional).name}, ${p.ecut} eV, ${p.kpts.join(' × ')} k-points${p.soc ? ', spin-orbit' : ''}`,
            ),
          ),
        ),
      );
    };
    clear(
      this.methodStep,
      stepBox(
        'Method',
        'Each step gets the settings that suit it. Untick what you do not need.',
        this.qualityRow(),
        h('div', d.plan.map(row)),
        d.plan[0] &&
          d.plan[0].id === 'relax' &&
          h('p.muted.small', 'The relaxation runs first. All later steps then use the relaxed crystal.'),
      ),
    );
  }

  /* ---- right column: what will happen, problems, start */
  async review() {
    if (this.d.mode === 'recipe') return this.reviewRecipe();
    const d = this.d;
    const request = d.request();
    const token = (this.token = (this.token || 0) + 1);
    let v;
    try {
      v = await api('preview', request);
    } catch (e) {
      v = { problems: [{ level: 'error', text: e.message }], files: {}, steps: [] };
    }
    if (token !== this.token) return undefined;
    const e = v.estimate;
    const blocked = v.problems.some(x => x.level === 'error');
    const engineInfo = engine(d.params.engine);
    const ready = (S.boot.status[d.params.engine] || {}).ok && engineInfo.runs;
    const start = (startNow, label, cls) =>
      h(
        'button' + cls,
        {
          disabled: blocked || (startNow && !ready),
          onclick: guard(async () => {
            const { id } = await api('launch', {
              ...d.request(),
              start: startNow,
              files: d.files || undefined,
            });
            S.mem.draft = null;
            go('run/' + id);
          }),
        },
        label,
      );
    return clear(
      this.side,
      h('h2', 'Review'),
      field('Name', h('input', { value: request.name, oninput: x => (d.name = x.target.value) })),
      kv([
        ['Method', `${fn(d.params.functional).name} with ${engineInfo.name}`],
        ['Time', e && `${dur(e.low)} to ${dur(e.high)}`],
        ['Memory', e && (e.memory_GB < 0.1 ? 'under 0.1 GB' : `about ${fmt(e.memory_GB, 2)} GB`)],
        ['Different k-points', e && e.k_points],
        ['Plane waves', e && Math.round(e.plane_waves).toLocaleString('en')],
        ['Bands', e && e.bands],
      ]),
      e &&
        h(
          'p.muted.tiny',
          'Rough estimate from the size of the problem. Once the run has started, its page shows the measured remaining time.',
        ),
      v.problems.map(x => h('div.msg.' + (x.level === 'error' ? 'bad' : 'warn'), ang(x.text))),
      h('div.row', start(true, 'Start', '.primary'), start(false, 'Save as draft', '')),
      !ready &&
        !blocked &&
        h(
          'p.muted.small',
          engineInfo.runs
            ? `${engineInfo.name} was not found on this computer. Save a draft and download it for another machine, or set its location in `
            : `${engineInfo.name} needs a licence, so Studio writes its input files but does not start it. Save a draft and download it. Locations are in `,
          link('#/settings', 'Settings'),
          '.',
        ),
      Object.keys(v.files).length > 0 &&
        h(
          'button.sm',
          { onclick: () => this.editFiles(v) },
          d.files ? 'Input files (edited)' : 'View or edit the input files',
        ),
    );
  }

  reviewRecipe() {
    const d = this.d;
    const on = d.plan.filter(s => s.on);
    const recipe = S.boot.recipes.find(x => x.id === d.recipe);
    return clear(
      this.side,
      h('h2', 'Review'),
      h('p', `${on.length} ${on.length === 1 ? 'calculation' : 'calculations'} for ${d.material.name}.`),
      h(
        'p.muted.small',
        'They wait in a queue and run one after the other. When they are done, one property sheet collects every number.',
      ),
      h(
        'button.primary',
        {
          disabled: !on.length,
          onclick: guard(async () => {
            const m = d.material;
            const { group } = await api('launch_recipe', {
              recipe: d.recipe,
              steps: on.map(s => s.id),
              structure: m.structure,
              quality: d.quality,
              gap: m.gap,
              gap_exp: m.gap,
              name: m.name,
              material_id: m.id,
            });
            S.mem.draft = null;
            go('sheet/' + encodeURIComponent(group));
          }),
        },
        `Start "${recipe.name}"`,
      ),
    );
  }

  editFiles(v) {
    const d = this.d;
    const files = { ...v.files, ...(d.files || {}) };
    const names = Object.keys(files);
    const area = h('textarea.mono', {
      rows: 26,
      spellcheck: 'false',
      wrap: 'off',
      style: { fontSize: '.8rem' },
    });
    let current = names[0];
    const open = n => {
      current = n;
      area.value = files[n];
    };
    area.addEventListener('input', () => (files[current] = area.value));
    open(current);
    const box = dialog(
      'Input files',
      h(
        'div.gap',
        h(
          'p.muted.small',
          'This is exactly what will run. You can edit it. If you change a setting on the page afterwards, the files are written again.',
        ),
        names.length > 1 &&
          (names.length < 7 ? seg(names, current, open, 'File') : select(names, current, open)),
        area,
        h(
          'div.row',
          h(
            'button.primary',
            {
              onclick: () => {
                d.files = files;
                box.close();
                this.review();
              },
            },
            'Use these files',
          ),
          h('button', { onclick: () => copy(area.value) }, 'Copy'),
          h('button', { onclick: () => save(current, area.value) }, 'Download'),
          h(
            'button.quiet',
            {
              onclick: () => {
                d.files = null;
                box.close();
                this.review();
              },
            },
            'Discard changes',
          ),
        ),
        v.script && more('Shell script', 'how to run it on another machine', h('div.code', v.script)),
      ),
      true,
    );
  }
}

/* ---- functionals, also used on the Methods page */
const libxcCount = () => (S.libxc ? S.libxc.length : 700);

function functionalPick(f, fit, pressed, on) {
  const tag = fit && FIT[fit.fit];
  return h(
    'button.pick',
    {
      type: 'button',
      'aria-pressed': String(pressed),
      'aria-disabled': String(!!fit && fit.fit === 'no'),
      onclick: on,
    },
    h('div.row.between', h('b', f.name), tag && h('span.tag.' + fit.fit, tag)),
    h('small', ang(f.short)),
  );
}

function functionalFacts(f) {
  const test = S.boot.tests[f.id] || {};
  const ran = Object.entries(test).filter(([, t]) => t.ok);
  const gaps = Object.entries(S.boot.accuracy).filter(([, a]) => a[f.id] != null);
  return h(
    'div.gap',
    h('p', h('b', f.name + '. '), ang(f.short)),
    h(
      'div.grid.fit',
      h(
        'div',
        h('h4', 'Use it for'),
        h(
          'ul',
          { style: { margin: '4px 0', paddingLeft: '18px' } },
          f.use.map(t => h('li', t)),
        ),
      ),
      h(
        'div',
        h('h4', 'Avoid it for'),
        h(
          'ul',
          { style: { margin: '4px 0', paddingLeft: '18px' } },
          f.avoid.map(t => h('li', t)),
        ),
      ),
    ),
    kv([
      ['Band gaps', f.gap],
      ['Lattice constants', f.lattice],
      ['Time', COST[f.cost]],
      ['Reference', doi(f.ref)],
      [
        'Tested on Si',
        ran.length ? ran.map(([e, t]) => `${engine(e).name}: gap ${fmt(t.gap, 3)} eV`).join('; ') : null,
      ],
    ]),
    gaps.length > 0 &&
      more('Gaps computed in this project', `${gaps.length} crystals, against experiment`, () =>
        table(
          ['Crystal', `${f.name} (eV)`, 'Measured (eV)', 'Difference'],
          gaps.map(([m, a]) => [
            m.replace('_', ' '),
            a[f.id].toFixed(2),
            a.expt.toFixed(2),
            (a[f.id] - a.expt >= 0 ? '+' : '−') + Math.abs(a[f.id] - a.expt).toFixed(2),
          ]),
          { num: [1, 2, 3] },
        ),
      ),
  );
}

/* all functionals by family, with a filter */
function functionalList(all, fits, current, choose) {
  const out = h('div.stack');
  const draw = q => {
    const groups = {};
    for (const f of all) {
      const text = `${f.name} ${f.short} ${f.group} ${f.year || ''}`.toLowerCase();
      if (!q || text.includes(q.toLowerCase())) (groups[f.group] = groups[f.group] || []).push(f);
    }
    clear(
      out,
      Object.entries(groups).map(([g, L], i) =>
        more(
          g,
          L.map(f => f.name).join(', '),
          () =>
            h(
              'div.picks',
              L.map(f => functionalPick(f, fits && fits[f.id], f.id === current, () => choose(f))),
            ),
          !!q || (current ? L.some(f => f.id === current) : i === 0),
        ),
      ),
      more(
        'Expert',
        'any functional of the libxc library',
        () =>
          h(
            'div.picks',
            functionalPick(S.boot.custom, null, current === 'libxc', () => choose(S.boot.custom)),
          ),
        current === 'libxc',
      ),
    );
  };
  draw('');
  return h(
    'div.gap',
    h('input', {
      type: 'search',
      placeholder: 'Filter, for example: van der Waals, hybrid, 2020',
      oninput: e => draw(e.target.value),
    }),
    out,
  );
}

/* choose one XC, or one X and one C, from the full libxc list */
function libxcPicker(chosen, changed) {
  const out = h('div');
  const list = h('div');
  const show_ = () =>
    clear(
      list,
      chosen.length
        ? chosen.map(n =>
            h(
              'button.chip',
              {
                type: 'button',
                'aria-pressed': 'true',
                title: 'Remove',
                onclick: () => {
                  chosen.splice(chosen.indexOf(n), 1);
                  show_();
                  changed();
                },
              },
              n,
              ' ×',
            ),
          )
        : h('span.muted.small', 'Nothing chosen yet.'),
    );
  const draw = later(q => {
    const hits = S.libxc
      .filter(x => x.usable && (!q || `${x.name} ${x.text || ''}`.toLowerCase().includes(q.toLowerCase())))
      .slice(0, 40);
    clear(
      out,
      table(
        ['Name', 'Family', 'Part', 'Description', ''],
        hits.map(x => [
          h('code', x.name),
          x.family,
          { X: 'exchange', C: 'correlation', XC: 'both', K: 'kinetic' }[x.kind] || x.kind,
          x.text || '',
          h(
            'button.sm',
            {
              type: 'button',
              onclick: () => {
                const same = chosen.findIndex(
                  n => n.includes('_XC_') || x.kind === 'XC' || n.includes(`_${x.kind}_`),
                );
                if (x.kind === 'XC') chosen.length = 0;
                else if (same >= 0) chosen.splice(same, 1);
                chosen.push(x.name);
                show_();
                changed();
              },
            },
            'Use',
          ),
        ]),
        { scroll: true },
      ),
    );
  }, 120);
  const box = h(
    'div.gap',
    h(
      'p',
      h('b', 'Any libxc functional. '),
      'Choose one combined functional, or one exchange and one correlation part.',
    ),
    h('div.row', list),
    h('input', {
      type: 'search',
      placeholder: 'Search 700 functionals by name, author or year',
      oninput: e => draw(e.target.value),
    }),
    out,
  );
  show_();
  into(
    out,
    async () => {
      if (!S.libxc) S.libxc = (await api('libxc')).items;
      draw('');
      return null;
    },
    'Loading the list…',
  );
  return box;
}
