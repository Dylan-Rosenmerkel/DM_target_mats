/* The settings of a calculation, with what Studio suggests and why. */
import { api, later } from './api.js';
import { whereToRun } from './clusters.js';
import { copy, dialog, errorBox, guard, save, toast } from './dialogs.js';
import { add, clear, h } from './dom.js';
import { Draft, formulaOr, phrase, recipe, settingsOf, stepper } from './draft.js';
import { check, field, numField, sciField, seg, select } from './fields.js';
import {
  FIT,
  FIT_ORDER,
  functionalFacts,
  functionalList,
  functionalPick,
  libxcPicker,
} from './functionals.js';
import {
  APPLIES,
  CORES,
  FINE,
  GOAL_OPTIONS,
  GRIDS,
  KERNEL_APPLIES,
  optionsOf,
  otherGrid,
} from './options.js';
import { getPseudos, pickMany } from './picker.js';
import { head, kv, link, more, nearlySymmetric, table } from './pieces.js';
import { go, show } from './route.js';
import { allRuns, engine, fn, goal, keep, S, xcName } from './state.js';
import { ang, ATOMS, dur, fmt, sentence, sentenceCase } from './text.js';

/* One line of the page: what is chosen now and why. Opens to change it; the choices are built when it is opened. */
class Choice {
  constructor(name, build, open) {
    this.build = build;
    this.now = h('div.now');
    this.hand = h('span.hand', 'Change');
    this.body = h('div.body.gap');
    this.el = h('details.choice', { open }, h('summary', h('h2', name), this.now, this.hand), this.body);
    this.el.addEventListener('toggle', () => this.draw());
  }

  /* what is chosen: a title, a reason, optionally a picture before and a remark after */
  say(title, why, { picture, note } = {}) {
    this.ready = true;
    this.el.classList.toggle('pictured', !!picture);
    clear(this.now, picture, h('div', h('b', title), note && [' ', note], why && h('p', ang(why))));
  }

  /* the same, and build the choices again */
  show(...now) {
    this.say(...now);
    this.draw();
  }

  draw() {
    this.hand.textContent = this.el.open ? 'Done' : 'Change';
    clear(this.body, this.el.open && (this.ready ? this.build() : h('p.muted.small.wait', 'Working…')));
  }

  close() {
    this.el.open = false;
  }

  /* closed, and not to be built before the next say() */
  wait() {
    this.ready = false;
    this.close();
  }
}

/* what a functional gets wrong in the quantity that is asked for */
const GEOMETRY = ['relax', 'eos', 'elastic', 'phonons', 'heat', 'conduct', 'dfpt', 'tc', 'dynamics'];

const FIRM = 'On transition metals: guests held about 0.4 eV too firmly.';

const FAIR = 'On transition metals: energies of guests right to about 0.2 eV.';

/* questions about differences of energies: band gaps say nothing about them */
const ENERGIES = {
  stability: { PBE: 'Against the elements: compounds 0.1 to 0.3 eV per atom too weakly bound.' },
  adsorb: { PBE: FIRM, 'PBE+D3': FIRM, RPBE: FAIR, 'BEEF-vdW': FAIR },
  facets: { PBE: 'Surface energies of metals: about a quarter too low.' },
  barrier: {},
  magnetic: {},
};

const weakness = (f, g) =>
  f.id === 'libxc' || f.own
    ? ''
    : ENERGIES[g]
      ? ENERGIES[g][f.id]
      : GEOMETRY.includes(g)
        ? f.lattice && `Lattice constants: ${f.lattice}.`
        : f.gap && f.gap !== '-' && `Band gaps: ${f.gap}.`;

export class CalcPage {
  constructor(box, draft) {
    this.box = box;
    this.d = draft;
    this.title = h('div');
    this.remarks = h('div.remarks');
    this.bar = h('div.startbar');
    this.side = h('div.gap');
    const soon = later(() => {
      this.review();
      this.drawAccuracy();
    }, 350);
    /* after a change of any setting; files edited by hand do not know about it and are written again */
    this.preview = () => {
      if (this.d.files) toast('The input files are written again. Your own changes in them are gone.');
      this.d.files = null;
      soon();
    };
  }

  async start() {
    this.accuracy = h('div');
    this.grid = new Choice('Grid', () => this.gridBody());
    this.functional = new Choice('Functional', () => this.functionalBody());
    this.program = new Choice('Program', () => this.programBody());
    this.settings = new Choice('Settings', () => this.settingsBody());
    this.method = new Choice('Method', () => [this.functional.el, this.program.el, this.settings.el]);
    this.method.el.classList.add('outer');
    this.plan = new Choice('Steps', () => this.planBody());
    this.options = new Choice('Options', () => this.optionFields(this.d.params));
    this.options.el.hidden = true;
    add(this.box, [
      stepper('settings'),
      this.title,
      h(
        'div.grid.side.deal',
        h(
          'div',
          this.remarks,
          h('div.choices', this.accuracy, this.method.el, this.options.el, this.grid.el, this.plan.el),
        ),
        h('div.start_.stick', this.bar, this.side),
      ),
    ]);
    await this.update();
  }

  /* new question or accuracy: ask for advice, then bring every line up to date. anew: the options go back to the suggested ones too */
  async update(anew) {
    const d = this.d;
    const single = d.mode === 'single';
    d.files = null;
    this.token = (this.token || 0) + 1; // answers to earlier settings are no longer wanted
    this.method.el.hidden = this.grid.el.hidden = !single;
    this.plan.el.hidden = single;
    if (!single) this.options.el.hidden = true;
    if (!single) d.also = [];
    this.drawTitle();
    this.drawRemarks();
    if (single) {
      if (!(await d.advise(anew))) return;
      this.drawChosen();
    } else await this.makePlan();
    this.drawAccuracy();
    this.review();
  }

  /* the lines that depend on the parameters */
  drawChosen() {
    this.drawOptions();
    this.drawFunctional();
    this.drawProgram();
    this.drawGrid();
    this.drawSettings();
  }

  /* the closed line above functional, program and settings: what they are, and the one thing to know about the result */
  drawMethod() {
    const d = this.d;
    const p = d.params;
    const mine = Object.keys(d.touched).some(k => !['kpts', 'ecut'].includes(k));
    this.method[this.method.ready ? 'say' : 'show'](
      `${xcName(p)} in ${p.engine === 'builtin' ? 'the built-in engine' : engine(p.engine).name}`,
      weakness(fn(p.functional), d.goal),
      { note: h('span.tag' + (mine ? '' : '.ok'), mine ? 'Changed by you' : 'Suggested') },
    );
  }

  changed() {
    this.drawChosen();
    this.preview();
  }

  drawTitle() {
    const d = this.d;
    const m = d.material;
    if (d.mode === 'recipe') {
      const x = recipe(d.recipe);
      clear(this.title, head([formulaOr(m.name), ': ', sentence(x.name)], x.what));
      return;
    }
    const g = goal(d.goal);
    const { also } = d;
    const several = () =>
      pickMany('More materials for the same calculation', also, L => {
        d.also = L.filter(x => x.id !== m.id);
        this.drawTitle();
        this.drawAccuracy();
        this.review();
      });
    clear(
      this.title,
      head(
        also.length ? `${g.name} of ${also.length + 1} materials` : phrase(g, m),
        also.length ? [m, ...also].map(x => x.name).join(', ') : g.what,
        !d.build &&
          !S.snapshot &&
          h(
            'button',
            { type: 'button', onclick: several },
            also.length ? 'Change the materials' : 'Add materials',
          ),
      ),
    );
  }

  /* what to know about the crystal before anything is computed */
  drawRemarks() {
    const d = this.d;
    const m = d.material;
    const { build } = d;
    const from = goal(d.goal).earlier && d.base && allRuns().find(j => j.id === d.base);
    /* the same question for the same crystal in another cell */
    const changed = op =>
      guard(async () => {
        const s = await api('structure', { structure: m.structure, ops: [{ op }] });
        const { structure, info, view, character } = s;
        S.mem.structure = { ...m, link: null, structure, info, view, character };
        const { goal: g, mode, recipe: r } = d;
        S.mem.draft = Object.assign(new Draft(S.mem.structure), { mode, goal: g, recipe: r, asked: true });
        history.replaceState(null, '', '#/new/settings'); // the old address names the material as it was
        return show();
      });
    clear(
      this.remarks,
      from && h('p.muted', `Starts from the finished run "${from.name}".`),
      d.note && h('p.muted', d.note),
      m.info.reducible > 1 &&
        !build &&
        h(
          'div.msg',
          'The same crystal can be described with fewer atoms, which is faster. ',
          h('button.sm', { onclick: changed('primitive') }, `Use ${ATOMS(m.info.natoms_primitive)}`),
        ),
      !build && nearlySymmetric(m.info, changed('symmetrise')),
      m.info.warnings.map(w => h('div.msg.warn', ang(w))),
    );
  }

  /* ---- accuracy: always open, because it decides between seconds and hours */
  async drawAccuracy() {
    const d = this.d;
    const time = {};
    const tile = ([k, v]) =>
      h(
        'button.pick',
        {
          type: 'button',
          'aria-pressed': String(d.quality === k),
          onclick: guard(async () => {
            d.quality = k;
            keep.set('quality', k);
            for (const key of ['ecut', 'kpts', 'conv', 'fmax']) delete d.touched[key];
            await this.update();
          }),
        },
        h('b', v.name),
        d.mode === 'single' && !d.also.length && (time[k] = h('span.time', '\u00a0')),
      );
    const row = h(
      'div.choice.plain',
      h(
        'div.line',
        h('h2', 'Accuracy'),
        h(
          'div.picks.three',
          { role: 'group', 'aria-label': 'Accuracy' },
          Object.entries(S.boot.quality).map(tile),
          h('p.muted', S.boot.quality[d.quality].note),
        ),
      ),
    );
    clear(this.accuracy, row);
    if (d.mode !== 'single' || !d.params || d.also.length) return;
    const { structure, goal: asked, params, extra, cores } = d.request();
    const { times } = await api('times', {
      structure,
      goal: asked,
      extra,
      cores,
      options: params.options,
      fixed: d.fixed(),
      gap: d.material.gap,
      computed: d.material.computed,
      unpaired: d.material.unpaired,
    });
    for (const [k, t] of Object.entries(times)) if (time[k]) time[k].textContent = `about ${dur(t)}`;
  }

  /* ---- functional */
  drawFunctional(typing) {
    const d = this.d;
    const f = fn(d.params.functional);
    const fit = d.advice.functionals[f.id] || {};
    const text = [fit.why || f.short, weakness(f, d.goal)].filter(Boolean).join(' ');
    this.functional[typing ? 'say' : 'show'](xcName(d.params), text, {
      note: FIT[fit.fit] && h('span.tag.' + fit.fit, FIT[fit.fit]),
    });
    this.drawMethod();
  }

  functionalBody() {
    const d = this.d;
    const fits = d.advice.functionals;
    const fit = f => (fits[f.id] || {}).fit || 'ok';
    const all = [...S.boot.functionals].sort((a, b) => FIT_ORDER[fit(a)] - FIT_ORDER[fit(b)]);
    const short = all.filter(f => ['best', 'good'].includes(fit(f))).slice(0, 6);
    const current = fn(d.params.functional);
    if (!short.some(f => f.id === current.id)) short.push(current);
    const choose = f => {
      d.set('functional', f.id);
      for (const kept of [d.params, d.touched]) delete kept.own; // the definition that a repeated run brought along
      if (!f.needs_U) d.set('U', {});
      else if (!Object.keys(d.params.U || {}).length) d.set('U', this.defaultU());
      if (f.id === 'libxc') d.params.xc = d.xc;
      if (!this.runsWith(f, d.params.engine)) {
        const e = S.boot.engines.find(x => this.runsWith(f, x.id) && x.goals.includes(d.goal));
        if (e) d.set('engine', e.id);
      }
      d.suitProgram();
      this.changed();
    };
    return [
      h(
        'p.muted',
        'The recipe for how electrons avoid each other. It decides what the result can be trusted for.',
      ),
      h(
        'div.picks',
        short.map(f => functionalPick(f, fits[f.id], f.id === current.id, () => choose(f))),
      ),
      this.functionalDetail(current),
      h(
        'div.stack',
        more(
          'All functionals',
          `${S.boot.functionals.length} selected ones, or your own choice from ${S.boot.libxc_usable} in libxc`,
          () => functionalList(all, fits, current.id, choose),
        ),
      ),
    ];
  }

  /* ---- program */
  drawProgram() {
    const d = this.d;
    const e = engine(d.params.engine);
    const why = d.advice.reasons.find(x => x.key === 'engine');
    const ready = (S.boot.status[e.id] || {}).ok;
    this.program.show(
      e.name,
      why && !d.touched.engine
        ? why.text.replace(/^[^:]*: /, '').replace(/^./, c => c.toUpperCase())
        : e.short,
      {
        note: ready ? null : h('span.tag.warn', 'Not installed here'),
      },
    );
  }

  programBody() {
    const current = fn(this.d.params.functional);
    return h(
      'div.picks',
      S.boot.engines.map(e => this.enginePick(e, current)),
    );
  }

  /* whether a program can use a functional for the question at hand; why it cannot is in this.refusal() */
  runsWith(f, engineId) {
    return !!f[engineId] && !this.refusal(f, engineId);
  }

  refusal(f, engineId) {
    return ((this.d.advice.functionals[f.id] || {}).engines || {})[engineId];
  }

  enginePick(e, f) {
    const d = this.d;
    const status = S.boot.status[e.id] || {};
    const can = this.runsWith(f, e.id) && e.goals.includes(d.goal);
    const state = !can
      ? h('span.tag', f[e.id] ? 'Not for this question' : `No ${f.name}`)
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
          if (!can) return toast(this.refusal(f, e.id) || `${e.name} cannot do this combination in Studio.`);
          d.set('engine', e.id);
          delete d.touched.ecut;
          d.suitProgram();
          this.program.close();
          return this.changed();
        },
      },
      h('div.row.between', h('b', e.name), state),
      h('small', ang(e.short)),
    );
  }

  functionalDetail(f) {
    const d = this.d;
    const parts = [functionalFacts(f, true)];
    if (f.id === 'libxc')
      parts.unshift(
        libxcPicker(d.xc, () => {
          d.params.xc = d.xc;
          const { only } = S.libxc.find(x => x.only && d.xc.includes(x.id)) || {};
          if (
            only &&
            d.params.engine !== only &&
            S.boot.engines.find(e => e.id === only).goals.includes(d.goal)
          ) {
            d.set('engine', only);
            toast('Exact exchange from libxc needs the built-in engine. The program was changed to it.');
            this.drawProgram();
          }
          d.suitProgram();
          this.drawGrid();
          this.drawFunctional(true);
          this.preview();
        }),
      );
    return h('div.note', parts);
  }

  defaultU() {
    const { U, known } = S.boot.hubbard;
    const all = this.d.material.info.elements.filter(e => U[e]);
    const usual = all.filter(e => known.includes(e));
    const els = usual.length ? usual : all;
    return Object.fromEntries(els.map(e => [e, U[e]]));
  }

  /* ---- grid: how finely momentum and space are sampled */
  drawGrid(typing) {
    const d = this.d;
    const p = d.params;
    const mine = ['kpts', 'ecut'].some(k => k in d.touched);
    this.grid[typing ? 'say' : 'show'](
      `${p.kpts.join(' × ')} k-points, cutoff ${fmt(p.ecut, 5)} eV`,
      d.also.length
        ? 'For this material. The others get grids that fit their cells.'
        : mine
          ? 'Changed by you.'
          : 'Suggested for this material, this question and this accuracy.',
    );
    this.drawMethod();
  }

  gridBody() {
    const d = this.d;
    const p = d.params;
    const { lengths, flat, one } = d.advice.grid;
    const why = Object.fromEntries(d.advice.reasons.map(x => [x.key, x.text]));
    const distance = h('span.muted');
    const changed = (key, value) => {
      d.set(key, value);
      this.preview();
      this.drawGrid(true);
      tell();
    };
    const widest = () => Math.max(...lengths.map((b, i) => (flat.includes(i) ? 0 : b / p.kpts[i])));
    const tell = () => {
      distance.textContent = p.kpts.every(n => n > 0)
        ? `At most ${fmt(widest(), 2)} per Å between points.`
        : 'Each direction needs at least one point.';
    };
    const boxes = [0, 1, 2].map(i =>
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
    const step = factor => () => {
      const all = otherGrid(d.advice.grid, p.kpts, factor);
      all.forEach((n, i) => (boxes[i].value = n));
      changed('kpts', all);
    };
    const own = optionsOf(d.goal).filter(([key]) => (GRIDS[d.goal] || []).includes(key));
    const reset = guard(async () => {
      delete d.touched.kpts;
      delete d.touched.ecut;
      await this.update(true);
    });
    tell();
    return [
      h(
        'div.fields',
        field(
          'k-points along each direction',
          h('div.tri', boxes),
          ang((d.ownGrid() || { text: why.kpts }).text),
        ),
        numField(
          'Plane-wave cutoff (eV)',
          p.ecut,
          v => changed('ecut', v),
          { min: 100, step: 50 },
          ang(
            d.cutoff().text ||
              (p.engine === 'gpaw'
                ? 'A higher cutoff also makes the grid in space finer.'
                : `${fmt(p.ecut / 13.6057, 3)} Ry. Norm-conserving pseudopotentials need more than PAW.`),
          ),
        ),
      ),
      !one &&
        h(
          'div.row',
          h('button.sm', { type: 'button', onclick: step(1.25) }, 'Coarser'),
          h('button.sm', { type: 'button', onclick: step(0.8) }, 'Finer'),
          distance,
        ),
      own.length > 0 && this.optionGroup(p, own),
      h(
        'div.row',
        h('button.sm', { type: 'button', onclick: reset }, 'Back to the suggested grid'),
        d.goal !== 'converge' &&
          !d.build &&
          h(
            'button.sm',
            {
              type: 'button',
              title: 'Repeats the calculation with finer and finer grids until the answer stops moving',
              onclick: () => {
                S.mem.draft = d.ask('single', 'goal', 'converge');
                go(settingsOf(S.mem.draft));
              },
            },
            'Test which grid is enough',
          ),
      ),
    ];
  }

  /* typing: the fields must stay as they are while one of them has the cursor */
  drawSettings(typing) {
    const d = this.d;
    const p = d.params;
    const extra = [
      p.soc && 'spin-orbit coupling',
      p.spin && 'magnetic',
      p.relax_cell && d.goal === 'relax' && 'cell relaxed too',
    ].filter(Boolean);
    const mine = Object.keys(d.touched).filter(k => !['functional', 'engine', 'kpts', 'ecut'].includes(k));
    this.settings[typing ? 'say' : 'show'](
      [`Smearing ${fmt(p.smearing, 3)} eV`, ...extra].join(', '),
      mine.length ? 'Changed by you.' : 'Suggested for this material, this question and this accuracy.',
    );
    this.drawMethod();
  }

  settingsBody() {
    const d = this.d;
    const p = d.params;
    const why = Object.fromEntries(d.advice.reasons.map(x => [x.key, x.text]));
    const changed = (k, v) => {
      d.set(k, v);
      this.preview();
      this.drawSettings(true);
    };
    const f = fn(p.functional);
    const blind = (engine(p.engine).spinless || []).includes(d.goal);
    const main = h(
      'div.fields',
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
      d.canCouple() &&
        field(
          'Spin-orbit coupling',
          seg(
            [['off', 'Without'], ['on', 'With'], ...(d.canPair() ? [['both', 'Both, to compare']] : [])],
            d.pair && d.canPair() ? 'both' : p.soc ? 'on' : 'off',
            v => {
              d.pair = v === 'both';
              changed('soc', v !== 'off');
              this.drawSettings();
            },
            'Spin-orbit coupling',
          ),
          ang(
            (why.soc || 'Matters for elements from about silver onwards.') +
              (d.canPair()
                ? ' "Both" starts two runs with otherwise equal settings.'
                : ' With it, one run shows the bands both ways.'),
          ),
        ),
      /* a program that cannot do it shows the switch only to turn it off again */
      !goal(d.goal).spinless &&
        (p.spin || !blind) &&
        check(
          'Magnetic (spin-polarised)',
          p.spin,
          v => changed('spin', v),
          blind
            ? 'For this question the program treats both spin directions alike. Switch this off, or choose another one.'
            : ang(
                why.spin || 'For open shells: Cr, Mn, Fe, Co, Ni, rare earths, radicals. Doubles the time.',
              ),
        ),
      d.goal === 'relax' &&
        check(
          'Also relax the cell',
          p.relax_cell,
          v => changed('relax_cell', v),
          'On when the lattice constants are guessed or computed; off when they are measured.',
        ),
    );
    const reset = guard(async () => {
      d.touched = Object.fromEntries(
        ['functional', 'engine', 'kpts', 'ecut'].filter(k => k in d.touched).map(k => [k, d.touched[k]]),
      );
      await this.update(true);
    });
    return [
      main,
      flags,
      f.needs_U && this.hubbardFields(p, changed),
      h(
        'div.stack',
        more('Expert settings', 'convergence limits, cores, extra files', () =>
          this.expertFields(p, changed),
        ),
      ),
      h('div', h('button.sm', { onclick: reset }, 'Back to the suggested settings')),
    ];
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
              `${S.boot.hubbard.known.includes(e) ? 'Common value' : 'A value to start from'}: ${S.boot.hubbard.U[e]} eV`,
            ),
          ),
      ),
    );
  }

  /* the options of this question that these settings allow: the common ones, and those for a closer look */
  optionLists(p) {
    const { goal: id, material, build } = this.d;
    const rules = APPLIES[id] || {};
    const fine = new Set(FINE[id] || []);
    const grids = GRIDS[id] || [];
    const list = optionsOf(id).filter(
      ([key]) => !grids.includes(key) && (!rules[key] || rules[key](p, material, build)),
    );
    return { common: list.filter(([key]) => !fine.has(key)), rest: list.filter(([key]) => fine.has(key)) };
  }

  /* the closed line: what is switched on or changed, the numbers taken otherwise, and what else there is to choose */
  optionWords(p) {
    const { common, rest } = this.optionLists(p);
    const chosen = [];
    const numbers = [];
    const others = [];
    for (const [key, label, standard, , kind, picks] of [...common, ...rest]) {
      const value = p.options[key] ?? standard;
      const [, name, unit] = label.match(/^(.*?)(?: \(([^)]*)\))?$/);
      const full = v => `${name} ${v}${unit ? ' ' + unit : ''}`;
      const word = v => picks.find(q => String(q[0]) === String(v))?.[1]; // a menu returns text also for numbers
      const same = String(value) === String(standard);
      if (kind === 'check' && value) chosen.push(name);
      else if (kind === 'pick' && value.length) chosen.push(`${name}: ${value.map(word).join(', ')}`);
      else if (kind === 'check' || value === '' || (same && kind)) others.push(name);
      else if (same) numbers.push(full(value));
      else chosen.push(picks ? `${name}: ${sentence(word(value))}` : full(value));
    }
    const short = L => (L.length > 3 ? [...L.slice(0, 2), 'and more'] : L).map(sentence).join(', ');
    const more_ = others.filter(x => !x.startsWith('Or'));
    return [
      chosen.length ? sentenceCase(chosen.map(sentence).join(', ')) : 'As suggested',
      [
        numbers.length && `${sentenceCase(short(numbers))}.`,
        more_.length &&
          `${chosen.length || numbers.length ? 'Also to choose' : 'To choose'}: ${short(more_)}.`,
      ]
        .filter(Boolean)
        .join(' '),
    ];
  }

  /* an added calculation asks for things that nobody can suggest, so its options start open */
  drawOptions(typing) {
    const { goal: id, params } = this.d;
    const { common, rest } = this.optionLists(params);
    const some = common.length + rest.length > 0;
    const own = some && !GOAL_OPTIONS[id];
    if (this.optionsFor !== id) {
      this.options.el.open = own;
      this.compared = null;
    }
    this.optionsFor = id;
    this.options.el.hidden = !some;
    if (!some) return;
    const words = own ? ['What this calculation asks for'] : this.optionWords(params);
    this.options[typing ? 'say' : 'show'](...words);
  }

  optionFields(p) {
    const { common, rest } = this.optionLists(p);
    this.orders = ['magnetic', 'stability', 'facets'].includes(this.d.goal) && h('div.orders');
    this.showOrders(this.compared);
    return h(
      'div.gap',
      this.orders,
      common.length > 0 && this.optionGroup(p, common),
      rest.length > 0 &&
        (common.length > 0
          ? h(
              'div.stack',
              more('More options', '', () => this.optionGroup(p, rest)),
            )
          : this.optionGroup(p, rest)),
    );
  }

  /* what this run will compare: arrangements of moments, or crystals */
  showOrders(list) {
    this.compared = list;
    if (!this.orders || !list) return;
    clear(
      this.orders,
      list.map(o =>
        h(
          'div',
          h('b', o.name),
          h(
            'span.muted.small',
            `${o.note} ${o.atoms} atom${o.atoms > 1 ? 's' : ''}, k-points ${o.kpts.join(' × ')}`,
          ),
        ),
      ),
    );
  }

  optionGroup(p, list) {
    const o = p.options;
    const put = (k, v) => {
      o[k] = v;
      this.drawOptions(true);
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
      else if (kind === 'menu') fields.push(field(label, select(picks, value, set), hint));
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
    const reason = v => (picks.find(q => q[0] === v) || [])[2];
    const why = h('span.hint', reason(value));
    return h(
      'div.f',
      h('span', label),
      seg(
        picks.map(q => [q[0], q[1]]),
        value,
        v => {
          why.textContent = reason(v);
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
      this.drawOptions();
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
          `This computer has ${S.boot.cores} free for Studio. A cluster uses the number set in Settings.`,
        ),
      ),
      ['gpaw', 'qe', 'abinit'].includes(p.engine) &&
        check(
          'Smaller steps towards the answer',
          !!p.careful,
          v => changed('careful', v),
          'For a run that did not settle. The result is the same; it takes up to about twice as long.',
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
  async makePlan(again) {
    const d = this.d;
    const { structure, gap, unpaired } = d.material;
    const about = { structure, gap, unpaired, quality: d.quality, cores: d.coreCount() };
    const { steps } = await api('recipe', { ...about, recipe: d.recipe });
    const off = again ? d.plan.filter(s => !s.on).map(s => s.id) : [];
    d.plan = steps.map(s => ({ ...s, on: !s.skip && !off.includes(s.id) }));
    this.plan.el.open = true;
    this.drawPlan();
  }

  drawPlan() {
    const L = this.d.plan;
    const n = L.filter(s => s.on).length;
    this.plan.show(
      `${n} ${n === 1 ? 'calculation' : 'calculations'}`,
      L[0] && L[0].id === 'relax'
        ? 'Each gets the settings that suit it. The relaxation runs first, and all later steps use the relaxed crystal.'
        : 'Each gets the settings that suit it.',
    );
  }

  planBody() {
    const describe = ({ params: p }) =>
      `${fn(p.functional).name}, ${p.ecut} eV, ${p.kpts.join(' × ')} k-points${p.soc ? ', spin-orbit' : ''}`;
    return h(
      'div.gap',
      this.d.plan.map(s =>
        h(
          'label.c.timed',
          h('input', {
            type: 'checkbox',
            checked: s.on,
            disabled: !!s.skip,
            onchange: e => {
              s.on = e.target.checked;
              this.drawPlan();
              this.review();
            },
          }),
          h('span', h('b', s.label), h('span.hint', s.skip ? ang(s.skip) : describe(s))),
          !s.skip && h('span.time', dur(s.seconds)),
        ),
      ),
    );
  }

  /* above the button: this computer or a cluster */
  where() {
    const d = this.d;
    return whereToRun(d.place, v => {
      d.place = v;
      keep.set('cluster', v);
      this.drawAccuracy().catch(() => null);
      (d.mode === 'recipe' ? this.makePlan(true) : Promise.resolve()).then(() => this.review());
    });
  }
  /* can the chosen program be started where the run will go? What a cluster has is not known here. */
  startable() {
    const { runs, id } = engine(this.d.params.engine);
    return runs && (!!this.d.cluster() || !!(S.boot.status[id] || {}).ok);
  }

  /* time and button, always in sight; below them what else there is to know. Without a time something is still wrong */
  settle(cost, button, ...rest) {
    const why = () => this.side.scrollIntoView({ block: 'center', behavior: 'smooth' });
    clear(
      this.bar,
      cost ||
        h(
          'div.cost',
          h('b', 'Not ready yet'),
          h('button.quiet.why', { type: 'button', onclick: why }, 'See what is missing'),
        ),
      button,
    );
    clear(this.side, rest);
  }

  /* ---- right column: what will happen, problems, start */
  async review() {
    const d = this.d;
    if (d.mode === 'recipe') return this.reviewRecipe();
    if (!d.params) return undefined; // the advice is still on its way
    if (d.also.length) return this.reviewMany();
    const request = d.request();
    const token = (this.token = (this.token || 0) + 1);
    const pair = d.pair && d.canPair();
    let v;
    let other = 0; // seconds of the second run of a pair
    try {
      v = await api('preview', request);
      if (pair) {
        const without = await api('preview', { ...request, params: { ...request.params, soc: false } });
        other = without.estimate ? without.estimate.seconds : 0;
      }
    } catch (e) {
      v = { problems: [{ level: 'error', text: e.message }], files: {}, steps: [] };
    }
    if (token !== this.token) return undefined;
    const e = v.estimate;
    const blocked = v.problems.some(x => x.level === 'error');
    const engineInfo = engine(d.params.engine);
    const ready = this.startable();
    const start = (startNow, label, cls) =>
      h(
        'button' + cls,
        {
          disabled: blocked || (startNow && !ready),
          onclick: guard(async () => {
            if (startNow && pair) return this.startPair();
            const { id } = await api('launch', {
              ...d.request(),
              start: startNow,
              files: d.files || undefined,
            });
            S.mem.draft = null;
            return go('run/' + id);
          }),
        },
        label,
      );
    this.showOrders(v.orders);
    return this.settle(
      e && !blocked && h('div.cost', h('span.muted', 'Takes about'), h('b', dur(e.seconds + other))),
      start(true, pair ? 'Start both' : 'Start', '.primary.big'),
      v.problems.map(x =>
        h(
          'div.msg.' + (x.level === 'error' ? 'bad' : 'warn'),
          ang(x.text),
          x.fix === 'pseudos' &&
            h(
              'div',
              { style: { marginTop: '8px' } },
              getPseudos(() => this.review()),
            ),
        ),
      ),
      this.where(),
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
      h('div.stack', this.beforeStart(v, request, start(false, 'Save as draft', '.sm'), !ready)),
    );
  }

  /* name, input files and size of the problem, for those who want to look before they start */
  beforeStart({ estimate: e, files }, request, draft, open) {
    const d = this.d;
    return more(
      'Name, input files, size',
      '',
      () =>
        h(
          'div.gap',
          field(
            'Name',
            h('input', { value: d.name ?? request.name, oninput: x => (d.name = x.target.value) }),
          ),
          h(
            'div.row',
            Object.keys(files).length > 0 &&
              h(
                'button.sm',
                { onclick: () => this.editFiles({ files }) },
                d.files ? 'Input files (edited)' : 'See the input files',
              ),
            draft,
          ),
          e &&
            kv([
              ['Time', `${dur(e.low)} to ${dur(e.high)} on ${CORES(d.coreCount())}`],
              ['Memory', e.memory_GB < 0.1 ? 'under 0.1 GB' : `about ${fmt(e.memory_GB, 2)} GB`],
              ['Different k-points', e.k_points],
              ['Plane waves', Math.round(e.plane_waves).toLocaleString('en')],
              ['Bands', e.bands],
            ]),
        ),
      open,
    );
  }

  /* the same calculation without and with spin-orbit coupling, as one set */
  async startPair() {
    const r = this.d.request();
    const group = `${r.goal}-soc-${Date.now().toString(36)}`;
    for (const soc of [false, true]) {
      const label = soc ? 'With spin-orbit coupling' : 'Without spin-orbit coupling';
      await api('launch', {
        ...r,
        name: `${r.name}, ${sentence(label)}`,
        params: { ...r.params, soc },
        group,
        group_name: `${r.name}, with and without spin-orbit coupling`,
        step_label: label,
      });
    }
    S.mem.draft = null;
    go('sheet/' + group);
  }

  /* the same calculation for several materials */
  async reviewMany() {
    const d = this.d;
    const token = (this.token = (this.token || 0) + 1);
    const request = d.requestMany();
    let plan;
    try {
      ({ plan } = await api('screen', request));
    } catch (e) {
      if (token === this.token) this.settle(null, null, errorBox(e));
      return undefined;
    }
    if (token !== this.token) return undefined;
    const on = plan.filter(s => !s.skip);
    const off = plan.filter(s => s.skip);
    const ready = this.startable();
    return this.settle(
      h(
        'div.cost',
        h('span.muted', `${on.length} materials, together about`),
        h('b', dur(on.reduce((t, s) => t + s.seconds, 0))),
      ),
      h(
        'button.primary.big',
        {
          disabled: !on.length || !ready,
          onclick: guard(async () => {
            const { group } = await api('launch_screen', request);
            S.mem.draft = null;
            go('sheet/' + encodeURIComponent(group));
          }),
        },
        'Start all',
      ),
      off.length > 0 &&
        h(
          'div.msg.warn',
          h('b', 'Left out: '),
          off.map(s => `${s.name} (${s.skip.replace(/\.$/, '')})`).join('; '),
        ),
      this.where(),
      !ready &&
        h(
          'p.muted.small',
          `${engine(d.params.engine).name} cannot be started here. Choose another program under Method.`,
        ),
      check('Relax each crystal first', d.relaxed, v => {
        d.relaxed = v;
        this.review();
      }),
      h(
        'div.stack',
        more('Each material', 'settings and time', () =>
          h(
            'div.gap',
            h(
              'p.muted.small',
              'All use the same functional and program, so that the results can be compared. The k-point grid follows the size of each cell.',
            ),
            table(
              ['Material', 'k-points', 'Time'],
              on.map(s => [formulaOr(s.name), s.params.kpts.join('×'), dur(s.seconds)]),
            ),
          ),
        ),
      ),
    );
  }

  reviewRecipe() {
    const d = this.d;
    if (!d.plan) return undefined;
    const on = d.plan.filter(s => s.on);
    return this.settle(
      h(
        'div.cost',
        h(
          'span.muted',
          on.length === 1 ? 'One calculation, about' : `${on.length} calculations, together about`,
        ),
        h('b', dur(on.reduce((t, s) => t + s.seconds, 0))),
      ),
      h(
        'button.primary.big',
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
              unpaired: m.unpaired,
              gap_exp: m.gap,
              name: m.name,
              material_id: m.id,
              ...d.target(),
            });
            S.mem.draft = null;
            go('sheet/' + encodeURIComponent(group));
          }),
        },
        on.length === 1 ? 'Start' : 'Start all',
      ),
      h(
        'p.muted.small',
        `A rough estimate for ${CORES(d.coreCount())}${d.cluster() ? '' : '. They run one after the other'}; at the end one property sheet collects every number.`,
      ),
      this.where(),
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
                d.files = names.some(n => files[n] !== v.files[n]) ? files : null; // looked at is not changed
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
