/* The calculation that is being prepared: its material, question and settings, and the three steps on the way. */
import { api } from './api.js';
import { clusterList } from './clusters.js';
import { h } from './dom.js';
import { inQE } from './options.js';
import { fn, goal, keep, S } from './state.js';
import { chem, sentence } from './text.js';

export const BUILT = {
  slab: 'Surface slab',
  stm: 'Surface slab',
  adsorb: 'Surface with a guest',
  interface: 'Junction of two crystals',
  defect: 'Crystal with a defect',
  barrier: 'Start of the hop',
  ribbon: 'Ribbon of a layer',
  dots: 'Quantum dots',
};

export class Draft {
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
    this.place = keep.get('cluster', ''); // name of a cluster, or empty: this computer
    this.files = null;
    this.xc = [];
    this.also = []; // more materials for the same calculation
    this.relaxed = false; // relax each of them first
    this.asked = !!this.build || !!reuse; // the question has been chosen
    if (reuse) this.adopt(reuse);
  }

  /* another question about the same materials. It gets a draft of its own: answers may still be on their way to this one */
  ask(mode, key, value) {
    const { also, cores, place } = this;
    return Object.assign(new Draft(this.material), { also, cores, place, mode, [key]: value, asked: true });
  }

  /* start from the settings of an earlier run instead of the suggested ones */
  adopt({ goal: g, params, extra, cores, note }) {
    this.note = note;
    if (S.boot.quality[params.quality]) this.quality = params.quality;
    const { options, xc, ...rest } = params;
    this.goal = g;
    this.touched = rest;
    this.params = { ...rest, options: { ...options } };
    this.xc = xc || [];
    this.cores = cores;
    /* a single layer needs no cutting: its microscope pictures start from the layer itself */
    if (BUILT[g] && !(g === 'stm' && !(extra && extra.hkl))) this.build = { goal: g, extra, kpts: rest.kpts };
    if (extra && extra.base) this.base = extra.base;
    if (extra && extra.source) this.source = extra.source; // the file of an added calculation, should it be gone by now
  }

  /* the cluster it will run on; one that is no longer in Settings does not count */
  cluster() {
    return clusterList().find(c => c.name === this.place);
  }
  coreCount() {
    const c = this.cluster();
    return c ? c.cores : this.cores || S.boot.cores;
  }
  /* for the server: how many cores, and where */
  target() {
    const c = this.cluster();
    return c ? { cores: c.cores, cluster: c.name } : { cores: this.cores || undefined };
  }

  /* ask for suggested settings; what the user has set by hand stays, also the options unless `anew`. False if they were asked for again in the meantime.
     The present settings stay until the answer is there: the page can be used while it waits */
  async advise(anew) {
    const turn = (this.turn = (this.turn || 0) + 1);
    const { structure, gap, computed, unpaired } = this.material;
    const before = this.advice;
    const about = { structure, gap, computed, unpaired };
    const advice = await api('advise', { ...about, goal: this.goal, quality: this.quality });
    if (turn !== this.turn) return false;
    this.advice = advice;
    this.params = {
      ...this.advice.params,
      ...this.fixed(),
      options: anew ? this.usual() : this.suited(before),
    };
    if (this.params.functional === 'libxc') this.params.xc = this.xc;
    this.suitProgram();
    return true;
  }

  /* options: the suggested ones, except where the user has changed the earlier suggestion. */
  suited(before) {
    const now = (this.params && this.params.options) || {};
    const old = (before && before.params.options) || {};
    const own = Object.entries(now).filter(([k, v]) => JSON.stringify(v) !== JSON.stringify(old[k]));
    return { ...this.usual(), ...Object.fromEntries(own) };
  }
  usual() {
    return { ...this.defaults(), ...this.advice.params.options };
  }

  /* what goes with the program: its atomic data decide how fine the waves must be, together with the functional, and programs smear in two ways. Studio's own engine takes a coarser grid for spectra and for exact exchange */
  suitProgram() {
    const { engine: program } = this.params;
    if (!('ecut' in this.touched)) this.params.ecut = this.cutoff().value;
    if (!('smearing' in this.touched)) this.params.smearing = this.advice.widths[program];
    if ('kpts' in this.fixed()) return;
    this.params.kpts = (this.ownGrid() || this.advice.params).kpts;
  }

  /* the suggested plane-wave cutoff {value, text} */
  cutoff() {
    const { engine: program, functional } = this.params;
    const { cutoffs, firm, rough, reasons } = this.advice;
    if (rough.includes(functional) && firm[program] !== cutoffs[program])
      return {
        value: firm[program],
        text: 'This functional changes quickly from point to point, or may do so. It gets a higher cutoff than PBE would here.',
      };
    const key = ['gpaw', 'vasp'].includes(program) ? 'ecut' : 'ecut_nc';
    return { value: cutoffs[program], text: (reasons.find(x => x.key === key) || {}).text };
  }

  /* the grid of Studio's own engine {kpts, text}, where it differs from the usual one */
  ownGrid() {
    const { engine: program, functional, xc } = this.params;
    const exact =
      fn(functional).hybrid || (functional === 'libxc' && (xc || []).some(x => x.startsWith('HYB_')));
    return program === 'builtin' ? this.advice.own_grids[exact ? 'exact' : 'plain'] : null;
  }

  /* what no suggestion may change */
  fixed() {
    return { ...(this.build && this.build.kpts && { kpts: this.build.kpts }), ...this.touched };
  }

  defaults() {
    if (this.goal === 'defect' || this.goal === 'dots') return { relax: true };
    /* a zigzag edge has a flat band, which splits up into moments */
    if (this.goal === 'ribbon' && this.build)
      return { relax: true, edge_moments: this.build.extra.info.name === 'zigzag' };
    return {};
  }

  set(key, value) {
    this.params[key] = value;
    this.touched[key] = value;
  }

  options() {
    return Object.fromEntries(
      Object.entries(this.params.options || {}).filter(([, v]) => v !== '' && v != null),
    );
  }

  /* spin-orbit coupling: does this program use it for this goal, and does it need a run of its own? */
  canCouple() {
    return this.goal !== 'topology' && (S.boot.spin_orbit[this.params.engine] || []).includes(this.goal);
  }
  canPair() {
    return this.canCouple() && inQE(this.params);
  }

  /* the same calculation for all materials: one functional and one program; grids are suggested for each */
  requestMany() {
    const { structure, name, id, gap, unpaired } = this.material;
    const { functional, engine: program, xc } = this.params;
    return {
      goal: this.goal,
      quality: this.quality,
      materials: [{ structure, name, id, gap, unpaired }, ...this.also.map(m => ({ id: m.id }))],
      fixed: { ...this.touched, functional, engine: program, xc, options: this.options() },
      relax: this.relaxed,
      ...this.target(),
    };
  }

  request() {
    const m = this.material;
    return {
      name: this.name || `${m.name}: ${sentence(goal(this.goal).name)}`,
      goal: this.goal,
      structure: m.structure,
      params: { ...this.params, options: this.options() },
      extra: this.build
        ? this.build.extra
        : { ...(this.source && { source: this.source }), ...(this.base && { base: this.base }) },
      ...this.target(),
      material_id: m.id,
      gap_exp: m.gap,
    };
  }
}

export const BUILDER = {
  slab: 'interfaces?one=',
  stm: 'interfaces?tip=',
  adsorb: 'interfaces?land=',
  interface: 'interfaces?a=',
  defect: 'defects?m=',
  barrier: 'hops?m=',
  ribbon: 'interfaces?ribbon=',
  dots: 'interfaces?dot=',
};

const STEPS = {
  material: ['Material', 'Choose one'],
  question: ['Question', 'Choose one'],
  settings: ['Settings', 'Check, then start'],
};

/* the address of the settings: with the material and the question where a link can name both */
export const settingsOf = d =>
  d.material.link && d.mode === 'single' && !d.build && !d.base
    ? `new?m=${encodeURIComponent(d.material.link)}&goal=${d.goal}`
    : 'new/settings';

/* where one is, what was chosen before, and the way back to it */
export function stepper(now) {
  const m = S.mem.structure;
  const d = S.mem.draft;
  const asked = !!d && d.asked;
  const said = {
    material: m && formulaOr(m.name),
    question: asked && (d.mode === 'recipe' ? recipe(d.recipe).name : goal(d.goal).name),
  };
  const way = {
    material: d?.build ? m.from || BUILDER[d.goal] + (m.id || '') : 'new/material', // a surface, a defect …: back to where it was made
    question: m && !d?.build && 'new/question',
    settings: asked && settingsOf(d),
  };
  return h(
    'ol.steps',
    Object.entries(STEPS).map(([id, [name, later_]], i) => {
      const inside = [h('small', `${i + 1}. ${name}`), h('b', said[id] || later_)];
      return h(
        'li',
        id === now
          ? h('span.step', { 'aria-current': 'step', 'data-step': id }, inside)
          : way[id]
            ? h('a.step', { href: '#/' + way[id] }, inside)
            : h('span.step.shut', inside),
      );
    }),
  );
}

/* load a library entry as the material of the next calculation, in its smallest cell */
export async function chooseMaterial(id) {
  const d = await api('structure', { id, ops: [{ op: 'primitive' }] });
  const m = S.boot.materials.find(x => x.id === id) || {};
  S.mem.structure = {
    structure: d.structure,
    info: d.info,
    view: d.view,
    character: d.character,
    name: m.name || d.info.formula,
    id,
    link: id,
    gap: m.gap_exp,
    unpaired: m.unpaired,
  };
  S.mem.draft = null;
  return S.mem.structure;
}

/* recipes that make sense for this kind of material */
export const recipe = id => S.boot.recipes.find(x => x.id === id);

export const recipesFor = m =>
  S.boot.recipes.filter(x => (x.for ? x.for.includes(m.character) : m.character !== 'molecule'));

/* the calculation in words; only a name that is a formula gets subscripts */
export const formulaOr = name => (/[a-z]{4}/.test(name) ? name : chem(name));

const PHRASE = { relax: 'Relax', converge: 'Convergence test for', scf: 'Ground state of' };

export const phrase = (g, m) => [
  BUILT[g.id] ? '' : (PHRASE[g.id] || g.name + ' of') + ' ',
  formulaOr(m.name),
];
