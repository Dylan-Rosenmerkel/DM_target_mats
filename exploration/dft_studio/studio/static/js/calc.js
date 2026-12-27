/* New calculation, in three steps, each on a page of its own: the material, the question, the settings. */
import { askButton, findMaterial, materialOf } from './ask.js';
import { guard, toast } from './dialogs.js';
import { add, clear, h } from './dom.js';
import {
  BUILDER,
  chooseMaterial,
  Draft,
  formulaOr,
  recipe,
  recipesFor,
  settingsOf,
  stepper,
} from './draft.js';
import { listSearch } from './frame.js';
import { GOAL_OPTIONS } from './options.js';
import { addDialog, matCard, pickDialog } from './picker.js';
import { head } from './pieces.js';
import { go, page } from './route.js';
import { CalcPage } from './settings.js';
import { goal, knownGoal, S } from './state.js';
import { words } from './text.js';

GOAL_OPTIONS.berry = GOAL_OPTIONS.edges; // the same model

const SECTIONS = [
  ['electrons', 'Electrons and light'],
  ['atoms', 'Atoms, heat and stability'],
  ['orbitals', 'Orbitals and topology'],
  ['order', 'Magnets and superconductors'],
  ['own', 'Your own'],
];
/* ---- a new calculation goes in three steps, each on a page of its own */
/* first step: a few to begin with, a search over all */
const FIRST_CHOICE = [
  'cur-Si-diamond',
  'cur-GaAs-zincblende',
  'prj-SrSn2As2',
  'cur-MoS2-2H',
  'cur-Al-fcc',
  'cur-MgO-rocksalt',
  'por-irmof-1',
  'mol-naphthalene',
];
function materialStep(box, asked) {
  const take = guard(async m => {
    const before = S.mem.draft;
    await chooseMaterial(m.id);
    const d = (S.mem.draft = new Draft(S.mem.structure));
    /* another material for the question that was asked already */
    if (asked) Object.assign(d, { goal: asked, asked: true });
    else if (before?.asked && !before.build) {
      if (before.mode === 'single') Object.assign(d, { goal: before.goal, asked: true });
      else if (recipesFor(S.mem.structure).some(x => x.id === before.recipe))
        Object.assign(d, { mode: 'recipe', recipe: before.recipe, asked: true });
    }
    go(d.asked ? settingsOf(d) : 'new/question');
  });
  const card = m => {
    const c = matCard(m, '#/new/question', 'all');
    c.addEventListener('click', e => {
      e.preventDefault();
      take(m);
    });
    return c;
  };
  const lately = [...new Set((S.jobs || []).map(j => j.material_id))]
    .map(materialOf)
    .filter(Boolean)
    .slice(0, 5);
  const first = FIRST_CHOICE.map(materialOf).filter(m => m && !lately.includes(m));
  add(box, [
    stepper('material'),
    head(asked ? [goal(asked).name, ': of which material?'] : 'Choose a material'),
    h(
      'div.gap',
      findMaterial(take),
      h(
        'div.row',
        h(
          'button',
          { onclick: () => pickDialog('Choose a material', take) },
          `Browse all ${S.boot.materials.filter(m => m.source !== 'prototype').length}`,
        ),
        !S.snapshot &&
          h('button', { onclick: () => addDialog('', take) }, 'Use a file, a formula or a database'),
      ),
    ),
    lately.length > 0 && h('section.shelf_.row_', h('h2', 'Used lately'), h('div.mats', lately.map(card))),
    h('section.shelf_', h('h2', 'Good to start with'), h('div.mats', first.map(card))),
  ]);
}

const MOST_ASKED = ['bands', 'scf', 'dos', 'optics', 'relax', 'phonons', 'eos', 'converge'];
/* every question there is, in groups: [{title, open, rows}]; a row: {name, text, goal, on, pressed, href}. take(mode, key, value) gives what happens
   when it is chosen */
function questionsFor(d, take) {
  const several = d.mode === 'recipe';
  const now = several ? recipe(d.recipe) : goal(d.goal);
  const id = d.material.id || '';
  const asked = g => ({
    goal: g,
    name: g.name,
    text: g.q,
    what: g.what,
    on: take('single', 'goal', g.id),
    pressed: d.asked && !several && g.id === d.goal,
  });
  const elsewhere = (path, name, text) => ({ href: '#/' + path, name, text });
  const builder = (g, name, text) => elsewhere(BUILDER[g] + id, name, text);
  const often = MOST_ASKED.map(goal);
  const known = SECTIONS.map(([group, title]) => {
    const L = S.boot.goals.filter(g => g.group === group);
    const rows = L.map(g => (g.earlier ? elsewhere('own/start/' + g.id, g.name, g.short) : asked(g)));
    if (group === 'own')
      rows.push(
        elsewhere(
          'own/hamiltonian',
          'Own Hamiltonian',
          'Write a lattice, or add terms to the bands of a run.',
        ),
        elsewhere(
          'own/calculation',
          'Own calculation',
          'Use a ready one, on a finished run or with new DFT, or write one.',
        ),
      );
    return { title, rows, open: !several && now.group === group };
  });
  const groups = [
    { title: 'Most asked', rows: often.map(asked), open: !several && MOST_ASKED.includes(d.goal) },
    ...known,
  ];
  const sets = recipesFor(d.material).map(x => ({
    name: x.name,
    text: x.what,
    on: take('recipe', 'recipe', x.id),
    pressed: d.asked && several && x.id === d.recipe,
  }));
  groups.push({ title: 'Several at once', rows: sets, open: several });
  if (d.material.character !== 'molecule')
    groups.push({
      title: 'Build something first',
      open: now.group === 'built',
      rows: [
        builder('slab', 'Surface', 'Cut it open and measure its bands against vacuum.'),
        d.material.info.flat
          ? asked(goal('stm'))
          : builder('stm', 'Microscope picture', 'Cut it open and see what a tunnelling microscope shows.'),
        builder(
          'adsorb',
          'Atom or molecule on it',
          'Let hydrogen, water or something else land on it and see whether it sticks.',
        ),
        builder('interface', 'Interface', 'Join it to another crystal and find the band offset.'),
        d.material.character === 'layered' &&
          builder('ribbon', 'Ribbon', 'Cut a strip out of one layer and look at its edges.'),
        builder(
          'dots',
          'Quantum dots',
          'Cut a dot a few nanometres wide, alone or in a film, and see what the size does.',
        ),
        builder('defect', 'Defect or dopant', 'Exchange, remove or add an atom.'),
        builder('barrier', 'Hop', 'Lead an atom to its next place and find the barrier.'),
      ].filter(Boolean),
    });
  return groups.filter(g => g.rows.length);
}

/* second step: one group of questions at a time, or all that match the search */
function questionStep(box, d) {
  const take = (mode, key, value) => () => {
    if (!d.asked || d.mode !== mode || d[key] !== value) S.mem.draft = d.ask(mode, key, value);
    go(settingsOf(S.mem.draft));
  };
  const groups = questionsFor(d, take);
  let now = (d.asked && groups.find(g => g.open)) || groups[0];
  let text = '';
  const card = q => {
    if (q.goal) return askButton(q.goal, q.on, q.pressed);
    const inside = h('div', h('b', q.name), h('small', q.text));
    return q.href
      ? h('a.pick.ask.plain_', { href: q.href }, inside)
      : h(
          'button.pick.ask.plain_',
          { type: 'button', 'aria-pressed': String(q.pressed), onclick: q.on },
          inside,
        );
  };
  const chips = h('div.chips');
  const body = h('div.asks');
  const draw = () => {
    const fits = q => words(text).every(w => `${q.name} ${q.text} ${q.what || ''}`.toLowerCase().includes(w));
    const seen = new Set();
    const rows = text
      ? groups.flatMap(g => g.rows).filter(q => fits(q) && !seen.has(q.name) && seen.add(q.name))
      : now.rows;
    clear(
      chips,
      groups.map(g =>
        h(
          'button.chip',
          {
            type: 'button',
            'aria-pressed': String(!text && g === now),
            onclick: () => {
              now = g;
              text = search.value = '';
              draw();
            },
          },
          g.title,
        ),
      ),
    );
    clear(
      body,
      rows.map(card),
      !rows.length && h('p.muted', 'No question matches. Try another word, for example gap, heat or light.'),
    );
  };
  const search = listSearch('Search: gap, heat, stiffness, magnet, dark matter', '', v => {
    text = v;
    draw();
  });
  draw();
  add(box, [
    stepper('question'),
    head(['What do you want to know about ', formulaOr(d.material.name), '?']),
    h('div.gap', h('div', search), chips, body),
  ]);
}

/* the calculation that is being set up: the one from before, changed by what the link asks for (a goal, a functional) */
function draftOf({ goal: asked, functional }) {
  const { draft, structure, reuse, after } = S.mem;
  let d = !draft || draft.material !== structure || reuse ? new Draft(structure, reuse) : draft;
  if (asked && (d.goal !== asked || d.mode !== 'single')) d = d.ask('single', 'goal', asked);
  if (functional) {
    const chosen = d.asked;
    d = d.ask('single', 'goal', d.goal);
    Object.assign(d, { touched: { functional, engine: 'gpaw' }, asked: chosen });
  }
  if (asked) d.asked = true;
  if (after && after.goal === asked) d.base = after.base; // the finished run it builds on
  Object.assign(S.mem, { draft: d, reuse: null, after: null });
  return d;
}

/* #/new/STEP?m=MATERIAL&goal=GOAL&functional=ID */
page('new', async (box, r) => {
  const [step] = r.args;
  const { m: named, goal: asked } = r.q;
  if (asked && !knownGoal(asked)) {
    toast('The calculation in this link does not exist here. Choose another question.'); // an added one that was removed
    return go('new' + (named ? '?m=' + encodeURIComponent(named) : ''));
  }
  if (asked && goal(asked).earlier && !S.mem.after && !S.mem.reuse && !(S.mem.draft && S.mem.draft.base))
    return go('own/start/' + asked); // it needs a finished run first
  /* a link names a material as it is in the library, not one that was changed or relaxed since */
  if (named && S.mem.structure?.link !== named) await chooseMaterial(named);
  if (!S.mem.structure || step === 'material') return materialStep(box, asked);
  const d = draftOf(r.q);
  /* a surface, junction or defect has to be built from the crystal first */
  if (d.asked && BUILDER[d.goal] && d.mode === 'single' && !d.build) {
    S.mem.draft = null;
    return go(BUILDER[d.goal] + (d.material.id || ''));
  }
  if (!d.build && (!d.asked || step === 'question')) return questionStep(box, d);
  return new CalcPage(box, d).start();
});
