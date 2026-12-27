/* A material or a site picked for one of the builders, and calculations that run on the server while one waits. */
import { api } from './api.js';
import { add, h } from './dom.js';
import { BUILDER, BUILT } from './draft.js';
import { select } from './fields.js';
import { go } from './route.js';
import { S } from './state.js';

export const cellOf = async id =>
  id.startsWith('job:') ? api('structure', { job: id.slice(4) }) : api('structure', { id });

export const nameOf = id => (S.boot.materials.find(m => m.id === id) || {}).name || id;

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
export function compute(goalId, d, name, extra, gap) {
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

export function millerField(label, value, on) {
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
