/* A crystal that is looked at and changed step by step, and the tools that change it: other cells, strain, other atoms, alloys. */
import { api } from './api.js';
import { ask, guard } from './dialogs.js';
import { h } from './dom.js';
import { select } from './fields.js';
import { refresh } from './picker.js';
import { link } from './pieces.js';
import { go } from './route.js';

/* changes that describe the same crystal in another way */
const SAME = ['primitive', 'conventional', 'supercell', 'symmetrise'];

/* The crystal of the library and what was made of it. now: the answer of the server about the present state; onchange is called after every step */
export class Workpiece {
  constructor(d, onchange) {
    this.first = d;
    this.steps = [{ ...d, same: true }];
    this.onchange = onchange;
  }
  get now() {
    return this.steps.at(-1);
  }
  get changed() {
    return this.steps.length > 1;
  }
  /* ops: one operation of structures.py, or a list of them */
  async apply(ops) {
    const list = [].concat(ops);
    const { now } = this;
    const next = await api('structure', { structure: now.structure, ops: list });
    /* what was measured belongs to the crystal of the library: it stays only as long as the crystal is the same one */
    next.same = now.same && list.every(o => SAME.includes(o.op));
    this.steps.push(next);
    this.onchange(next);
  }
  undo() {
    if (!this.changed) return;
    this.steps.pop();
    this.onchange(this.now);
  }
}

/* one line of the editor: a name, then its fields */
const line = (name, ...kids) =>
  h(
    'div.row',
    { style: { padding: '7px 0' } },
    h('span', { style: { minWidth: '160px' }, class: 'small muted' }, name),
    kids,
  );
/* a field for a number that is written into o[key] while one types */
const number = (o, key, width, limits) =>
  h('input', {
    type: 'number',
    ...limits,
    value: o[key],
    style: { width },
    oninput: e => (o[key] = +e.target.value),
  });
const element = (o, key) =>
  h('input', {
    placeholder: 'e.g. Ge',
    style: { width: '90px' },
    oninput: e => (o[key] = e.target.value.trim()),
  });

/* piece: a Workpiece; rec: its entry in the library; title: its name */
export function editor(piece, rec, title) {
  const c = piece.now;
  const elements = c.info.elements;
  const n = [2, 2, 2];
  const percent = [0, 0, 0];
  const scale = { factor: 1 };
  const swap = { from: elements[0], to: '' };
  const alloy = { from: elements[0], to: '', x: 0.25 };
  const act = (name, op) => h('button.sm', { onclick: guard(() => piece.apply(op())) }, name);
  const visit = (name, address) => h('button.sm', { onclick: () => go(address) }, name);
  const which = o => select(elements, o.from, v => (o.from = v), { style: 'width:80px' });
  const three = [0, 1, 2];
  return h(
    'div',
    h(
      'div.row',
      h('button.sm', { onclick: () => piece.undo(), hidden: !piece.changed }, 'Undo'),
      piece.changed && saveButton(c, title),
    ),
    line(
      'Cell',
      act('Smallest cell', () => ({ op: 'primitive' })),
      act('Standard cell', () => ({ op: 'conventional' })),
    ),
    line(
      'Repeat',
      three.map(i => number(n, i, '62px', { min: 1, max: 12 })),
      act('Make supercell', () => ({ op: 'supercell', n })),
    ),
    c.character === 'layered' &&
      line(
        'Single layer',
        act('Peel off one layer', () => ({ op: 'monolayer', vacuum: 15 })),
        visit('Cut a ribbon', 'interfaces?ribbon=' + rec.id),
      ),
    !['molecule', 'molecular'].includes(c.character) &&
      line('Quantum dot', visit('Cut a dot', 'interfaces?dot=' + rec.id)),
    line(
      'Strain along a, b, c (%)',
      three.map(i => number(percent, i, '72px', { step: 0.5 })),
      act('Apply', () => ({ op: 'strain', percent })),
    ),
    line(
      'Scale every length by',
      number(scale, 'factor', '90px', { step: 0.005 }),
      act('Apply', () => ({ op: 'scale', ...scale })),
    ),
    line(
      'Replace all',
      which(swap),
      'by',
      element(swap, 'to'),
      act('Replace', () => ({ op: 'swap', from: swap.from, element: swap.to })),
    ),
    line(
      'Random alloy: replace',
      number(alloy, 'x', '78px', { step: 0.05, min: 0, max: 1 }),
      'of',
      which(alloy),
      'by',
      element(alloy, 'to'),
      act('Mix', () => ({ op: 'alloy', from: alloy.from, element: alloy.to, x: alloy.x })),
    ),
    h(
      'p.muted.small',
      'The mix is chosen so that its neighbour pairs are as close as possible to a perfectly random alloy. Make a supercell first. Single impurities and vacancies are on the ',
      link('#/defects?m=' + rec.id, 'Defects and doping'),
      ' page. After a change of shape or chemistry, relax the structure before you trust other results.',
    ),
  );
}
const saveButton = (c, title) =>
  h(
    'button.sm',
    {
      onclick: guard(async () => {
        const name = await ask('Name for the new material', title + ' edited');
        if (!name) return;
        const entry = { name, structure: c.structure, note: 'edited from ' + title };
        const { id } = await api('save_material', entry);
        await refresh();
        go('material/' + id);
      }),
    },
    'Save as a new material',
  );
