/* One crystal cut along a plane, with empty space on both sides. */
import { api, later } from './api.js';
import { guard, into, save } from './dialogs.js';
import { clear, h } from './dom.js';
import { field, numField, seg, select } from './fields.js';
import { pickDialog } from './picker.js';
import { items } from './pieces.js';
import { cellOf, compute, millerField, nameOf } from './places.js';
import { S } from './state.js';
import { ATOMS } from './text.js';
import { viewer } from './viewer.js';

/* hkl: the server knows which face the crystal shows most readily */
const START = { hkl: null, thickness: 14, vacuum: 14, passivate: 'auto', cut: 0 };

/* a page asks for the surface of this crystal; tip: to look at it with a microscope */
export function chooseSurface(id, tip) {
  if (!S.boot.materials.some(m => m.id === id)) return;
  const old = S.mem.surface;
  S.mem.surface = { ...START, ...(old?.id === id && old), id, tip };
}

class Surface {
  constructor() {
    this.q = S.mem.surface = S.mem.surface || { id: S.boot.materials[0].id, ...START, tip: false };
    this.out = h('div');
    this.form = h('div.panel.gap');
    this.ends = h('div.gap'); // where to cut and how to close it: known once the slab is there
    this.build = later(() => into(this.out, () => this.ask()), 300);
    this.el = h('div', this.form, h('div', { style: { marginTop: '28px' } }, this.out));
    this.drawForm = guard(() => this.fillForm());
    this.drawForm();
  }
  set(change) {
    Object.assign(this.q, change);
    this.build();
  }
  async fillForm() {
    const { q } = this;
    if (!q.hkl) q.hkl = (await api('tools/face', { structure: (await cellOf(q.id)).structure })).hkl;
    const change = () =>
      pickDialog('Crystal', m => {
        Object.assign(q, { id: m.id, hkl: null, cut: 0 });
        this.drawForm();
      });
    clear(
      this.form,
      h('div.row.between', h('h2', nameOf(q.id)), h('button', { onclick: change }, 'Change the crystal')),
      h(
        'div.fields',
        millerField('Surface', q.hkl, hkl => this.set({ hkl, cut: 0 })),
        numField('Thickness (Å)', q.thickness, v => v > 3 && this.set({ thickness: v }), {
          min: 5,
          step: 1,
        }),
        numField('Empty space (Å)', q.vacuum, v => v > 3 && this.set({ vacuum: v }), { min: 8, step: 1 }),
      ),
      this.ends,
    );
    this.build();
  }
  /* cuts: the heights of the plane; capped: which side carries hydrogen; surplus: electrons left over on either side */
  drawEnds({ cuts, capped, surplus }) {
    const { q } = this;
    const most = Math.max(...surplus.slice(capped === 'below' ? 1 : 0).map(Math.abs));
    clear(
      this.ends,
      cuts.length > 1 &&
        field(
          'Where to cut',
          select(
            cuts.map((x, i) => [String(i), x]),
            String(Math.min(q.cut, cuts.length - 1)),
            k => this.set({ cut: +k }),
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
          v => this.set({ passivate: { no: false, both: true }[v] ?? v }),
          'Hydrogen on the cut bonds',
        ),
        'Ends the bonds that a cut leaves open in crystals such as silicon. On the lower side alone it leaves the upper surface bare, as a microscope sees it. None for metals, ionic and layered crystals.',
      ),
      capped !== 'no' &&
        most > 0.01 &&
        h(
          'div.msg.warn',
          'Hydrogen does not settle this surface. Its open bonds hold more or less than one electron each (Ga 3/4, As 5/4), and a whole hydrogen atom leaves the difference behind, so the surface will conduct. A plane with both kinds of atoms, such as (110), has no such charge.',
        ),
    );
  }

  /* ---- the answer */
  async ask() {
    const { id, ...request } = this.q;
    const { structure } = await cellOf(id);
    const d = await api('tools/slab', { ...request, structure });
    this.drawEnds(d.extra);
    return this.result(d);
  }
  result(d) {
    const { q } = this;
    const { info, period } = d.extra;
    const plane = `${nameOf(q.id)} (${q.hkl.join('')})`;
    const v = viewer(d.view, { height: 400 });
    v.look([0.35, 1, 0.12], [0, 0, 1]);
    const gap = S.boot.materials.find(x => x.id === q.id)?.gap_exp;
    /* the question that brought one here has the strong button */
    const start = (goalId, name, text, first) =>
      h(
        first ? 'button.primary' : 'button',
        { onclick: () => compute(goalId, d, `${plane} ${name}`, d.extra, gap) },
        text,
      );
    const download = guard(async () => {
      const { text } = await api('tools/export', { structure: d.structure, format: 'cif' });
      save('surface.cif', text);
    });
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
              value: period,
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
          start('slab', 'surface', 'Calculate the levels', !q.tip),
          start('stm', 'under the microscope', 'See it with a microscope', q.tip),
          h('button', { onclick: download }, 'Download CIF'),
        ),
      ),
    );
  }
}
export const surfaceBuilder = () => new Surface().el;
