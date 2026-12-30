/* A junction: two crystals cut along a plane and joined in a common cell. */
import { api, later } from './api.js';
import { guard, into, save } from './dialogs.js';
import { clear, h } from './dom.js';
import { numField } from './fields.js';
import { pickDialog } from './picker.js';
import { items, more } from './pieces.js';
import { cellOf, compute, millerField, nameOf } from './places.js';
import { bandBending } from './semiconductors.js';
import { S } from './state.js';
import { ATOMS, fmt } from './text.js';
import { viewer } from './viewer.js';

const START = {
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
};
/* rounding noise is zero */
const tidy = x => (Math.abs(x) < 1e-6 ? 0 : x);

/* q, kept in S.mem.interface: crystals A and B with face hkl and thickness t, limits of the search, and the number of the match in use */
class Junction {
  constructor(first) {
    this.q = S.mem.interface = S.mem.interface || { ...START };
    const { q } = this;
    if (first && q.asked !== first) Object.assign(q, { A: first, asked: first, index: 0 });
    const known = id => id.startsWith('job:') || S.boot.materials.some(m => m.id === id);
    if (!known(q.A)) q.A = S.boot.materials[0].id;
    if (!known(q.B)) q.B = q.A;
    this.out = h('div');
    this.pickers = h('div.grid.g2.tight');
    this.build = later(() => into(this.out, () => this.ask(), 'Looking for a common cell…'), 350);
    this.el = [
      this.pickers,
      h('div', { style: { marginTop: '28px' } }, this.out),
      h(
        'div.card.stack',
        { style: { marginTop: '36px' } },
        more('Band diagram of a real junction', 'doping, depletion width, bending over many nanometres', () =>
          bandBending(),
        ),
      ),
    ];
    this.drawForm();
  }
  set(change) {
    Object.assign(this.q, change);
    this.build();
  }
  /* other faces or limits have other matches: the best one is used again */
  fresh(change) {
    this.set({ ...change, index: 0 });
  }

  /* ---- the two crystals */
  drawForm() {
    clear(
      this.pickers,
      this.side('A', 'Lower side, sets the in-plane size'),
      this.side('B', 'Upper side, strained to fit'),
    );
    this.build();
  }
  side(k, title) {
    const { q } = this;
    const m = S.boot.materials.find(x => x.id === q[k]) || {};
    const change = () =>
      pickDialog(title, x => {
        Object.assign(q, { [k]: x.id, index: 0 });
        this.drawForm();
      });
    return h(
      'div.panel.gap',
      h(
        'div.row.between',
        h('div', h('span.muted.small', title), h('h2', m.name || q[k])),
        h('button', { onclick: change }, 'Change'),
      ),
      h(
        'div.fields',
        millerField('Surface', q['hkl' + k], v => this.fresh({ ['hkl' + k]: v })),
        numField('Thickness (Å)', q['t' + k], v => this.set(v > 3 ? { ['t' + k]: v } : {}), {
          min: 4,
          step: 1,
        }),
      ),
    );
  }

  /* ---- the answer */
  async ask() {
    const { q } = this;
    const [a, b] = await Promise.all([cellOf(q.A), cellOf(q.B)]);
    const d = await api('tools/interface', {
      ...q,
      structure: a.structure,
      structureB: b.structure,
      nameA: nameOf(q.A),
      nameB: nameOf(q.B),
    });
    return this.result(d);
  }
  result(d) {
    const { q } = this;
    const v = viewer(d.view, { height: 400 });
    v.look([0, 1, 0], [0, 0, 1]);
    const name = `${nameOf(q.A)} | ${nameOf(q.B)}`;
    const download = guard(async () => {
      const { text } = await api('tools/export', { structure: d.structure, format: 'cif' });
      save('interface.cif', text);
    });
    return h(
      'div.grid.view',
      h('div', v.el),
      h(
        'div.gap',
        h('h2', name),
        this.facts(d.extra.info),
        h(
          'div.row',
          h(
            'button.primary',
            { onclick: () => compute('interface', d, `${name} (${q.hklA.join('')})`, d.extra) },
            'Calculate the band offset',
          ),
          h('button', { onclick: download }, 'Download CIF'),
        ),
        h(
          'div.stack',
          more('Other ways to match the two lattices', `${d.matches.length} found`, () =>
            this.matches(d.matches, d.extra.info.height),
          ),
          more('Limits and contact distance', 'for difficult pairs', () => this.limits()),
          more('How the offset is found', 'three calculations', offsetInWords),
        ),
      ),
    );
  }
  facts({ natoms, strain }) {
    const { q } = this;
    const metal = [q.A, q.B].some(id => S.boot.materials.find(m => m.id === id)?.gap_exp === 0);
    return [
      items([
        { label: 'Size', value: ATOMS(natoms) },
        { label: 'Strain put on the upper side', value: tidy(100 * strain), unit: '%' },
      ]),
      strain >= 0.04 &&
        h(
          'div.msg.warn',
          'This much strain moves the band edges by tenths of an eV. Look for another match below, or treat the offset as that of the strained film.',
        ),
      natoms > 150 &&
        h('div.msg.warn', 'A cell this big takes hours on a desktop. Thinner layers or another match help.'),
      metal &&
        h('div.msg', 'One side is a metal: the result is a Schottky barrier, read from its Fermi level.'),
    ];
  }
  matches(L, height) {
    const line = (m, k) => {
      const used = k === this.q.index;
      return h(
        'tr.click',
        { 'aria-selected': String(used), onclick: () => this.set({ index: k }) },
        h('td', used ? h('span.tag.acc', 'Used') : ''),
        h('td.num', `${m.na} : ${m.nb}`),
        h('td.num', fmt(m.area, 4)),
        h('td.num', fmt(tidy(100 * m.strain), 3)),
      );
    };
    const names = ['Cells A : B', 'Area (Å²)', 'Strain (%)'].map(t => h('th.num', t));
    return h(
      'div',
      h(
        'p.muted.small',
        'Smaller cells run faster; less strain is closer to a real junction. Click a line to use it.',
      ),
      h('div.wide', h('table', h('thead', h('tr', h('th'), names)), h('tbody', L.map(line)))),
      h('p.muted.small', `The cell on screen is ${fmt(height, 4)} Å high.`),
    );
  }
  limits() {
    const { q } = this;
    const slide = (i, name) =>
      numField(
        `Slide along ${name} (fraction)`,
        (q.shift || [0, 0])[i],
        v => this.set({ shift: (q.shift || [0, 0]).map((old, k) => (k === i ? v || 0 : old)) }),
        { step: 0.05 },
      );
    return h(
      'div.fields',
      numField('Largest strain (%)', 100 * q.max_strain, v => this.fresh({ max_strain: v / 100 })),
      numField('Largest area (Å²)', q.max_area, v => this.fresh({ max_area: v })),
      numField(
        'Distance at the contact (Å)',
        q.gap,
        gap => this.set({ gap }),
        {},
        'Empty: from the atomic radii',
      ),
      slide(0, 'x'),
      slide(1, 'y'),
    );
  }
}
const offsetInWords = () =>
  h(
    'div',
    h(
      'p',
      'A periodic crystal has no absolute energy zero, so two bulk calculations cannot be compared directly. The junction itself provides the common ruler:',
    ),
    h(
      'ol',
      h('li', 'The junction gives the step of the average electric potential between the two sides.'),
      h('li', 'A bulk calculation of each side gives its valence-band top above its own average potential.'),
      h('li', 'Offset = potential step + difference of the two bulk values.'),
    ),
    h(
      'p.muted.small',
      'Van de Walle and Martin, Phys. Rev. B 35, 8154 (1987). Valence offsets from PBE are usually within 0.1 to 0.2 eV. For the conduction offset add measured gaps, because PBE gaps are too small.',
    ),
  );

/* first: the material of the lower side, where a page asks for one */
export const junctionBuilder = first => new Junction(first).el;
