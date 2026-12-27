/* The page Defects and doping: a foreign atom, an empty place or an extra atom in a supercell. */
import { api, later } from './api.js';
import { errorBox, guard, into } from './dialogs.js';
import { add, clear, h } from './dom.js';
import { field, numField, seg, select } from './fields.js';
import { pickDialog } from './picker.js';
import { head, items, more } from './pieces.js';
import { cellOf, compute } from './places.js';
import { go, page } from './route.js';
import { carrierBox } from './semiconductors.js';
import { S } from './state.js';
import { ATOMS, fmt, sentenceCase, unit } from './text.js';
import { V } from './vectors.js';
import { viewer } from './viewer.js';

/* the usual dopants: an atom with one electron more or less than the one it replaces, by the number of outer electrons of that one */
const OUTER = {
  2: ['Zn', 'Cd'],
  3: ['Ga', 'Al', 'In'],
  4: ['Si', 'Ge', 'C', 'Sn'],
  5: ['As', 'P', 'N', 'Sb'],
  6: ['O', 'S', 'Se', 'Te'],
};
const DOPANTS = {
  2: ['Al', 'Ga', 'Na'],
  3: ['Si', 'Zn', 'Mg', 'C'],
  4: ['P', 'As', 'B', 'Ga', 'S'],
  5: ['Te', 'Se', 'C', 'Si'],
  6: ['Cl', 'N', 'F'],
};
const dopantsFor = element =>
  DOPANTS[Object.keys(OUTER).find(n => OUTER[n].includes(element))] || ['B', 'P', 'Al', 'Na', 'Cl'];

const KINDS = [
  ['substitute', 'Replace an atom'],
  ['vacancy', 'Remove an atom'],
  ['interstitial', 'Add an atom'],
];

page('defects', async (box, r) => {
  const id = r.q.m || S.mem.defect?.id || 'cur-Si-diamond';
  let host;
  try {
    const { structure } = await cellOf(id);
    host = await api('structure', { structure, ops: [{ op: 'conventional' }] });
  } catch (e) {
    add(box, [head('Defects and doping'), errorBox(e)]);
    return;
  }
  const rec = S.boot.materials.find(m => m.id === id) || {};
  const defect = new Defect(id, host, rec);
  add(box, [
    head(
      'Defects and doping',
      'Put a foreign atom, a hole or an extra atom into a crystal and see whether it gives or takes electrons.',
    ),
    defect.form,
    h('div', { style: { marginTop: '28px' } }, defect.out),
    h(
      'div.card.stack',
      { style: { marginTop: '36px' } },
      more('How many carriers does doping give?', 'Fermi level and freeze-out against temperature', () =>
        carrierBox(rec),
      ),
    ),
  ]);
  defect.start();
});

/* q, kept in S.mem.defect: the kind, index of the atom that is replaced or removed, void and pos of an added one, element, and length of the cell */
class Defect {
  constructor(id, host, rec) {
    const old = S.mem.defect;
    this.q = S.mem.defect =
      old?.id === id ? old : { id, kind: 'substitute', index: 0, element: null, length: 10 };
    this.host = host;
    this.sites = host.sites; // one for each kind of place in the crystal
    if (!this.sites.some(s => s.index === this.q.index)) this.q.index = this.sites[0].index;
    this.rec = rec;
    this.name = rec.name || id;
    this.voids = null; // the empty places, looked for when an atom is to be added
    this.form = h('div.panel.gap');
    this.out = h('div');
    this.build = later(() => into(this.out, () => this.ask()), 300);
  }
  start() {
    this.drawForm();
    if (this.q.kind !== 'interstitial' || this.voids) this.build();
  }
  set(change) {
    Object.assign(this.q, change);
    this.build();
  }

  /* ---- the form */
  drawForm() {
    const { q, host } = this;
    const dopants = dopantsFor(this.sites.find(s => s.index === q.index)?.element);
    if (q.kind !== 'vacancy' && !q.element)
      q.element = dopants.find(e => !host.info.elements.includes(e)) || 'P';
    clear(
      this.form,
      h(
        'div.row.between',
        h('h2', this.name),
        h(
          'button',
          { onclick: () => pickDialog('Host crystal', m => go('defects?m=' + m.id)) },
          'Change the crystal',
        ),
      ),
      seg(
        KINDS,
        q.kind,
        kind => {
          q.kind = kind;
          this.drawForm();
          this.build();
        },
        'Kind of defect',
      ),
      h(
        'div.fields',
        q.kind === 'interstitial' ? this.voidField() : this.siteField(),
        q.kind !== 'vacancy' && this.elementField(dopants),
        numField(
          'Supercell edge (Å)',
          q.length,
          v => v >= 4 && this.set({ length: v }),
          { min: 5, step: 1 },
          'At least this long',
        ),
      ),
    );
    if (q.kind === 'interstitial' && !this.voids) guard(() => this.findVoids())();
  }
  siteField() {
    const { q } = this;
    const name = s => `${s.element} (${s.count === 1 ? 'one' : `${s.count} alike`} in the cell)`;
    const choose = v => {
      Object.assign(q, { index: +v, element: null });
      this.drawForm();
      this.build();
    };
    return field(
      'Site',
      select(
        this.sites.map(s => [s.index, name(s)]),
        q.index,
        choose,
      ),
    );
  }
  voidField() {
    const { voids } = this;
    return h(
      'div.f',
      h('span', 'Place'),
      voids
        ? select(
            voids.map((x, i) => [i, `${i + 1}: ${x.neighbours.replace(/ A$/, ' Å')}`]),
            this.q.void || 0,
            v => this.set({ void: +v, pos: voids[+v].pos }),
          )
        : h('span.muted.small', 'Looking for empty places…'),
    );
  }
  async findVoids() {
    this.voids = (await api('tools/voids', { structure: this.host.structure })).sites;
    if (!this.voids.length) {
      clear(this.out, h('div.msg.warn', 'This crystal has no hole that is large enough for an extra atom.'));
      return;
    }
    Object.assign(this.q, { void: 0, pos: this.voids[0].pos });
    this.drawForm();
    this.build();
  }
  elementField(dopants) {
    const typed = h('input', {
      value: this.q.element || '',
      maxlength: 2,
      size: 4,
      'aria-label': 'Element',
      style: { width: '74px' },
      oninput: () => {
        const element = typed.value.trim();
        if (/^[A-Z][a-z]?$/.test(element)) this.set({ element });
      },
    });
    const suggest = element => () => {
      typed.value = element;
      this.set({ element });
    };
    return h(
      'div.f',
      h('span', 'New element'),
      h(
        'div.row',
        typed,
        h(
          'div.chips',
          dopants.map(e => h('button.chip', { type: 'button', onclick: suggest(e) }, e)),
        ),
      ),
    );
  }

  /* ---- the answer */
  async ask() {
    const { q, host, rec } = this;
    const d = await api('tools/defect', { ...q, structure: host.structure, conventional: false });
    const x = d.extra;
    const name = `${this.name}: ${x.title}`;
    const caption =
      q.kind === 'vacancy'
        ? 'The missing atom leaves an empty place.'
        : 'The orange atom is the foreign one.';
    return h(
      'div.grid.view',
      h('div', defectPicture(d), h('p.muted.small', { style: { marginTop: '8px' } }, caption)),
      h(
        'div.gap',
        h('h2', sentenceCase(x.title)),
        items([
          { label: 'Supercell', value: ATOMS(d.info.natoms) },
          {
            label: 'Charge states to calculate',
            value: x.charges.map(c => (c > 0 ? '+' + c : fmt(c))).join(', '),
          },
        ]),
        d.info.natoms > 130 &&
          h('div.msg.warn', 'A cell this big, in several charge states, takes many hours on a desktop.'),
        h(
          'div.row',
          h(
            'button.primary',
            { onclick: () => compute('defect', d, name, x, rec.gap_exp) },
            'Calculate the levels',
          ),
          h('button', { onclick: () => compute('scf', d, name) }, 'Another question about this cell'),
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
          more('What the calculation does', 'and how far to trust it', methodInWords),
        ),
      ),
    );
  }
}
const methodInWords = () =>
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
  );

/* the cell with the foreign atom in colour and the others pale */
function defectPicture(d) {
  const v = viewer(d.view, { height: 400 });
  const at = nearest(d.structure, d.extra.site);
  if (at != null) {
    v.mark.add(at);
    v.faded = true;
    v.build();
  }
  return v.el;
}
/* the atom at a place, given in fractions of the cell; null where none is within 0.4 Å */
function nearest({ atoms, cell }, site) {
  let best = [0.4, null];
  atoms.forEach(([, ...at], i) => {
    const away = at.slice(0, 3).map((x, k) => x - site[k]);
    const far = V.len(
      V.frac(
        away.map(x => x - Math.round(x)),
        cell,
      ),
    );
    if (far < best[0]) best = [far, i];
  });
  return best[1];
}
