/* A quantum dot cut out of a crystal, alone or set into a film: how wide it is; shape, centre and surface are one click away (dots.py). */
import { api, later } from './api.js';
import { guard, into, save, toast } from './dialogs.js';
import { clear, h } from './dom.js';
import { check, field, numField, seg, select, slider } from './fields.js';
import { pickDialog } from './picker.js';
import { items, more } from './pieces.js';
import { cellOf, compute, nameOf } from './places.js';
import { go } from './route.js';
import { S } from './state.js';
import { ATOMS, chem, fmt } from './text.js';
import { viewer } from './viewer.js';

const FILMS = [
  ['single', 'One dot'],
  ['square', 'Square film'],
  ['hexagonal', 'Hexagonal film'],
];
const CLOSINGS = [
  ['auto', 'Suggested'],
  ['H', 'Hydrogen'],
  ['F', 'Fluorine'],
  ['Cl', 'Chlorine'],
  ['Br', 'Bromine'],
  ['I', 'Iodine'],
  ['none', 'Nothing'],
];
const COVERS = [
  ['auto', 'Suggested'],
  ['least', 'As few as the electrons need'],
  ['full', 'As many as fit'],
];
const START = {
  width: 12,
  film: 'single',
  space: 0,
  joined: false,
  cells: 3,
  shape: 'sphere',
  centre: '',
  closing: 'auto',
  cover: 'auto',
  up: '0 0 1',
  turn: 0,
  vacuum: 6,
  layer: true,
};
const whole = text =>
  text
    .trim()
    .split(/[\s,]+/)
    .map(Number);

/* q, kept in S.mem.dot: what is asked for */
class DotBuilder {
  constructor(id) {
    this.q = S.mem.dot = S.mem.dot || { ...START };
    const { q } = this;
    const known = x => x && (x.startsWith('job:') || S.boot.materials.some(m => m.id === x));
    if (known(id) && q.asked !== id) Object.assign(q, { id, asked: id, shape: 'sphere', centre: '' });
    if (!known(q.id)) q.id = 'cur-Si-diamond';
    if (!known(q.id)) q.id = S.boot.materials[0].id;
    this.out = h('div');
    this.film = h('div');
    this.details = h('div'); // what can be chosen depends on the crystal: drawn with the first answer
    this.build = later(() => into(this.out, () => this.ask()), 300);
    this.el = h('div', this.form(), h('div', { style: { marginTop: '28px' } }, this.out));
    this.drawFilm();
    this.build();
  }
  set(change) {
    Object.assign(this.q, change);
    this.build();
  }

  /* ---- the form */
  form() {
    const { q } = this;
    const width = h('b.num', `${fmt(q.width, 3)} Å`);
    const widen = v => {
      clear(width, `${fmt(v, 3)} Å`);
      this.set({ width: v });
    };
    const arrange = film => {
      q.film = film;
      this.drawFilm();
      this.build();
    };
    return h(
      'div.panel.gap',
      h(
        'div.row.between',
        h('h2', nameOf(q.id)),
        h(
          'button',
          { onclick: () => pickDialog('Crystal', m => go('interfaces?dot=' + m.id)) },
          'Change the material',
        ),
      ),
      h(
        'div.fields',
        h(
          'label.f',
          h('div.row.between', 'Width', width),
          slider(q.width, widen, { min: 6, max: 30, step: 0.5, 'aria-label': 'Width' }),
        ),
      ),
      seg(FILMS, q.film, arrange, 'Arrangement'),
      this.film,
      this.details,
    );
  }
  drawFilm() {
    const { q } = this;
    const grow = joined => {
      q.joined = joined;
      this.drawFilm();
      this.build();
    };
    const distance = () =>
      q.joined
        ? numField(
            'Cells from dot to dot',
            q.cells,
            v => v >= 1 && Number.isInteger(v) && this.set({ cells: v }),
            { min: 1, step: 1 },
            'Fewer cells, or wider dots, make wider necks between them.',
          )
        : numField('Space between dots (Å)', q.space, v => v != null && v >= -1 && this.set({ space: v }), {
            step: 0.5,
            min: 0,
          });
    clear(
      this.film,
      q.film !== 'single' &&
        h(
          'div.gap',
          h('div.fields', distance()),
          check(
            'Let the dots grow together',
            q.joined,
            grow,
            'Neighbours share one crystal and touch through necks of it. For crystals with a rectangular cell.',
          ),
        ),
    );
  }
  drawDetails(choices) {
    clear(
      this.details,
      more('Shape, centre and surface', 'what the dot is cut out of and what closes it', () =>
        this.detailFields(choices),
      ),
    );
  }
  detailFields({ shapes, centres, layered }) {
    const { q } = this;
    const point = e => {
      const v = whole(e.target.value);
      if (v.length !== 3 || !v.every(Number.isInteger) || !v.some(Boolean))
        toast('Three whole numbers, not all zero, for example 1 1 1');
      else this.set({ up: e.target.value });
    };
    return h(
      'div.gap',
      layered &&
        check(
          'Only one layer',
          q.layer,
          layer => this.set({ shape: 'sphere', layer }),
          'A flake instead of a grain of several layers.',
        ),
      h(
        'div.fields',
        field(
          'Shape',
          select(
            shapes.map(s => [s.id, s.name]),
            q.shape,
            shape => this.set({ shape }),
          ),
          'All shapes hold as many atoms as a sphere of this width.',
        ),
        field(
          'Centre',
          select([['', 'Suggested'], ...centres.map((c, n) => [n, c])], q.centre, v =>
            this.set({ centre: v === '' ? '' : +v }),
          ),
          'Decides which atoms come out at the surface.',
        ),
        field(
          'On the surface',
          select(CLOSINGS, q.closing, closing => this.set({ closing })),
        ),
        field(
          'How many',
          select(COVERS, q.cover, cover => this.set({ cover })),
        ),
        field(
          'Direction pointing up',
          h('input', { type: 'text', value: q.up, onchange: point }),
          'The plane of the crystal that lies on the ground.',
        ),
        numField('Turned by (degrees)', q.turn, v => v != null && this.set({ turn: v }), { step: 5 }),
        numField('Empty space around it (Å)', q.vacuum, v => v >= 3 && this.set({ vacuum: v }), {
          min: 3,
          step: 1,
        }),
      ),
    );
  }

  /* ---- the answer */
  async ask() {
    const { q } = this;
    const a = await cellOf(q.id);
    const layered = !!a.info.layer_gap_A;
    const { width, film, space, shape, centre, closing, cover, turn, vacuum } = q;
    const d = await api('tools/dots', {
      structure: a.structure,
      layer: layered && q.layer,
      up: whole(q.up),
      cells: q.joined && film !== 'single' ? q.cells : 0,
      gap_exp: a.record && a.record.gap_exp,
      ...{ width, film, space, shape, centre, closing, cover, turn, vacuum },
    });
    this.drawDetails({ ...d, layered });
    return this.result(d);
  }
  result(d) {
    const { info } = d.extra;
    const film = info.film === 'single' ? '' : `, ${info.film} film`;
    const name = `${nameOf(this.q.id)} dot, ${fmt(info.width, 3)} Å${film}`;
    const download = guard(async () => {
      const { text } = await api('tools/export', { structure: d.structure, format: 'cif' });
      save('dot.cif', text);
    });
    return h(
      'div.grid.view',
      h('div', viewer(d.view, { height: 380 }).el),
      h(
        'div.gap',
        h('h2', chem(info.core + info.closing)),
        items(
          [
            { label: 'Size', value: ATOMS(d.info.natoms), note: `${info.inner} of them from the crystal` },
            { label: 'Surface', ...surfaceInWords(info) },
            film && {
              label: 'Distance between dots',
              value: info.period,
              unit: 'A',
              note: info.cells ? 'All dots are part of one crystal' : 'From centre to centre',
            },
          ].filter(Boolean),
        ),
        electronsInWords(info),
        h(
          'div.row',
          h('button.primary', { onclick: () => compute('dots', d, name, d.extra) }, 'Compute this'),
          h('button', { onclick: download }, 'Download CIF'),
        ),
      ),
    );
  }
}
/* info.how: the rule that closed the surface; 'bonds', 'electrons', or neither */
function surfaceInWords({ how, closing }) {
  if (how === 'bonds') return { value: closing ? chem(closing) : 'open', note: 'One atom on every cut bond' };
  if (how !== 'electrons')
    return { value: closing ? chem(closing) : 'open', note: 'Cut bonds stay as they are' };
  return closing
    ? { value: chem(closing), note: 'As many as the electrons need' }
    : { value: 'as cut', note: 'Nothing is needed: all electrons find a place in the atoms' };
}
/* left: electrons too many or too few to fill the bonds; unpaired: those without a partner of the other spin */
const electronsInWords = ({ left, unpaired }) => [
  !!left &&
    h(
      'div.msg.warn',
      `The electrons do not add up: ${Math.abs(left)} too ${left > 0 ? 'many' : 'few'}. Levels will appear in the gap that the size has nothing to do with. Try another centre or another atom for the surface.`,
    ),
  !!unpaired &&
    h(
      'div.msg',
      `${unpaired === 1 ? 'One electron stays' : unpaired + ' electrons stay'} without a partner, so the dot is magnetic. The run treats both spin directions.`,
    ),
];
export const dotBuilder = id => new DotBuilder(id).el;
