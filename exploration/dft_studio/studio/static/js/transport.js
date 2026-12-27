/* The page of a transport run: carriers, temperature, direction and the time between collisions are chosen here, and the server answers at once
   from the bands of the run. */
import { api, follower, later } from './api.js';
import { chart } from './charts.js';
import { toast } from './dialogs.js';
import { clear, h } from './dom.js';
import { field, numField, seg, select } from './fields.js';
import { items, more, table } from './pieces.js';
import { fmt } from './text.js';

const QUANTITY = {
  seebeck: ['Seebeck coefficient', () => 'Seebeck coefficient (μV/K)'],
  mobility: ['Mobility', () => 'Mobility (cm²/Vs)', true],
  sigma: ['Conductivity', x => (x.sheet ? 'Conductance of a square sheet (S)' : 'Conductivity (S/cm)'), true],
  power: ['Power factor', () => 'Power factor S²σ (mW/m K²)'],
  kappa: ['Heat carried', () => 'Heat conducted by the electrons (W/m K)'],
  mass: ['Mass', () => 'Mass that sets the mobility (mₑ)'],
};
const READ_TRANSPORT = {
  seebeck:
    'The voltage that one degree of difference drives, read against the number of carriers or the temperature. Negative means that electrons carry the current, positive that holes do. It is large when there are few carriers.',
  mobility:
    'How fast a carrier drifts in a given field. It falls when more vibrations or impurities stand in the way.',
  sigma: 'How well the crystal conducts: the number of carriers times their mobility.',
  power:
    'What counts for making electricity from heat: a large voltage and a good conductor at once. The top of the curve is the best doping.',
  kappa:
    'The heat that the electrons carry along with the current. The vibrations of the atoms carry more on top of it.',
  mass: 'The mass a free particle would need to answer a field as quickly as these carriers do. 1 is a free electron.',
};
/* constants of the material for the estimate: [key, label, hint] */
const CONSTANTS = [
  [
    'stiffness',
    'Stiffness (GPa)',
    'Elastic constant for sound that compresses the crystal; 50 to 200 in most.',
  ],
  [
    'potential',
    'Shift of the band edge (eV)',
    'Per unit of strain, the deformation potential. 5 to 15 is usual.',
  ],
  ['eps_inf', 'Dielectric constant, atoms at rest', 'Optical value.'],
  ['eps_0', 'Dielectric constant, static', 'With the motion of the atoms.'],
  [
    'phonon',
    'Optical vibration (meV)',
    'Highest longitudinal one. Leave empty when all atoms are the same element.',
  ],
  [
    'compensation',
    'Charged impurities per carrier',
    '1 when every impurity gives one carrier; more if donors and acceptors cancel.',
  ],
];
const START = { potential: 9, compensation: 1 };

/* x: the answer of the server about a run. q: the choices that it is asked with; how: where the time between collisions comes from, 'tau' (one
   number) or 'estimate'; shown and along: the curve and its axis */
class TransportView {
  constructor(x, id) {
    this.x = x;
    this.id = id;
    this.known = x.known || {}; // constants of the material from other runs
    const found = Object.entries(this.known).map(([k, v]) => [k, v.value]);
    this.q = {
      T: 300,
      N: x.sheet ? 1e13 : 1e18,
      kind: 'n',
      gap: x.gap,
      tau: 10,
      direction: x.directions[0],
      constants: { ...START, ...Object.fromEntries(found) },
    };
    this.how = 'tau';
    this.shown = 'seebeck';
    this.along = x.metal ? 'temperature' : 'density';
    this.last = x.view;
    this.ask = later(
      follower(
        () => api('tools/transport', this.request()),
        r => {
          if (r.broken) toast(r.broken);
          else this.take(r);
        },
      ),
      300,
    );
    this.curve = h('div');
    this.facts = h('div');
    this.lifetime = h('div.gap');
    this.el = this.build();
    this.drawLifetime();
    this.draw();
  }
  request() {
    const { constants, ...rest } = this.q;
    if (this.how === 'tau') return { id: this.id, ...rest };
    delete rest.tau;
    const { potential, ...c } = constants;
    return { id: this.id, ...rest, material: { ...c, potential_n: potential, potential_p: potential } };
  }
  take(answer) {
    this.last = answer;
    this.draw();
  }
  /* an emptied field: what was there still counts */
  set(key) {
    return v => {
      if (v == null) return;
      this.q[key] = v;
      this.ask();
    };
  }

  /* ---- the answer */
  draw() {
    clear(this.curve, this.curveChart());
    if (!this.last.here)
      clear(
        this.facts,
        h(
          'div.msg.warn',
          'So many carriers fill the bands beyond the energies that were kept. Choose fewer.',
        ),
      );
    else if (!this.x.metal || this.last !== this.x.view) clear(this.facts, this.numbers()); // else the same numbers stand above
  }
  curveChart() {
    const { x, q, last, along, shown } = this;
    const s = last[along];
    const y = s[shown];
    if (!y) return h('p.muted', 'Not defined for a single layer.');
    const heat = along === 'temperature';
    const [, label, log] = QUANTITY[shown];
    const who = q.kind === 'n' ? 'electrons' : 'holes';
    return chart({
      series: [{ x: s.x, y }],
      x: { label: heat ? 'Temperature (K)' : `Free ${who} per ${x.sheet ? 'cm²' : 'cm³'}`, log: !heat },
      y: { label: label(x), log: !!log && y.every(v => v == null || v > 0) },
      vlines: [{ x: heat ? last.T : last.N }],
      hlines: shown === 'seebeck' ? [{ y: 0 }] : [],
      read: READ_TRANSPORT[shown],
      file: `${this.id}-${shown}`,
      height: 290,
    });
  }
  numbers() {
    const { x, q, how } = this;
    const { mobility, sigma, seebeck, tau, limits } = this.last.here;
    const given = how === 'tau' && `for a collision every ${fmt(q.tau, 3)} fs`;
    const rows = [
      mobility && ['Mobility', mobility[q.kind], 'cm²/Vs', given],
      ['Conductivity', sigma, x.sheet ? 'S, square sheet' : 'S/cm', given],
      ['Seebeck coefficient', seebeck, 'μV/K'],
      how === 'estimate' && ['Time between collisions', tau, 'fs'],
    ];
    return [
      items(
        rows
          .filter(Boolean)
          .map(([label, v, unit, note]) => ({ label, value: +v.toPrecision(3), unit, note })),
      ),
      limits &&
        table(
          ['What stops the carriers', 'Mobility if only this did (cm²/Vs)'],
          Object.entries(limits).map(([k, v]) => [LIMIT[k], fmt(v, 2)]),
          { num: [1] },
        ),
    ];
  }

  /* ---- the choices */
  build() {
    const { x } = this;
    const closed = x.metal || x.sheet; // no estimate for metals and layers
    return h(
      'div.gap',
      this.carrierFields(),
      this.facts,
      this.curveFields(),
      this.curve,
      more('Time between collisions', this.lifetimeHint(), () =>
        h(
          'div.gap',
          h(
            'p',
            'The bands do not say how often a carrier is thrown off course. ',
            LIFETIME[x.metal ? 'metal' : 'other'],
          ),
          !closed && this.sourceField(),
          this.lifetime,
        ),
      ),
      !closed && more('For a detector', 'the numbers CCDarkSens asks for', () => this.card()),
    );
  }
  carrierFields() {
    const { x, q } = this;
    const kinds = [
      ['n', 'Electrons'],
      ['p', 'Holes'],
    ];
    const per = x.sheet ? 'cm²' : 'cm³';
    return h(
      'div.fields',
      !x.metal && field('Carriers', seg(kinds, q.kind, this.set('kind'), 'Carriers')),
      !x.metal && numField(`How many, per ${per}`, short(q.N), this.set('N'), { min: 0 }),
      numField('Temperature (K)', q.T, this.set('T'), { min: 10, max: 1500 }),
      x.directions.length > 1 && field('Direction', select(x.directions, q.direction, this.set('direction'))),
    );
  }
  curveFields() {
    const { x } = this;
    const choices = Object.keys(QUANTITY).filter(k => !x.metal || !['mobility', 'mass'].includes(k));
    const axes = [
      ['density', 'By carriers'],
      ['temperature', 'By temperature'],
    ];
    const change = key => v => {
      this[key] = v;
      this.draw();
    };
    return h(
      'div.row',
      select(
        choices.map(k => [k, QUANTITY[k][0]]),
        this.shown,
        change('shown'),
        { 'aria-label': 'Quantity', style: { width: 'auto' } },
      ),
      !x.metal && seg(axes, this.along, change('along'), 'Horizontal axis'),
    );
  }
  lifetimeHint() {
    if (this.x.metal || this.x.sheet) return `${this.q.tau} fs unless you know better`;
    const mine = Object.keys(this.known).some(k => k !== 'eps_inf');
    return `choose it, or estimate it${mine ? ' from your other runs' : ''}`;
  }
  sourceField() {
    const sources = [
      ['tau', 'One number'],
      ['estimate', 'Estimate it'],
    ];
    const change = how => {
      this.how = how;
      this.drawLifetime();
      this.ask();
    };
    return seg(sources, this.how, change, 'Source of the lifetime');
  }
  drawLifetime() {
    const { x, q, known } = this;
    const gap =
      !x.metal &&
      numField(
        'Gap (eV)',
        +q.gap.toPrecision(4),
        this.set('gap'),
        { min: 0 },
        'Decides how many carriers heat alone sets free.',
      );
    if (this.how === 'tau') {
      const usual = x.metal
        ? 'Around 10 in good metals at room temperature.'
        : '10 in poor, 100 and more in good semiconductors.';
      const tau = numField('Time between collisions (fs)', q.tau, this.set('tau'), { min: 0.01 }, usual);
      clear(this.lifetime, h('div.fields', gap, tau));
      return;
    }
    const constant = ([key, label, hint]) =>
      numField(
        label,
        q.constants[key],
        v => {
          q.constants[key] = v;
          this.ask();
        },
        { min: 0 },
        known[key]
          ? h('span.hint', 'From ', h('a', { href: '#/run/' + known[key].run }, 'your run'), '.')
          : hint,
      );
    clear(
      this.lifetime,
      h('div.fields', gap, CONSTANTS.map(constant)),
      h(
        'p.muted.small',
        'Textbook formulas with one band and one kind of valley: expect the right size and the right trend, within a factor of two or three.',
      ),
    );
  }
  /* what src/dmtargets/transport.py wants to know about the material */
  card() {
    const { x, q, last } = this;
    const { eps_0 } = q.constants;
    const who = q.kind === 'n' ? 'electrons' : 'holes';
    const lines = [
      `Eg_eV = ${fmt(q.gap, 4)}`,
      `m_dos_e = ${x.dos_mass.n.toFixed(3)}`,
      `m_dos_h = ${x.dos_mass.p.toFixed(3)}`,
      last.here && `mu_cm2Vs = ${Math.round(last.here.mobility[q.kind])}   # ${who}, ${last.T} K`,
      eps_0 && `eps_r = ${eps_0}`,
    ];
    return h(
      'div.gap',
      h(
        'p',
        'Entries of a TransportCard (src/dmtargets/transport.py). The masses give the number of thermal carriers and so the dark current; the mobility follows the choices above.',
      ),
      h('pre', lines.filter(Boolean).join('\n')),
    );
  }
}
export const transportView = (x, id) => new TransportView(x, id).el;
const short = v => v.toExponential().replace('+', ''); // 1e18, the way people type it
const LIMIT = {
  acoustic: 'Sound waves',
  polar: 'Optical vibrations of charged atoms',
  impurities: 'Charged impurities',
};
const LIFETIME = {
  metal: 'From a measured resistivity you get it by comparing with the value above.',
  other: 'Masses and the number of carriers do not depend on it.',
};
