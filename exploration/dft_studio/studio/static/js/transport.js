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

export function transportView(x, id) {
  const known = x.known || {};
  const mine = Object.keys(known).some(k => k !== 'eps_inf') && ' from your other runs';
  const q = {
    T: 300,
    N: x.sheet ? 1e13 : 1e18,
    kind: 'n',
    gap: x.gap,
    tau: 10,
    direction: x.directions[0],
    constants: { ...START, ...Object.fromEntries(Object.entries(known).map(([k, v]) => [k, v.value])) },
  };
  let how = 'tau';
  let shown = 'seebeck';
  let along = x.metal ? 'temperature' : 'density';
  let last = x.view;
  const box = h('div');
  const facts = h('div');
  const choices = Object.keys(QUANTITY).filter(k => !x.metal || !['mobility', 'mass'].includes(k));

  const draw = () => {
    const s = last[along];
    const [, label, log] = QUANTITY[shown];
    const per = x.sheet ? 'cm²' : 'cm³';
    const who = q.kind === 'n' ? 'electrons' : 'holes';
    clear(
      box,
      s[shown]
        ? chart({
            series: [{ x: s.x, y: s[shown] }],
            x: {
              label: along === 'temperature' ? 'Temperature (K)' : `Free ${who} per ${per}`,
              log: along === 'density',
            },
            y: { label: label(x), log: !!log && s[shown].every(v => v == null || v > 0) },
            vlines: [{ x: along === 'temperature' ? last.T : last.N }],
            hlines: shown === 'seebeck' ? [{ y: 0 }] : [],
            read: READ_TRANSPORT[shown],
            file: `${id}-${shown}`,
            height: 290,
          })
        : h('p.muted', 'Not defined for a single layer.'),
    );
    const here = last.here;
    if (!here) {
      clear(
        facts,
        h(
          'div.msg.warn',
          'So many carriers fill the bands beyond the energies that were kept. Choose fewer.',
        ),
      );
      return;
    }
    if (x.metal && last === x.view) return; // the same numbers stand above
    const rows = [];
    const given = how === 'tau' && `for a collision every ${fmt(q.tau, 3)} fs`;
    if (here.mobility) rows.push(['Mobility', here.mobility[q.kind], 'cm²/Vs', given]);
    rows.push(['Conductivity', here.sigma, x.sheet ? 'S, square sheet' : 'S/cm', given]);
    rows.push(['Seebeck coefficient', here.seebeck, 'μV/K']);
    if (how === 'estimate') rows.push(['Time between collisions', here.tau, 'fs']);
    clear(
      facts,
      items(rows.map(([a, v, u, note]) => ({ label: a, value: +v.toPrecision(3), unit: u, note }))),
      here.limits &&
        table(
          ['What stops the carriers', 'Mobility if only this did (cm²/Vs)'],
          Object.entries(here.limits).map(([k, v]) => [LIMIT[k], fmt(v, 2)]),
          { num: [1] },
        ),
    );
  };
  const answer = follower(
    () => {
      const { constants, ...rest } = q;
      if (how === 'estimate') {
        const { potential, ...c } = constants;
        rest.material = { ...c, potential_n: potential, potential_p: potential };
        delete rest.tau;
      }
      return api('tools/transport', { id, ...rest });
    },
    r => {
      if (r.broken) return toast(r.broken);
      last = r;
      return draw();
    },
  );
  const ask = later(answer, 300);
  const set = k => v => {
    if (v == null) return; // an emptied field: what was there still counts
    q[k] = v;
    ask();
  };
  const inputs = h('div.gap');
  const gap =
    !x.metal &&
    numField(
      'Gap (eV)',
      +q.gap.toPrecision(4),
      set('gap'),
      { min: 0 },
      'Decides how many carriers heat alone sets free.',
    );
  const fields = () =>
    clear(
      inputs,
      how === 'tau'
        ? h(
            'div.fields',
            gap,
            numField(
              'Time between collisions (fs)',
              q.tau,
              set('tau'),
              { min: 0.01 },
              x.metal
                ? 'Around 10 in good metals at room temperature.'
                : '10 in poor, 100 and more in good semiconductors.',
            ),
          )
        : [
            h(
              'div.fields',
              gap,
              CONSTANTS.map(([k, label, hint]) =>
                numField(
                  label,
                  q.constants[k],
                  v => {
                    q.constants[k] = v;
                    ask();
                  },
                  { min: 0 },
                  known[k]
                    ? h('span.hint', 'From ', h('a', { href: '#/run/' + known[k].run }, 'your run'), '.')
                    : hint,
                ),
              ),
            ),
            h(
              'p.muted.small',
              'Textbook formulas with one band and one kind of valley: expect the right size and the right trend, within a factor of two or three.',
            ),
          ],
    );
  fields();
  draw();
  const pickX = seg(
    [
      ['density', 'By carriers'],
      ['temperature', 'By temperature'],
    ],
    along,
    v => {
      along = v;
      draw();
    },
    'Horizontal axis',
  );
  return h(
    'div.gap',
    h(
      'div.fields',
      !x.metal &&
        field(
          'Carriers',
          seg(
            [
              ['n', 'Electrons'],
              ['p', 'Holes'],
            ],
            q.kind,
            set('kind'),
            'Carriers',
          ),
        ),
      !x.metal && numField(`How many, per ${x.sheet ? 'cm²' : 'cm³'}`, short(q.N), set('N'), { min: 0 }),
      numField('Temperature (K)', q.T, set('T'), { min: 10, max: 1500 }),
      x.directions.length > 1 && field('Direction', select(x.directions, q.direction, set('direction'))),
    ),
    facts,
    h(
      'div.row',
      select(
        choices.map(k => [k, QUANTITY[k][0]]),
        shown,
        v => {
          shown = v;
          draw();
        },
        { 'aria-label': 'Quantity', style: { width: 'auto' } },
      ),
      !x.metal && pickX,
    ),
    box,
    more(
      'Time between collisions',
      x.metal || x.sheet ? `${q.tau} fs unless you know better` : `choose it, or estimate it${mine || ''}`,
      () =>
        h(
          'div.gap',
          h(
            'p',
            'The bands do not say how often a carrier is thrown off course. ',
            LIFETIME[x.metal ? 'metal' : 'other'],
          ),
          !x.metal &&
            !x.sheet &&
            seg(
              [
                ['tau', 'One number'],
                ['estimate', 'Estimate it'],
              ],
              how,
              v => {
                how = v;
                fields();
                ask();
              },
              'Source of the lifetime',
            ),
          inputs,
        ),
    ),
    !x.metal &&
      !x.sheet &&
      more('For a detector', 'the numbers CCDarkSens asks for', () =>
        h(
          'div.gap',
          h(
            'p',
            'Entries of a TransportCard (src/dmtargets/transport.py). The masses give the number of thermal carriers and so the dark current; the mobility follows the choices above.',
          ),
          h(
            'pre',
            [
              `Eg_eV = ${fmt(q.gap, 4)}`,
              `m_dos_e = ${x.dos_mass.n.toFixed(3)}`,
              `m_dos_h = ${x.dos_mass.p.toFixed(3)}`,
              last.here &&
                `mu_cm2Vs = ${Math.round(last.here.mobility[q.kind])}   # ${q.kind === 'n' ? 'electrons' : 'holes'}, ${last.T} K`,
              q.constants.eps_0 && `eps_r = ${q.constants.eps_0}`,
            ]
              .filter(Boolean)
              .join('\n'),
          ),
        ),
      ),
  );
}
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
