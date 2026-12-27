/* Two calculators with the numbers of a semiconductor: the bands across a real junction, and the carriers that doping gives. */
import { api, later } from './api.js';
import { chart } from './charts.js';
import { into } from './dialogs.js';
import { h } from './dom.js';
import { numField, sciField } from './fields.js';
import { items } from './pieces.js';
import { S } from './state.js';

/* macroscopic junction: Poisson equation with the user's numbers */
export function bandBending() {
  const d = (S.mem.bend = S.mem.bend || {
    A: { gap: 1.42, chi: 4.07, me: 0.067, mh: 0.5, eps: 12.9, doping: 1e17 },
    B: { gap: 1.8, chi: 3.74, me: 0.09, mh: 0.55, eps: 12, doping: -5e16 },
    T: 300,
  });
  const out = h('div');
  const run = later(
    () =>
      into(out, async () => {
        const j = await api('tools/junction', d);
        const z = [...j.A.z, null, ...j.B.z];
        const two = k => [...j.A[k], null, ...j.B[k]];
        return h(
          'div.gap',
          chart({
            series: [
              { name: 'Conduction band', x: z, y: two('Ec'), slot: 1 },
              { name: 'Valence band', x: z, y: two('Ev'), slot: 0 },
            ],
            x: { label: 'Distance from the junction (nm)' },
            y: { label: 'Energy from the Fermi level (eV)' },
            hlines: [{ y: 0, label: 'Fermi level' }],
            read: 'The highest filled and the lowest empty energy on the way through the junction. Electrons roll down the upper line, holes float up the lower one. The bent region near the middle is where the built-in field is.',
            file: 'band-bending',
            height: 320,
          }),
          items([
            { label: 'Total bending', value: Math.abs(j.bending_eV), unit: 'eV' },
            { label: 'Bent region, left', value: j.width_A_nm, unit: 'nm' },
            { label: 'Bent region, right', value: j.width_B_nm, unit: 'nm' },
            { label: 'Conduction step', value: j.dEc, unit: 'eV' },
            { label: 'Valence step', value: j.dEv, unit: 'eV' },
          ]),
          !j.converged && h('div.msg.warn', 'The solver did not settle. Try less extreme doping.'),
        );
      }),
    400,
  );
  const side = (k, t) =>
    h(
      'div',
      h('h3', t),
      h(
        'div.fields',
        { style: { marginTop: '8px' } },
        [
          ['gap', 'Gap (eV)'],
          ['chi', 'Electron affinity (eV)'],
          ['me', 'Electron mass'],
          ['mh', 'Hole mass'],
          ['eps', 'Dielectric constant'],
        ].map(([p, l]) =>
          numField(
            l,
            d[k][p],
            v => {
              if (v != null) {
                d[k][p] = v;
                run();
              }
            },
            { step: 0.01 },
          ),
        ),
        sciField(
          'Doping (cm⁻³)',
          d[k].doping,
          v => {
            d[k].doping = v;
            run();
          },
          'Positive: donors. Negative: acceptors',
        ),
      ),
    );
  run();
  return h(
    'div.gap',
    h('div.grid.g2', side('A', 'Left'), side('B', 'Right')),
    out,
    h(
      'p.muted.small',
      'To use a computed offset, change the electron affinity of one side until the conduction step matches it. One-dimensional Poisson equation with Fermi-Dirac carriers; no interface charge.',
    ),
  );
}

/* free carriers against temperature. rec: a material whose gap to begin with */
export function carrierBox(rec = {}) {
  const old = S.mem.carriers;
  const d = (S.mem.carriers = {
    gap: 1.17,
    me: 0.32,
    valleys: 6,
    mh: 0.55,
    eps: 11.7,
    Nd: 1e16,
    Na: 0,
    Ed: 0.045,
    Ea: 0.045,
    Tmin: 10,
    Tmax: 1000,
    ...old,
    of: rec.id,
    ...(rec.gap_exp && (!old || old.of !== rec.id) && { gap: rec.gap_exp }), // another crystal brings its own gap
  });
  const out = h('div');
  const run = later(
    () =>
      into(out, async () => {
        const c = await api('tools/carriers', d);
        const pos = L => L.map(x => (x > 1 ? x : null));
        const mott = d.Nd > c.mott_n || d.Na > c.mott_p;
        return h(
          'div.gap',
          h(
            'div.grid.g2',
            chart({
              series: [
                { name: 'Electrons', x: c.T, y: pos(c.n) },
                { name: 'Holes', x: c.T, y: pos(c.p), slot: 1 },
                { name: 'Pure crystal', x: c.T, y: pos(c.ni), slot: 2, dash: '5 4' },
              ],
              x: { label: 'Temperature (K)', log: true },
              y: { label: 'Carriers per cm³', log: true, span: 16 },
              read: 'Free electrons and holes at each temperature. At low temperature they stay on their donors. In the flat part every donor has given its electron. At high temperature the crystal makes its own pairs, and all lines meet.',
              file: 'carriers',
              height: 290,
            }),
            chart({
              series: [{ x: c.T, y: c.Ef }],
              x: { label: 'Temperature (K)', log: true },
              y: { label: 'Fermi level above the valence band (eV)', lim: [-0.05, c.gap + 0.05] },
              hlines: [
                { y: 0, label: 'valence band' },
                { y: c.gap, label: 'conduction band' },
              ],
              read: 'Where the Fermi level lies between the two bands. Close to the conduction band the crystal conducts by electrons, close to the valence band by holes. With heat it moves to the middle.',
              file: 'fermi-level',
              height: 290,
            }),
          ),
          items([
            { label: 'Size of a donor state', value: c.bohr_n, unit: 'A', note: 'effective Bohr radius' },
            { label: 'Size of an acceptor state', value: c.bohr_p, unit: 'A' },
            { label: 'Turns metallic above', value: c.mott_n, unit: 'cm^-3', note: 'donors, Mott criterion' },
          ]),
          mott &&
            h(
              'div.msg.warn',
              'Above the Mott density the dopant states merge into a band: the crystal conducts at any temperature and freeze-out as drawn does not happen.',
            ),
        );
      }),
    350,
  );
  const n = (k, l, step) =>
    numField(
      l,
      d[k],
      v => {
        d[k] = v ?? '';
        run();
      },
      { step },
    );
  run();
  return h(
    'div.gap',
    h(
      'div.fields',
      n('gap', 'Gap (eV)', 0.01),
      n('me', 'Electron mass, one valley', 0.01),
      n('valleys', 'Conduction valleys', 1),
      n('mh', 'Hole mass', 0.01),
      n('eps', 'Dielectric constant', 0.1),
      sciField('Donors (cm⁻³)', d.Nd, v => {
        d.Nd = v;
        run();
      }),
      n('Ed', 'Donor depth (eV)', 0.001),
      sciField('Acceptors (cm⁻³)', d.Na, v => {
        d.Na = v;
        run();
      }),
      n('Ea', 'Acceptor depth (eV)', 0.001),
    ),
    out,
    h(
      'p.muted.small',
      'The starting values are for silicon, whose conduction band has six equal valleys (germanium 4, GaAs 1). An empty depth uses 13.6 eV × mass / ε².',
    ),
  );
}
