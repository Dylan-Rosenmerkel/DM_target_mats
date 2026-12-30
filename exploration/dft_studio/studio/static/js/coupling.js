/* Superconductivity from electrons and phonons: the coupling spectrum, and what a neighbouring material would change. */
import { api, later } from './api.js';
import { chart } from './charts.js';
import { guard } from './dialogs.js';
import { clear, h } from './dom.js';
import { numField } from './fields.js';
import { more, table } from './pieces.js';
import { fmt } from './text.js';

/* superconductivity: which vibrations pair the electrons */
/* how strongly the vibrations of each energy couple to the electrons */
export function couplingCurve(x, id) {
  const { w, a2f } = x.curve;
  return chart({
    series: [{ x: w, y: a2f, area: true }],
    x: { label: 'Energy of the vibration (meV)' },
    y: { label: 'Eliashberg function α²F', zero: true },
    read: 'High where vibrations couple strongly to the electrons at the Fermi level. Low energies count more for the coupling, high energies more for the temperature.',
    file: id + '-a2f',
    height: 260,
  });
}

export function couplingChart(c, x, id) {
  const { w, lam } = x.curve;
  return h(
    'div.gap',
    couplingCurve(x, id),
    h(
      'div.stack',
      more('Where the coupling comes from', 'added up from low to high energy', () =>
        chart({
          series: [{ x: w, y: lam }],
          x: { label: 'Energy of the vibration (meV)' },
          y: { label: 'Coupling λ up to this energy', zero: true },
          read: 'The coupling added up from the left. A steep rise marks the vibrations that do most of the work. The value at the right end is the whole coupling.',
          file: id + '-lambda',
          height: 240,
        }),
      ),
      more('The Coulomb pseudopotential', 'how much the one unknown number matters', () =>
        h(
          'div',
          chart({
            series: [{ x: x.by_mu.map(p => p[0]), y: x.by_mu.map(p => p[1]) }],
            x: { label: 'Coulomb pseudopotential μ*' },
            y: { label: 'Critical temperature (K)', zero: true },
            read: 'The Coulomb pseudopotential stands for the repulsion between the electrons. It is not computed; 0.10 to 0.13 is usual. If the critical temperature has been measured, read off the value that gives it.',
            file: id + '-mu',
            height: 240,
          }),
        ),
      ),
      more('The width of the Fermi surface', 'is the coupling converged?', () =>
        h(
          'div',
          chart({
            series: [
              { name: 'Corrected', x: c.width_eV, y: x.by_width, points: true, line: true },
              x.corrected && {
                name: 'Before the correction',
                x: c.width_eV,
                y: c.direct.map(v => v.lam),
                points: true,
                line: true,
              },
            ].filter(Boolean),
            x: { label: 'Width (eV)' },
            y: { label: 'Coupling λ', zero: true },
            vlines: [{ x: x.width_eV, label: 'used here' }],
            read: `Too narrow a width sees single k-points, too wide a one washes out the Fermi surface. The flat part between them is the answer.${x.corrected ? ' The correction counts the pairs of electrons at the Fermi level again on a much denser grid, following Koretsune and Arita (2017).' : ''}`,
            file: id + '-width',
            height: 240,
          }),
          table(
            [
              'Width (eV)',
              'Coupling λ',
              'Before the correction',
              'Phonon energy (meV)',
              'States per eV',
              'Tc (K), μ* 0.10',
            ],
            x.widths,
            { num: [0, 1, 2, 3, 4, 5] },
          ),
        ),
      ),
      more('Put it next to a polarisable layer', 'resonant antishielding, a what-if', () =>
        neighbourTool(x.spectrum, x, id),
      ),
    ),
  );
}

/* a layer with one resonance next to the superconductor: the published formula against a causal response */
function neighbourTool(spectrum, x, id) {
  const q = { energy: Math.round(x.w_log), strength: 1, damping: 5, high: 1, mu: 0.1, coulomb: 0 };
  const out = h('div.gap');
  const K = v => (v == null ? 'below what can be resolved' : v < 0.01 ? '0 K' : `${fmt(v, 3)} K`);
  const draw = later(
    guard(async () => {
      const a = await api('tools/neighbour', { ...spectrum, ...q });
      const cold = a.causal.eliashberg == null ? `below ${fmt(a.coldest, 2)} K` : K(a.causal.eliashberg);
      clear(
        out,
        table(
          ['', 'Coupling λ', 'Critical temperature'],
          [
            ['Alone', fmt(a.before.lam, 3), K(a.before.eliashberg ?? a.before.allen_dynes)],
            ['Published formula: α²F / |ε(ω)|²', fmt(a.formula.lam, 3), K(a.formula.allen_dynes)],
            ['Causal response: λ(iν) / ε(iν)²', fmt(a.causal.lam, 3), cold],
          ],
          { num: [1, 2] },
        ),
        chart({
          series: [
            { name: 'Alone', x: a.w, y: a.before.a2f, slot: 0 },
            { name: 'Published formula', x: a.w, y: a.formula.a2f, slot: 1 },
            { name: 'Causal response', x: a.w, y: a.causal.a2f, slot: 2 },
          ],
          x: { label: 'Energy (meV)' },
          y: { label: 'α²F' },
          hlines: [{ y: 0 }],
          read: 'The same function as above, alone and with the neighbour next to it. Where a curve goes below zero, the neighbour makes the electrons push each other apart at that energy instead of pairing them.',
          file: id + '-neighbour',
          height: 260,
        }),
      );
    }),
    250,
  );
  const number = (label, key, options, hint) =>
    numField(
      label,
      q[key],
      v => {
        q[key] = v;
        draw();
      },
      options,
      hint,
    );
  draw();
  return h(
    'div.gap',
    h(
      'p',
      'Kempa and Naughton proposed that a superconductor pairs more strongly next to a material whose dielectric function passes through zero, for example a metal-organic framework. This is a hypothesis without experimental proof.',
    ),
    h(
      'div.fields',
      number('Resonance of the layer (meV)', 'energy', { min: 0.1 }),
      number(
        'Its strength',
        'strength',
        { min: 0, step: 0.1 },
        'What it adds to the static dielectric constant.',
      ),
      number('Its damping (meV)', 'damping', { min: 0.01 }),
      number('Coulomb pseudopotential μ*', 'mu', { min: 0, max: 0.3, step: 0.01 }),
      number(
        'Coulomb coupling through the layer',
        'coulomb',
        { min: 0, step: 0.05 },
        'Lets the layer pair electrons by its own vibration. 0 leaves this out; 0.2 to 0.5 is a usual size.',
      ),
    ),
    out,
    more('Why the two results differ', 'the resonance cancels itself', () =>
      h(
        'div.gap',
        h(
          'p',
          'Dividing by |ε|² keeps only the energies where the field is enhanced. Its gain grows without limit as the damping goes to zero, which no real response can do.',
        ),
        h(
          'p',
          'Pairing depends on the interaction at imaginary frequencies. There the dielectric function of a stable layer is a real number of at least 1, with no resonance. Seen at real energies, the enhancement is followed by an equally strong reversal of sign, and what is left is λ/ε(0)².',
        ),
        h(
          'p',
          'What can still help: the layer can pair the electrons through its own vibrations (last field above), and a dielectric function that is negative even for static fields of short wavelength is not excluded by causality. Neither follows from a resonance alone.',
        ),
        h('p.muted.small', 'This is our own derivation, in exploration/physics. It has not been reviewed.'),
      ),
    ),
  );
}
