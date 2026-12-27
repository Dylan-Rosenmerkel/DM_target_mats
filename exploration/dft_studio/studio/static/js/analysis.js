/* What can be read off a crystal without a calculation: its atoms, the lines of a powder, the Brillouin zone, bands from empirical potentials, empty
   space, and files for other programs. `c` is the answer of the server about a crystal: {structure, info, sites, …}. */
import { api } from './api.js';
import { bandChart } from './bands.js';
import { chart } from './charts.js';
import { guard, into, save } from './dialogs.js';
import { h } from './dom.js';
import { select } from './fields.js';
import { items, table } from './pieces.js';
import { ang, fmt } from './text.js';
import { bzView } from './viewer.js';

export const atomsTable = c =>
  h(
    'div',
    h(
      'p.muted.small',
      'Positions are fractions of the cell vectors. Atoms on the same line are equivalent by symmetry.',
    ),
    table(
      ['Element', 'Equivalent atoms', 'x', 'y', 'z'],
      c.sites.map(s => {
        const [element, ...at] = c.structure.atoms[s.index];
        return [element, s.count, ...at.slice(0, 3).map(v => v.toFixed(5))];
      }),
      { num: [1, 2, 3, 4], scroll: true },
    ),
  );

/* ---- powder pattern */
const RADIATION = [
  ['1.5406', 'Cu Kα₁ (1.5406 Å)'],
  ['0.7093', 'Mo Kα₁ (0.7093 Å)'],
  ['1.7889', 'Co Kα₁ (1.7889 Å)'],
  ['1.0', 'Synchrotron, 1.0 Å'],
  ['n1.5406', 'Neutrons, 1.54 Å'],
  ['n2.4', 'Neutrons, 2.4 Å'],
];
/* the peaks {tt: angle, I} as a machine draws them: Lorentzians with a half width at half maximum of 0.11 degrees */
function pattern(peaks) {
  const x = [];
  const y = [];
  for (let t = 5; t <= 90; t += 0.05) {
    x.push(+t.toFixed(2));
    let s = 0;
    for (const q of peaks) {
      const u = (t - q.tt) / 0.11;
      if (Math.abs(u) < 30) s += q.I / (1 + u * u);
    }
    y.push(s);
  }
  return { x, y };
}
function patternChart(peaks, neutrons) {
  const machine = neutrons ? 'a neutron diffractometer' : 'an X-ray machine';
  const more = neutrons
    ? ' Neutrons see the nuclei: light elements such as hydrogen and oxygen stand out as much as heavy ones.'
    : '';
  const strongest = [...peaks].sort((a, b) => b.I - a.I).slice(0, 7);
  return chart({
    title: 'Powder pattern',
    read: `What ${machine} records from a powder of this crystal. Each peak belongs to one family of planes, named by the three numbers above it. Compare the positions with a measurement to see whether it is the same crystal.${more}`,
    file: neutrons ? 'neutron-pattern' : 'xrd',
    height: 270,
    x: { label: 'Diffraction angle 2θ (degrees)', lim: [5, 90] },
    y: { label: 'Intensity (strongest = 100)', zero: true },
    series: [{ ...pattern(peaks), width: 1.5 }],
    texts: strongest.map(q => ({ x: q.tt, y: q.I, text: q.hkl, dy: -6 })),
  });
}
const linesTable = peaks =>
  h(
    'details.more',
    h('summary', 'Lines'),
    h(
      'div.body',
      table(
        ['Plane', '2θ (°)', 'Spacing (Å)', 'Intensity', 'Equivalent planes'],
        peaks
          .filter(q => q.I > 0.3)
          .map(q => [q.hkl, q.tt.toFixed(3), q.d.toFixed(4), q.I.toFixed(1), q.mult]),
        { num: [1, 2, 3, 4], scroll: true },
      ),
    ),
  );
export function powderPattern(c) {
  const out = h('div');
  /* choice: a wavelength in Å, with an n in front for neutrons */
  const show = choice =>
    into(out, async () => {
      const neutrons = choice[0] === 'n';
      const { peaks } = await api('tools/xrd', {
        structure: c.structure,
        wavelength: +choice.replace('n', ''),
        probe: neutrons ? 'neutrons' : 'x',
      });
      return h('div', patternChart(peaks, neutrons), linesTable(peaks));
    });
  const [usual] = RADIATION[0];
  show(usual);
  return h(
    'div',
    h(
      'div.row',
      { style: { marginBottom: '8px' } },
      h('span.small.muted', 'Radiation'),
      select(RADIATION, usual, show, { style: 'width:auto' }),
    ),
    out,
    h(
      'p.muted.tiny',
      'Kinematic theory, atoms at rest; neutral-atom form factors for X-rays, scattering lengths of the natural elements for neutrons. Line positions depend only on the cell; heights are approximate.',
    ),
  );
}

/* ---- momenta and bands */
export async function zoneAndPath(c) {
  const b = await api('tools/bz', { structure: c.structure });
  const path = (b.path || '').replace(/G/g, 'Γ').replace(/,/g, ' | ');
  return h(
    'div.grid.g2',
    h('div', bzView(b).el, h('p.muted.tiny', 'Orange: the path along which bands are drawn.')),
    h(
      'div',
      h('p.small', `Lattice: ${b.lattice || 'general'}. Path: ${path}`),
      table(
        ['Point', 'Fractions of the reciprocal vectors'],
        Object.entries(b.frac || {}).map(([k, v]) => [k === 'G' ? 'Γ' : k, v.map(x => fmt(x, 4)).join('  ')]),
        { scroll: true },
      ),
    ),
  );
}
export async function instantBands(formula) {
  const b = await api('tools/epm', { material: formula });
  const P = b.points;
  return h(
    'div',
    bandChart({
      x: b.x,
      ticks: b.ticks,
      e: [b.e],
      file: 'epm-bands',
      ref: 0,
      lim: [-13, 8],
      title: `${formula}, empirical pseudopotentials`,
    }),
    h(
      'p.muted.small',
      `Fitted to optical data by Cohen and Bergstresser (Phys. Rev. 141, 789, 1966), without spin-orbit coupling. A teaching and preview tool: use DFT for anything new. Direct gap at Γ ${fmt(P.G[4] - P.G[3], 3)} eV; lowest conduction state along Γ–X ${fmt(P.Delta_min.E, 3)} eV.`,
    ),
  );
}

/* ---- empty space */
function pores(p) {
  const ways = p.channels.filter(Boolean).length;
  const where = ways === 3 ? 'in all directions' : ways + (ways === 1 ? ' direction' : ' directions');
  return items([
    {
      label: 'Largest cavity',
      value: p.lcd,
      unit: 'Å',
      note: 'Diameter of the biggest ball that fits inside',
    },
    {
      label: 'Widest channel',
      value: p.pld,
      unit: 'Å',
      note: p.pld > 0 ? `Biggest ball that can travel through (${where})` : 'Closed: nothing can pass',
    },
    {
      label: 'Empty volume',
      value: 100 * p.void,
      unit: '%',
      note: 'Outside all van der Waals spheres',
    },
    { label: 'Pore volume', value: p.pore_volume_cm3_g, unit: 'cm³/g' },
    {
      label: 'Inner surface',
      value: Math.round(p.area_m2_g),
      unit: 'm²/g',
      note: 'Reachable by a nitrogen-sized ball (radius 1.86 Å)',
    },
  ]);
}
const holesTable = sites =>
  h(
    'div',
    h('h4', 'Possible sites for extra atoms'),
    table(
      ['Position (fractions)', 'Room (Å)', 'Surroundings'],
      sites.map(s => [s.pos.map(x => x.toFixed(3)).join('  '), s.radius.toFixed(2), ang(s.neighbours)]),
      { num: [1] },
    ),
  );
export async function emptySpace(c) {
  const [v, p] = await Promise.all([
    api('tools/voids', { structure: c.structure }),
    c.info.natoms <= 700 ? api('tools/pores', { structure: c.structure }) : null,
  ]);
  return h(
    'div.gap',
    p && pores(p),
    v.sites.length ? holesTable(v.sites) : h('p.muted.small', 'Dense crystal: no hole larger than 0.6 Å.'),
    h(
      'p.muted.tiny',
      'Hard spheres with tabulated van der Waals radii. Checked against published values for IRMOF-1, ZIF-8, Mg-MOF-74 and HKUST-1.',
    ),
  );
}

/* ---- files */
const FORMATS = [
  ['cif', 'CIF', '.cif'],
  ['vasp', 'POSCAR', '.vasp'],
  ['xyz', 'XYZ', '.xyz'],
  ['espresso', 'Quantum ESPRESSO', '.in'],
];
export function exportButtons(c) {
  const button = ([format, name, ending]) =>
    h(
      'button.sm',
      {
        onclick: guard(async () => {
          const { text } = await api('tools/export', { structure: c.structure, format });
          save(c.info.formula + ending, text);
        }),
      },
      name,
    );
  return h('div.row', FORMATS.map(button));
}
