/* Plasmons: the energy at growing momentum, the same material as a surface and as a small sphere, and the estimate for doped semiconductors. */
import { api, follower, later } from './api.js';
import { chart } from './charts.js';
import { into, toast } from './dialogs.js';
import { clear, h } from './dom.js';
import { numField } from './fields.js';
import { heat } from './maps.js';
import { items, more, table } from './pieces.js';
import { fmt } from './text.js';

const SHAPES = { crystal: 'Inside the crystal', surface: 'Flat surface', sphere: 'Small sphere' };

/* one colour per direction: points while the plasmon exists, grey ones after it has broken up */
function plasmonCurve(x, id) {
  const lines = x.lines.filter(a => a.rows.length > 1);
  if (!lines.length) return null;
  const keV = q => q * 1.973269804;
  const top = Math.max(...lines.flatMap(a => a.rows.map(v => v.E)));
  const far = keV(Math.max(...lines.flatMap(a => a.rows.map(v => v.q))));
  const gone = lines.flatMap(a => a.rows.filter(v => !v.plasmon));
  const halo = VMAX * 1000; // eV of energy per keV of momentum
  const series = lines.map((a, i) => {
    const rows = a.rows.filter(v => v.plasmon);
    return {
      name: a.name ? `Plasmon along [${a.name}]` : 'Plasmon',
      x: rows.map(v => keV(v.q)),
      y: rows.map(v => v.E),
      points: true,
      line: true,
      slot: i,
    };
  });
  series.push({
    name: x.plasmon ? 'No plasmon any more' : 'Loss peak, no plasmon',
    x: gone.map(v => keV(v.q)),
    y: gone.map(v => v.E),
    points: true,
    color: 'var(--ink3)',
  });
  if (!x.layer)
    series.push({
      name: 'Halo dark matter reaches up to here',
      x: [0, Math.min(far, (1.15 * top) / halo)],
      y: [0, Math.min(far * halo, 1.15 * top)],
      dash: '5 4',
      color: 'var(--ink2)',
    });
  return chart({
    series,
    x: { label: 'Momentum (keV)', lim: [0, null] },
    y: { label: 'Energy (eV)', lim: [0, 1.2 * top] },
    read: 'The energy of the plasmon at each momentum. A coloured dot is a real plasmon. A grey dot is only the highest point of the loss: there the plasmon has broken up into single electrons. Dark matter from the halo can only reach what lies below the dashed line.',
    file: id + '-plasmon',
    height: 320,
  });
}

/* loss of the crystal, of its surface and of a small sphere; the surroundings can be changed */
function plasmonShapes(x, id) {
  const box = h('div');
  const said = h('p.muted.small');
  const draw = s => {
    const top = Math.max(...s.curves.map(c => c.peak || 0));
    clear(
      box,
      chart({
        series: s.curves.map((c, i) => ({
          name: SHAPES[c.shape] + (c.direction ? `, along ${c.direction}` : ''),
          x: s.w,
          y: c.y,
          slot: i,
        })),
        x: { label: 'Energy (eV)', lim: [0, Math.min(s.w[s.w.length - 1], Math.max(2, 2 * top))] },
        y: { label: 'Energy loss', zero: true },
        read: 'The same electrons in three shapes. At a flat surface and in a small sphere they swing at a lower energy than inside the crystal.',
        file: id + '-shapes',
        height: 300,
      }),
    );
    said.textContent = s.curves
      .filter(c => c.peak)
      .map(c => `${SHAPES[c.shape]}${c.direction ? ` along ${c.direction}` : ''}: ${fmt(c.peak, 3)} eV`)
      .join(' · ');
  };
  draw(x.shapes);
  const ask = later(
    follower(
      medium => api('tools/plasmon', { id, medium }),
      s => (s.broken ? toast(s.broken) : draw(s)),
    ),
    300,
  );
  return h(
    'div.gap',
    h(
      'div.fields',
      numField(
        'Dielectric constant of the surroundings',
        1,
        v => v >= 1 && ask(v),
        { min: 1, step: 0.1 },
        'Vacuum 1, water 1.8, glass 2.1, aluminium oxide 3.1: values for visible light.',
      ),
    ),
    box,
    said,
  );
}

/* the loss at every momentum along one direction, line = one of x.lines */
export function plasmonMap(x, line, id) {
  return heat({
    x: line.map.q.map(q => q * 1.973269804),
    y: line.map.w,
    z: line.map.z,
    max: Math.max(...x.lines.map(b => (b.map ? b.map.max : 0))), // one scale for all directions
    read: 'Momentum handed over to the right, energy upwards. A strong colour means that the crystal takes that pair readily. The strongest band is the plasmon; where it fades and widens, the plasmon falls apart into single electrons.',
    xlabel: 'Momentum (keV)',
    ylabel: 'Energy (eV)',
    zlabel: x.layer ? 'Loss per layer' : 'Im(−1/ε)',
    file: `${id}-loss-map-${line.name.replace(/\s/g, '')}`,
  });
}

export function plasmonView(d) {
  const x = d.extra.plasmon;
  const id = d.job.id;
  const others = Object.entries(x.directions).flatMap(([a, v]) => v.others.map(o => ({ a, ...o })));
  const many = Object.keys(x.directions).length > 1;
  return h(
    'div.gap',
    plasmonCurve(x, id),
    x.lines.some(a => a.rows.length > 1) &&
      h(
        'div.stack',
        more('Every momentum in numbers', 'energy, width, and what is left of the zero', () =>
          table(
            ['Direction', 'Momentum (keV)', 'Energy (eV)', 'Width (eV)', 'Im ε there', 'Plasmon'],
            x.lines.flatMap(a =>
              a.rows.map(v => [
                a.name ? `[${a.name}]` : 'in the plane',
                fmt(v.q * 1.973269804, 3),
                fmt(v.E, 4),
                v.width == null ? 'not defined' : fmt(v.width, 2),
                fmt(v.eps2, 2),
                v.plasmon ? 'yes' : 'no',
              ]),
            ),
            { num: [1, 2, 3, 4] },
          ),
        ),
      ),
    h(
      'div.stack',
      ...x.lines
        .filter(a => a.map)
        .map(a =>
          more(
            'The whole loss function' + (x.lines.length > 1 ? ` along [${a.name}]` : ''),
            'every momentum and energy, as an energy-loss microscope sees it',
            () => plasmonMap(x, a, id),
          ),
        ),
      x.shapes &&
        more('Surfaces and small particles', 'the same electrons in another shape', () =>
          plasmonShapes(x, id),
        ),
      others.length > 0 &&
        more('Other peaks', 'plasmons and single electrons at long wavelength', () =>
          table(
            [...(many ? ['Direction'] : []), 'Energy (eV)', 'Height', 'What it is'],
            others.map(o => [
              ...(many ? [o.a] : []),
              fmt(o.E, 3),
              fmt(o.height, 2),
              o.plasmon ? 'plasmon' : 'single electrons',
            ]),
            { num: many ? [1, 2] : [0, 1] },
          ),
        ),
    ),
  );
}

/* ---- Toolbox: the plasmon of the few free carriers in a doped semiconductor */
export function dopedBox() {
  const d = { density: 1e18, mass: 0.26, eps_inf: 11.7, valleys: 6, mobility: 200 };
  const out = h('div');
  const draw = later(
    () =>
      into(out, async () => {
        const x = await api('tools/doped', d);
        const v = x.reach;
        return h(
          'div',
          items([
            {
              label: 'Plasmon energy',
              value: x.energy,
              unit: 'meV',
              note: 'Grows with the square root of the number of carriers',
            },
            ...(x.mixed
              ? [
                  {
                    label: 'Mixed with the vibration',
                    value: `${fmt(x.mixed[0], 3)} and ${fmt(x.mixed[1], 3)} meV`,
                    note: 'The carriers and the polar vibration pull at each other: two peaks, neither pure',
                  },
                ]
              : []),
            ...(x.width
              ? [
                  {
                    label: 'Width from collisions',
                    value: x.width,
                    unit: 'meV',
                    note: x.clear
                      ? 'A clear peak'
                      : 'Too wide for a clear peak: more carriers or fewer collisions are needed',
                  },
                ]
              : []),
            {
              label: 'Fastest carriers',
              value: x.speed,
              unit: 'c',
              note: `${fmt(x.fermi, 3)} meV above the band edge at low temperature`,
            },
            {
              label: 'Breaks up at',
              value: 1000 * v.lives_keV,
              unit: 'eV of momentum',
              note: 'Where a single carrier can take the same energy and momentum',
            },
            {
              label: 'Dark matter of the halo',
              value: v.possible ? 'can excite it' : 'cannot excite it',
              note: `It takes a speed of ${fmt(v.speed, 2)} c; the halo reaches ${fmt(v.fastest, 2)} c`,
            },
          ]),
          h(
            'p.muted.small',
            { style: { marginTop: '10px' } },
            'In a doped semiconductor the carriers are slower than halo dark matter, so it can excite their plasmon. In ordinary metals and in undoped semiconductors the electrons are faster, and it cannot. Free carriers with one mass, low temperature; below the density where the dopants bind their carriers this does not apply.',
          ),
        );
      }),
    250,
  );
  const n = (k, label, hint, empty) =>
    numField(
      label,
      d[k] ?? '',
      v => {
        if (v > 0) d[k] = v;
        else if (empty) delete d[k];
        else return;
        draw();
      },
      { step: 'any' },
      hint,
    );
  draw();
  return h(
    'div.gap',
    h(
      'div.fields',
      n('density', 'Free carriers per cm³'),
      n('mass', 'Mass of a carrier (mₑ)', 'The one that sets the mobility.'),
      n('eps_inf', 'Dielectric constant, atoms at rest'),
      n('valleys', 'Equal valleys', 'Silicon 6, germanium 4, GaAs 1.'),
      n('mobility', 'Mobility (cm²/Vs)', 'Sets the width. May stay empty.', true),
      n('transverse', 'Polar vibration, transverse (meV)', 'Only in polar crystals: GaAs 33.2.', true),
      n('longitudinal', 'Polar vibration, longitudinal (meV)', 'GaAs 36.1.', true),
    ),
    out,
  );
}

export const VMAX = 776 / 299792.458;
