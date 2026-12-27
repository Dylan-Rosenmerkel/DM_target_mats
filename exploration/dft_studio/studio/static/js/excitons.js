/* Electron-hole pairs: the energy levels of a finished run, and the estimate of the Toolbox from masses alone. */
import { api, later } from './api.js';
import { chart } from './charts.js';
import { into } from './dialogs.js';
import { clear, h } from './dom.js';
import { numField, seg } from './fields.js';
import { items } from './pieces.js';
import { fmt } from './text.js';

/* L: the pairs of the server, lowest first. Levels below the gap in two columns: light reaches the left one only */
export function pairLevels(L, id) {
  const bound = L.filter(q => q.binding > 0);
  if (!bound.length) return null;
  const edge = L[0].E + L[0].binding;
  const column = (name, bright, x, color) => {
    const s = { name, x: [], y: [], width: 2.6, ...color };
    for (const q of bound.filter(p => p.bright === bright)) {
      s.x.push(x - 0.36, x + 0.36, x + 0.36);
      s.y.push(q.E, q.E, null);
    }
    return s;
  };
  const room = Math.max(0.02, edge - L[0].E);
  return chart({
    series: [column('Bright', true, 0, { slot: 0 }), column('Dark', false, 1, { color: 'var(--ink3)' })],
    x: {
      ticks: [
        [0, 'Light makes them'],
        [1, 'Light alone cannot'],
      ],
      lim: [-0.6, 1.6],
    },
    y: { label: 'Energy of the pair (eV)', lim: [L[0].E - 0.15 * room, edge + 0.15 * room] },
    hlines: [{ y: edge, label: `${fmt(edge, 4)} eV: electron and hole apart` }],
    read: 'Each bar is an electron and a hole bound to each other. The further a bar lies below the dashed line, the tighter the pair. Light makes only the bright ones directly.',
    file: id + '-pairs',
    height: 300,
    tipx: () => '',
  });
}

/* ---- Toolbox: binding and size from two masses and the screening */
export function pairBox() {
  const d = { me: 0.067, mh: 0.5, eps: 12.9, plane: 15.5, thick: 6.15, around: 1 };
  let layer = false;
  const out = h('div');
  const fields = h('div.fields');
  const draw = later(
    () =>
      into(out, async () => {
        const x = await api('tools/pair', { ...d, layer });
        const size = r => `radius ${fmt(r, 3)} Å`;
        return h(
          'div',
          items(
            layer
              ? [
                  {
                    label: 'Exciton binding',
                    value: 1000 * x.pair.binding,
                    unit: 'meV',
                    note: size(x.pair.radius),
                  },
                  {
                    label: 'Screening length',
                    value: x.screening,
                    unit: 'A',
                    note: 'Closer than this, the layer weakens the attraction',
                  },
                ]
              : [
                  ['Donor depth', x.donor],
                  ['Acceptor depth', x.acceptor],
                  ['Exciton binding', x.pair],
                ].map(([label, v]) => ({
                  label,
                  value: 1000 * v.binding,
                  unit: 'meV',
                  note: size(v.radius),
                })),
          ),
          h(
            'p.muted.small',
            { style: { marginTop: '10px' } },
            layer
              ? 'In a single layer the field lines run through the space outside, where nothing weakens them: pairs are bound ten times as strongly as in the crystal. Potential of Rytova and Keldysh, solved numerically.'
              : 'Valid when the radius is much larger than the distance between atoms. In organic crystals and wide-gap insulators it is not: use the Bethe-Salpeter equation.',
          ),
        );
      }),
    200,
  );
  const n = (k, label) =>
    numField(
      label,
      d[k],
      v => {
        if (v > 0) {
          d[k] = v;
          draw();
        }
      },
      { step: 0.01 },
    );
  const show = kind => {
    layer = kind === 'layer';
    clear(
      fields,
      n('me', 'Electron mass'),
      n('mh', 'Hole mass'),
      ...(layer
        ? [
            n('plane', 'Dielectric constant of the bulk crystal, in the plane'),
            n('thick', 'Thickness of one layer (Å)'),
            n('around', 'Dielectric constant around the layer'),
          ]
        : [n('eps', 'Dielectric constant')]),
    );
    draw();
  };
  show('crystal');
  return h(
    'div.gap',
    seg(
      [
        ['crystal', 'Crystal'],
        ['layer', 'Single layer'],
      ],
      'crystal',
      kind => {
        /* MoS2 as a first example of a layer, GaAs of a crystal */
        Object.assign(d, kind === 'layer' ? { me: 0.5, mh: 0.5 } : { me: 0.067, mh: 0.5 });
        show(kind);
      },
      'Shape',
    ),
    fields,
    out,
  );
}
