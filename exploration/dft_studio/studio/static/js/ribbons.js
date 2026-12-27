/* Ribbons: cut a strip out of a single layer, and read what a run of it found (ribbons.py). */
import { api, later } from './api.js';
import { chart } from './charts.js';
import { guard, into, save, toast } from './dialogs.js';
import { clear, h } from './dom.js';
import { FROM_FILLED, minus, ribbonBands } from './edges.js';
import { check, field, numField, seg } from './fields.js';
import { pickDialog } from './picker.js';
import { items, more } from './pieces.js';
import { cellOf, compute, nameOf } from './places.js';
import { go } from './route.js';
import { S } from './state.js';
import { ATOMS, fmt, sentenceCase } from './text.js';
import { viewer } from './viewer.js';

/* a strip of a single layer: which edge, how many rows, hydrogen or not */
export function ribbonBuilder(id) {
  const q = (S.mem.ribbon = S.mem.ribbon || { rows: 8, where: 0, vacuum: 10, cap: true, plane: null });
  const known = x => x && (x.startsWith('job:') || S.boot.materials.some(m => m.id === x));
  if (known(id) && q.asked !== id) Object.assign(q, { id, asked: id, plane: null, where: 0 });
  if (!known(q.id)) q.id = 'cur-C-graphite';
  if (!known(q.id)) q.id = S.boot.materials[0].id;
  const out = h('div');
  const top = h('div.panel.gap');
  const form = h('div.gap');
  const build = later(
    () =>
      into(out, async () => {
        const a = await cellOf(q.id);
        if (!a.info.layer_gap_A)
          return h(
            'p.muted',
            'This crystal is bonded in all directions, so it has no single layer to cut a ribbon from. Choose a layered one, such as graphite, boron nitride or MoS₂.',
          );
        const { plane, rows, where, vacuum, cap } = q;
        const d = await api('tools/ribbon', { plane, rows, where, vacuum, cap, structure: a.structure });
        drawForm(d);
        return shown(d);
      }),
    300,
  );
  const shown = d => {
    const { info } = d.extra;
    const name = ribbonName(info);
    const v = viewer(d.view, { height: 340 });
    v.look([0, 0, 1], [0, 1, 0]);
    v.zoom *= 1.35;
    return h(
      'div.grid.view',
      h('div', v.el),
      h(
        'div.gap',
        h('h2', `${nameOf(q.id)}, ${name.toLowerCase()}`),
        items(
          [
            { label: 'Width', value: info.width, unit: 'A', note: `${info.rows} rows` },
            { label: 'Size', value: ATOMS(d.info.natoms), note: `Repeats every ${fmt(info.period, 3)} Å` },
            {
              label: 'Edges end in',
              value: info.rims[0] === info.rims[1] ? info.rims[0] : info.rims.join(' and '),
            },
            info.cut_bonds > 0 && {
              label: 'Cut bonds',
              value: info.cut_bonds,
              note: info.hydrogen ? 'Each holds a hydrogen atom' : 'Left open',
            },
          ].filter(Boolean),
        ),
        h(
          'div.row',
          h(
            'button.primary',
            { onclick: () => compute('ribbon', d, `${nameOf(q.id)} ${name.toLowerCase()}`, d.extra) },
            'Compute this ribbon',
          ),
          h(
            'button',
            {
              onclick: guard(async () =>
                save(
                  'ribbon.cif',
                  (await api('tools/export', { structure: d.structure, format: 'cif' })).text,
                ),
              ),
            },
            'Download CIF',
          ),
        ),
      ),
    );
  };
  const set = (k, v) => {
    q[k] = v;
    build();
  };
  const drawForm = d => {
    const { info } = d.extra;
    const now = String(info.plane);
    const step = d.usual.find(u => String(u.plane) === now);
    const chip = (label, on, onclick) =>
      h('button.chip', { type: 'button', 'aria-pressed': String(on), onclick }, label);
    clear(
      form,
      h(
        'div',
        h('p.muted.small', 'Edge'),
        h(
          'div.chips',
          { role: 'group', 'aria-label': 'Edge' },
          d.usual.map(u =>
            chip(u.name ? sentenceCase(u.name) : `(${minus(u.plane)})`, String(u.plane) === now, () => {
              /* keep the width, not the number of rows */
              if (step) q.rows = Math.max(1, Math.round((q.rows * step.step) / u.step));
              q.where = 0;
              set('plane', u.plane);
            }),
          ),
          !step && chip(`(${minus(info.plane)})`, true, () => null),
        ),
      ),
      h(
        'div.fields',
        numField('Rows across', q.rows, v => v >= 1 && Number.isInteger(v) && set('rows', v), {
          min: 1,
          step: 1,
        }),
        numField('Empty space around it (Å)', q.vacuum, v => v > 3 && set('vacuum', v), { min: 8, step: 1 }),
      ),
      check(
        'Hydrogen on the cut bonds',
        q.cap,
        v => set('cap', v),
        'As on edges in air, for graphene, boron nitride and other layers of light atoms. Leave it off for edges that end in a metal.',
      ),
      h(
        'div.stack',
        more(
          'Another edge',
          info.cuts.length > 1 ? 'other indices, or between other atoms' : 'other indices',
          () =>
            h(
              'div.gap',
              field(
                'Miller indices',
                h('input', {
                  type: 'text',
                  value: info.plane.join(' '),
                  onchange: e => {
                    const p = e.target.value
                      .trim()
                      .split(/[\s,]+/)
                      .map(Number);
                    if (p.length !== 3 || p.some(v => !Number.isInteger(v)) || !p.some(Boolean))
                      toast('Three whole numbers, not all zero, for example 2 1 0');
                    else {
                      q.where = 0;
                      set('plane', p);
                    }
                  },
                }),
                'In the usual cell of the layer. The last one is 0.',
              ),
              info.cuts.length > 1 &&
                h(
                  'div',
                  h('p.muted.small', 'The cut runs between'),
                  h(
                    'div.chips',
                    info.cuts.map((c, i) =>
                      chip(`${c.below} and ${c.above}, ${fmt(c.width, 2)} Å apart`, i === info.where, () => {
                        q.plane = info.plane; // these cuts belong to this edge, also if another one was just chosen
                        set('where', i);
                      }),
                    ),
                  ),
                ),
            ),
        ),
      ),
    );
  };
  clear(
    top,
    h(
      'div.row.between',
      h('h2', nameOf(q.id)),
      h(
        'button',
        {
          onclick: () =>
            pickDialog('Layered material', m => go('interfaces?ribbon=' + m.id), {
              filter: 'layer',
            }),
        },
        'Change the material',
      ),
    ),
    h('p.muted.small', 'A layered crystal gives one of its layers.'),
    form,
  );
  build();
  return h('div', top, h('div', { style: { marginTop: '28px' } }, out));
}

/* 'Zigzag ribbon, 8 rows' */
const ribbonName = x =>
  `${x.name ? sentenceCase(x.name) : `(${minus(x.plane)})`} ribbon, ${x.rows} ${x.rows === 1 ? 'row' : 'rows'}`;

/* the moments from one edge to the other */
const momentPicture = (x, id) =>
  h(
    'div',
    chart({
      series: [{ name: 'Moment', x: x.profile.y, y: x.profile.m, points: true, line: false, slot: 0 }],
      x: { label: 'Position across the ribbon (Å)' },
      y: { label: 'Moment of an atom (μB)' },
      hlines: [{ y: 0 }],
      read: 'One dot for each atom. Above the line the moment points up, below it down. Neighbours take opposite signs, and the edge carries the most.',
      file: id + '-moments',
      height: 260,
    }),
    h(
      'p.muted.small',
      'Counted is what lies inside a small sphere around each atom, for carbon about a third.',
    ),
  );

/* bands along the ribbon with a mark on every state of an edge, one spin at a time */
function ribbonStates(x, id) {
  const b = x.bands;
  const last = b.x[b.x.length - 1];
  const picture = s =>
    ribbonBands(
      {
        layer: true,
        rims: x.rims,
        gap: x.metal ? 0 : x.gap,
        x: b.x,
        E: [-3, 3],
        ticks: [
          [0, 'G'],
          [last, 'X'],
        ],
        strip: { x: b.x, e: b.e[s], low: b.low[s], high: b.high[s], layers: x.rows, width: x.width },
      },
      id + (s ? '-down' : ''),
      x.metal ? 'Energy above the Fermi level (eV)' : FROM_FILLED,
    );
  if (x.spins < 2) return picture(0);
  const box = h('div', picture(0));
  return h(
    'div.gap',
    seg(
      [
        [0, 'Spin up'],
        [1, 'Spin down'],
      ],
      0,
      s => clear(box, picture(s)),
      'Spin',
    ),
    box,
  );
}

export function ribbonView(d) {
  const x = d.extra.ribbon;
  const id = d.job.id;
  if (!x || !x.bands) return null;
  return h(
    'div.gap',
    ribbonStates(x, id),
    h(
      'div.stack',
      x.profile &&
        more('Moments across the ribbon', 'which way they point, atom by atom', () => momentPicture(x, id)),
      more('How much current it carries', 'in steps of e²/h', () =>
        h(
          'div',
          chart({
            series: [{ name: 'Conductance', x: x.channels.E, y: x.channels.n }],
            x: { label: x.metal ? 'Energy above the Fermi level (eV)' : FROM_FILLED },
            y: { label: 'Conductance (e²/h)', zero: true },
            vlines: x.metal ? [{ x: 0 }] : [{ x: 0 }, { x: x.gap }],
            read: 'How many lanes are open for electrons at each energy. Every band that crosses it carries one e²/h for each spin, as long as nothing scatters the electrons. Real ribbons carry less.',
            file: id + '-conductance',
            height: 280,
          }),
        ),
      ),
    ),
  );
}
