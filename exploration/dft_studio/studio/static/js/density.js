/* Quantities on a grid in the crystal: density, potential, bonds, the charge of every atom. */
import { api, later } from './api.js';
import { ceiling, cutMesh, painted } from './bodies.js';
import { chart } from './charts.js';
import { LESS, MORE, ramp } from './colors.js';
import { guard } from './dialogs.js';
import { clear, h } from './dom.js';
import { bytes } from './fermi.js';
import { field, select, slider } from './fields.js';
import { isosurface } from './isosurface.js';
import { more, table } from './pieces.js';
import { rampKey, spot } from './stage.js';
import { ang, fmt } from './text.js';
import { V } from './vectors.js';
import { pinned, viewer } from './viewer.js';

/* density or orbital from grids.json into a viewer; level as a fraction of the largest value */
/* cut: {along: 0, 1, 2, at: 0 to 1} for a coloured plane in place of the surface */
/* where the surface starts: it holds the strongest twentieth of the cell, so that something can be seen of every field */
export function firstLevel(G) {
  const D = Array.from(new Float32Array(bytes(G.data)), Math.abs).sort((a, b) => a - b);
  const x = D[Math.floor(0.95 * (D.length - 1))] / Math.max(Math.abs(G.min), Math.abs(G.max));
  return Math.min(0.6, Math.max(0.05, x));
}

export function drawGrid(v, G, d, fraction, cut) {
  const D = new Float32Array(bytes(G.data));
  const top = Math.max(Math.abs(G.min), Math.abs(G.max));
  const cell = G.cell || d.job.structure.cell;
  const o = { origin: G.origin, periodic: G.periodic };
  if (cut) {
    G.ceiling = G.ceiling || ceiling(D);
    v.meshes = [painted(cutMesh(D, G, cell, cut.along, cut.at), G.ceiling, G.min < -0.05 * top)];
    v.draw();
    return;
  }
  const L = [];
  if (G.max > fraction * top)
    L.push({ ...isosurface(D, G.shape, cell, fraction * top, o), color: MORE, alpha: 0.62 });
  if (G.min < -fraction * top)
    L.push({ ...isosurface(D, G.shape, cell, -fraction * top, o), color: LESS, alpha: 0.62 });
  v.iso(L);
}

const FIELDS = {
  moved: 'Where electrons went',
  density: 'All valence electrons',
  elf: 'Electron pairs',
  atom: 'The space of one atom',
  spin: 'Spin',
  vbm: 'Highest filled state',
  cbm: 'Lowest empty state',
};

const FIELD_TEXT = {
  moved:
    'The density of the crystal minus that of the same atoms before they bonded. Blue: electrons gathered here. Orange: they left. The number on an atom is its charge in electrons.',
  density: 'The electrons that take part in bonds; the inner shells are left out.',
  elf: 'How strongly electrons keep to themselves in pairs: 1 is a perfect pair, as in a bond or a lone pair, 0.5 an even electron gas.',
  atom: 'Every point belongs to the atom that lies uphill in the density. The electrons inside this body make up the charge of the atom.',
  spin: 'Electrons with spin up minus those with spin down.',
};

const chargeText = x => (x > 0.005 ? '+' : x < -0.005 ? '−' : '') + Math.abs(x).toFixed(2);

/* the three-dimensional fields of a run: density, bonding, pairs, spin, states at the gap */
export function densityBox(d) {
  const v = viewer(d.view, { height: 400 });
  const name = pinned(v);
  const side = h('div.gap', h('p.muted.small', 'Loading the density…'));
  const below = h('div.gap');
  guard(async () => {
    const id = 'id=' + encodeURIComponent(d.job.id);
    const [old, C] = await Promise.all([
      d.has_grids ? api('grids?' + id) : {},
      d.has_charges ? api('charges?' + id) : null,
    ]);
    const G = { ...old, ...(C && C.grids) };
    const names = Object.keys(FIELDS).filter(k => G[k] || (k === 'atom' && C && d.view.owner));
    const LEVEL = { elf: 0.75, atom: 0.5 };
    let field_ = names[0];
    let f = 0.35;
    let atom = C && C.atoms[0].atom;
    let cut = null;
    const info = h('p.muted.small');
    const key = h('div');
    const how = h('div');
    const which = h('div');
    const as = h('div');
    const file = h('p.small');
    const label = () => {
      const show = C && field_ === 'moved' && d.view.owner && d.view.atoms.length <= 40;
      const charge = new Map(C && C.atoms.map(a => [a.atom, a.bader]));
      /* atoms on a corner of the cell are drawn several times: the copy in front has the number */
      const front = new Map();
      const near = p => V.dot(p, [1, 0.55, 0.32]);
      if (show)
        d.view.atoms.forEach(([, ...p], i) => {
          const o = d.view.owner[i];
          if (!front.has(o) || near(p) > near(front.get(o))) front.set(o, p);
        });
      name([...front].map(([o, p]) => [chargeText(charge.get(C.same[o])), p]));
    };
    const draw = later(() => {
      const g = G[field_];
      if (!g) return;
      drawGrid(v, g, d, f, cut);
      const most = Math.max(Math.abs(g.min), Math.abs(g.max));
      const both = g.min < -0.05 * most;
      const text = FIELD_TEXT[field_] || ang(g.info) + '.';
      const at =
        field_ === 'atom'
          ? ` Its volume is ${fmt(g.volume, 3)} Å³.`
          : cut
            ? ''
            : ` The surface lies at ${fmt(f * most, 2)}${field_ === 'elf' ? '' : ' electrons per Å³'}.`;
      info.textContent = text + at;
      const top = cut && fmt(g.ceiling, 2);
      const over = cut && g.ceiling < 0.98 * most;
      clear(
        key,
        cut &&
          (both
            ? h('div.spots', spot(LESS, `−${top} and below`), spot(MORE, `${top} and above`))
            : rampKey('0', over ? `${top} and above` : top, ramp)),
      );
    }, 40);
    const level = () =>
      field(
        'Surface level',
        slider(
          f,
          x => {
            f = x;
            draw();
          },
          { min: 0.03, max: 0.97, step: 0.01, 'aria-label': 'Surface level' },
        ),
      );
    const place = () =>
      field(
        'Move the cut',
        slider(
          cut.at,
          x => {
            cut.at = x;
            draw();
          },
          { min: 0, max: 1, step: 0.005, 'aria-label': 'Place of the cut' },
        ),
      );
    const way = select(
      [
        ['', 'Surface of one value'],
        ['0', 'Cut across a'],
        ['1', 'Cut across b'],
        ['2', 'Cut across c'],
      ],
      '',
      x => {
        cut = x ? { along: +x, at: cut ? cut.at : 0.5 } : null;
        clear(how, cut ? place() : level());
        if (cut) {
          /* look at the plane from above, a little from the side */
          const E = (G[field_].cell || d.job.structure.cell).map(V.norm);
          const [p, q] = [0, 1, 2].filter(a => a !== cut.along).map(a => E[a]);
          v.look(V.add(V.norm(V.cross(p, q)), V.add(V.mul(p, 0.45), V.mul(q, 0.3))), E[cut.along]);
        }
        draw();
      },
    );
    const fetchAtom = guard(async a => {
      atom = +a;
      v.iso([]);
      clear(key);
      info.textContent = 'Finding the borders of this atom…';
      G.atom = await api(`territory?${id}&atom=${atom}`);
      if (field_ === 'atom') draw();
    });
    const turn = () => {
      f = LEVEL[field_] || firstLevel(G[field_]);
      if (field_ === 'atom') {
        cut = null;
        way.value = '';
      }
      clear(as, field_ !== 'atom' && field('As', way));
      clear(how, field_ !== 'atom' && (cut ? place() : level()));
      clear(
        which,
        field_ === 'atom' &&
          C.atoms.length > 1 &&
          field(
            'Atom',
            select(
              C.atoms.map(a => [
                String(a.atom),
                a.element +
                  (C.atoms.filter(b => b.element === a.element).length > 1 ? ' ' + (a.atom + 1) : ''),
              ]),
              String(atom),
              fetchAtom,
            ),
          ),
      );
      clear(
        file,
        C &&
          C.grids[field_] &&
          h('a', { href: `/api/cube?${id}&field=${field_}`, download: '' }, 'Download as .cube file'),
      );
      label();
      if (field_ === 'atom' && !G.atom) fetchAtom(atom);
      else draw();
    };
    clear(
      side,
      names.length > 1 &&
        field(
          'Show',
          select(
            names.map(n => [n, FIELDS[n]]),
            field_,
            x => {
              field_ = x;
              turn();
            },
          ),
        ),
      which,
      as,
      how,
      key,
      info,
      file,
    );
    turn();
    if (C) clear(below, chargeTable(C), C.bonds.length > 0 && bondBox(C, d));
  })();
  return h('div.gap', h('div.grid.view', v.el, side), below);
}

/* the charge of every kind of atom, in two ways of counting */
function chargeTable(C) {
  const twins = a => C.atoms.filter(b => b.element === a.element).length > 1;
  const spin = C.atoms.some(a => a.moment != null);
  return h(
    'div',
    h('h3', spin ? 'Charge and moment of the atoms' : 'Charge of the atoms'),
    table(
      [
        'Atom',
        'How many',
        'Valence electrons when free',
        'Charge (Bader)',
        'Charge (Hirshfeld)',
        ...(spin ? ['Moment (μB)'] : []),
      ],
      C.atoms.map(a => [
        a.element + (twins(a) ? ' ' + (a.atom + 1) : ''),
        String(a.count),
        String(a.free),
        chargeText(a.bader),
        chargeText(a.hirshfeld),
        ...(spin ? [chargeText(a.moment)] : []),
      ]),
      { num: [1, 2, 3, 4, 5] },
    ),
    more('Why two numbers?', 'there is no single right way to divide electrons', () =>
      h(
        'p',
        'Electrons of a crystal do not belong to atoms, so a charge depends on how space is divided. Bader cuts it along the valleys of the density. Hirshfeld shares every point among the atoms in the ratio of their free densities, which gives much smaller charges. Compare charges of the same kind only: between two materials, or with a published value that names its method.',
        ' ',
        h('a', { href: '#/guide/bonds' }, 'More in the guide'),
        '.',
        C.between > 0.05 &&
          ` ${fmt(C.between, 2)} electrons per cell sit on hills of their own between the atoms; each was given to the nearest atom.`,
      ),
    ),
  );
}

/* density and electron localisation along the line from one atom to the next */
function bondBox(C, d) {
  const box = h('div.gap');
  const title = b => `${b.names[0]}–${b.names[1]}, ${fmt(b.length, 4)} Å`;
  const draw = i => {
    const b = C.bonds[+i];
    const edge = [{ x: b.r[b.border], label: 'border' }];
    const x = { label: `Way from ${b.names[0]} to ${b.names[1]} (Å)`, lim: [0, b.length] };
    /* the inner parts of the atoms would hide what happens in the bond */
    const free = b.n.map((n, k) => n - b.moved[k]);
    const near = b.r.map((r, k) => (Math.abs(r - b.r[b.border]) < 0.45 ? Math.max(b.n[k], free[k]) : 0));
    const most = 1.3 * Math.max(...near);
    clear(
      box,
      b.kind && h('p', h('strong', b.kind + '. '), b.text),
      h('p.muted.small', 'The border is where the two atoms meet: the lowest density between them.'),
      h(
        'div.grid.g2',
        chart({
          title: 'Density',
          series: [
            { name: 'In the crystal', x: b.r, y: b.n, slot: 0 },
            {
              name: 'Free atoms, side by side',
              x: b.r,
              y: free,
              slot: 1,
              dash: '7 5',
            },
          ],
          x,
          y: { label: 'Electrons per Å³', lim: [0, most] },
          vlines: edge,
          height: 230,
          read: 'Where the full line is above the dashed one, bonding has brought electrons there. Between atoms that share electrons it lies clearly higher. Close to a nucleus only the outer electrons are shown, so the lines may drop to zero there.',
          file: d.job.id + '-bond-density',
        }),
        b.elf &&
          chart({
            title: 'Electron pairs',
            series: [{ x: b.r, y: b.elf, slot: 0 }],
            x,
            y: { label: 'Electron localisation', lim: [0, 1] },
            hlines: [{ y: 0.5, label: 'even electron gas' }],
            vlines: edge,
            height: 230,
            read: 'Near 1, two electrons keep others away: a bond in the middle, or a lone pair beside an atom. A deep valley between the atoms means that nothing is shared. The hills next to a nucleus are its own shells.',
            file: d.job.id + '-bond-localisation',
          }),
      ),
    );
  };
  draw(0);
  return h(
    'div.gap',
    h('h3', 'Along a bond'),
    C.bonds.length > 1
      ? field(
          'Bond',
          select(
            C.bonds.map((b, i) => [String(i), title(b)]),
            '0',
            draw,
          ),
        )
      : h('p.muted', title(C.bonds[0]) + `. Each ${C.bonds[0].names[0]} has ${C.bonds[0].count}.`),
    box,
  );
}
