/* The faces of a crystal: the shape that costs the least, in 3D, and how the atoms sit on each face. Numbers come from facets.py. */
import { api } from './api.js';
import { isDark, ramp, rgb } from './colors.js';
import { into } from './dialogs.js';
import { clear, css, h } from './dom.js';
import { seg, slider } from './fields.js';
import { more, table } from './pieces.js';
import { rampKey, spot, stage } from './stage.js';
import { fmt } from './text.js';
import { V } from './vectors.js';
import { viewer } from './viewer.js';

const JOULE = 16.02176634; // J/m² in one eV/Å²
/* colours belong to the faces, in the order in which they were computed; the ninth and later ones share a grey */
const faceColor = i => css(i < 8 ? `--s${i + 1}` : '--ink3');

/* triangles of the polygons of a body. tint(polygon): its colour, three numbers from 0 to 1 */
function bodyMesh(polygons, scale, tint) {
  const pos = [];
  const nor = [];
  const colors = [];
  const of = [];
  polygons.forEach((p, n) => {
    const c = tint(p);
    for (let i = 1; i + 1 < p.corners.length; i++)
      for (const q of [p.corners[0], p.corners[i], p.corners[i + 1]]) {
        pos.push(...V.mul(q, scale));
        nor.push(...p.normal);
        colors.push(...c);
        of.push(n);
      }
  });
  const f = L => new Float32Array(L);
  return { pos: f(pos), nor: f(nor), colors: f(colors), alpha: 1, of };
}

/* names on the faces that look at the reader: of each kind the one that shows most */
function faceNames(v, polygons) {
  const middle = polygons.map(p =>
    V.mul(
      p.corners.reduce((a, b) => V.add(a, b)),
      1.01 / p.corners.length,
    ),
  );
  const L = polygons.map(p => h('span.pin.face', p.name));
  L.forEach(e => {
    e.hidden = true;
    v.el.append(e);
  });
  const draw = v.draw.bind(v);
  v.draw = () => {
    draw();
    if (!v.gl) return;
    const centre = v.project([0, 0, 0]);
    const best = {};
    const at = middle.map(m => v.project(m));
    polygons.forEach((p, i) => {
      /* how far the face turns towards the reader: the depth of its normal */
      const facing = v.project(p.normal)[2] - centre[2];
      if (facing > 0.35 && (!best[p.face] || facing > best[p.face].facing)) best[p.face] = { i, facing };
    });
    const shown = new Set(Object.values(best).map(b => b.i));
    L.forEach((e, i) => {
      e.hidden = !shown.has(i);
      e.style.left = `${at[i][0]}px`;
      e.style.top = `${at[i][1]}px`;
    });
  };
}

/* a click tells which face it met: the polygon under the pointer that faces the reader */
function faceUnder(v, polygons, x, y) {
  const back = v.project([0, 0, 0])[2];
  return polygons.find(p => {
    if (v.project(p.normal)[2] <= back) return false;
    const P = p.corners.map(c => v.project(c));
    let inside = false;
    for (let i = 0, j = P.length - 1; i < P.length; j = i++)
      if (
        P[i][1] > y !== P[j][1] > y &&
        x < ((P[j][0] - P[i][0]) * (y - P[i][1])) / (P[j][1] - P[i][1]) + P[i][0]
      )
        inside = !inside;
    return inside;
  });
}

const joule = g => `${fmt(g * JOULE, 3)} J/m²`;
const takesName = x => (x.metal ? 'Work function' : 'Ionisation potential');

/* a particle of this shape with the volume of a ball of the given diameter (Å) */
function particle(x, diameter) {
  const volume = (Math.PI * diameter ** 3) / 6;
  const area = x.body.area * (volume / x.body.volume) ** (2 / 3);
  const atoms = volume / x.atom_volume;
  return {
    atoms,
    outside: Math.min(1, area / x.atom_volume ** (2 / 3) / atoms),
    perGram: (area * 1e-20 * 6.02214076e23) / (atoms * x.atom_mass),
    cost: (x.body.mean * area) / atoms,
  };
}

/* the body with its faces: {v: the stage, key: what the colours mean, by(what): colours by 'face' or by what an electron 'takes', takes} */
function shapeStage(x, height) {
  const { polygons } = x.body;
  /* from the front, a little from the right and from above; the third edge of the cell points up */
  const [first, second, up] = x.body.axes;
  const look = V.add(V.add(V.mul(first, 0.5), second), V.mul(up, 0.45));
  const v = stage({ radius: 1.15, look, up, height });
  const known = x.faces.filter(f => f.takes != null).map(f => f.takes);
  const low = Math.min(...known);
  const high = Math.max(...known);
  const key = h('div.gap');
  const by = what => {
    v.meshes = [
      bodyMesh(polygons, 1, p => {
        const f = x.faces[p.face];
        if (what === 'face') return rgb(faceColor(p.face));
        const t = high - low < 1e-3 ? 0.5 : (f.takes - low) / (high - low);
        return ramp(0.1 + 0.9 * t).map(c => c / 255);
      }),
    ];
    const seen = x.faces.map((f, i) => [f, i]).filter(([f]) => f.share > 0.0005);
    clear(
      key,
      what === 'face'
        ? h(
            'div.stack.small',
            seen
              .sort((a, b) => b[0].share - a[0].share)
              .map(([f, i]) =>
                h(
                  'div.row.between',
                  spot(faceColor(i), f.name),
                  h('span', `${fmt(100 * f.share, 2)} % of the surface`),
                ),
              ),
          )
        : [
            rampKey(`${fmt(low, 3)} eV`, `${fmt(high, 3)} eV`),
            h('p.muted.small', `${takesName(x)}: what it takes to pull an electron out through this face.`),
          ],
    );
    v.draw();
  };
  const edge = rgb(isDark() ? '#0e1216' : '#ffffff');
  v.shafts = polygons.flatMap(p =>
    p.corners.map((c, i) => [c, p.corners[(i + 1) % p.corners.length], 0.006, edge]),
  );
  faceNames(v, polygons);
  v.click = e => {
    const r = v.canvas.getBoundingClientRect();
    const p = faceUnder(v, polygons, e.clientX - r.left, e.clientY - r.top);
    const f = p && x.faces[p.face];
    v.info.textContent = f
      ? `${p.name}: ${joule(f.gamma)}, ${takesName(x).toLowerCase()} ${fmt(f.takes, 3)} eV`
      : '';
  };
  by('face');
  return { v, key, by, takes: known.length > 1 && high - low > 1e-3 };
}

/* the body and its key alone, turning until somebody takes hold of it */
export function shapePicture(x, turning) {
  const { v, key } = shapeStage(x, 340);
  v.spin = turning;
  v.loop();
  return h('div.gap', v.el, key);
}

function shapeView(x) {
  const { v, key, by, takes } = shapeStage(x, 440);
  const size = h('p');
  const grow = t => {
    const d = 10 ** t; // nm
    const q = particle(x, 10 * d);
    clear(
      size,
      h('b', `${fmt(d, 2)} nm across: `),
      `${(+q.atoms.toPrecision(2)).toLocaleString('en')} atoms, about ${fmt(100 * q.outside, 2)} % of them on the surface, ${fmt(q.perGram, 2)} m² per gram. The surface costs ${fmt(1000 * q.cost, 2)} meV per atom.`,
    );
  };
  grow(1);
  return h(
    'div.grid.view',
    v.el,
    h(
      'div.gap',
      takes &&
        seg(
          [
            ['face', 'Faces'],
            ['takes', takesName(x)],
          ],
          'face',
          by,
          'Colour',
        ),
      key,
      h(
        'div',
        h('label.small', 'Size of the particle'),
        slider(1, grow, { min: 0.3, max: 3, step: 0.05, 'aria-label': 'Size of the particle' }),
        size,
      ),
      h(
        'p.muted.small',
        'Each face lies as far from the centre as its energy is high (Wulff), so cheap faces come out large and expensive ones are cut away. Click a face to read it.',
      ),
    ),
  );
}

/* 'Ti and O on both sides', 'Zn on one side and O on the other' */
const endsOf = ({ ends: [a, b = a], even }) =>
  even
    ? `${a} on both sides`
    : a === b
      ? `${a} on both sides, in two different arrangements`
      : `${a} on one side and ${b} on the other`;

/* the atoms of one face, and how far its layers moved */
function faceAtoms(x, id) {
  const box = h('div');
  const show_ = n =>
    into(box, async () => {
      const d = await api(`face?id=${encodeURIComponent(id)}&n=${n}`);
      const v = viewer(d.view, { height: 340, style: 'fill', piece: true });
      v.look([0.45, 1, 0.38], [0, 0, 1]);
      return h(
        'div.grid.view',
        h('div', v.el),
        h(
          'div.gap',
          h('p', h('b', x.faces[n].name), ` ends with ${endsOf(x.faces[n])}.`),
          d.moves
            ? table(
                ['Distance between layers', 'Change (%)'],
                d.moves.map((m, i) => [`${i + 1} and ${i + 2}`, m.toFixed(1).replace('-', '−')]),
                { num: [1] },
              )
            : h('p.muted.small', 'The atoms stand where they are inside the crystal.'),
          d.moves &&
            h(
              'p.muted.small',
              'Counted from the top. Atoms at a surface miss their neighbours above and usually sink towards those below.',
            ),
        ),
      );
    });
  show_(0);
  return h(
    'div.gap',
    x.faces.length > 1 &&
      seg(
        x.faces.map((f, i) => [String(i), f.name]),
        '0',
        k => show_(+k),
        'Face',
      ),
    box,
  );
}

export function facetsView(x, id) {
  return h(
    'div.gap',
    x.body ? shapeView(x) : h('p', 'These faces alone do not close a body, so there is no shape to show.'),
    h(
      'div.stack',
      more('The atoms on each face', 'which atoms it ends with, and how they moved', () => faceAtoms(x, id)),
    ),
  );
}
