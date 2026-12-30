/* What the drawing of a crystal holds: balls, sticks, arrows, polyhedra and the frame of the cell, from the answer of the server. */
import { LESS, MORE, rgb } from './colors.js';
import { elColor, elRad } from './elements.js';
import { V } from './vectors.js';

/* places that are taken, within a few hundredths of an Å */
class Places {
  constructor() {
    this.taken = new Set();
  }
  has(p) {
    const near = p.map(x => [...new Set([-0.03, 0.03].map(e => Math.floor((x + e) * 10)))]);
    return near[0].some(i => near[1].some(j => near[2].some(k => this.taken.has(`${i},${j},${k}`))));
  }
  /* true if the place was free */
  add(p) {
    if (this.has(p)) return false;
    this.taken.add(p.map(x => Math.floor(x * 10)).join());
    return true;
  }
}
/* the neighbours of every atom that has at least four, for polyhedra: [[atom, their places]]. Bonds to more electronegative atoms, as the server says. */
function neighbours(d) {
  const centre = new Set((d.near || []).map(q => q[0]));
  const kinds = new Set([...centre].map(i => d.atoms[i][0]));
  const out = d.atoms.map(() => []);
  const place = i => d.atoms[i].slice(1, 4);
  for (const [a, b] of d.bonds || []) {
    if (d.atoms[a][0] === d.atoms[b][0]) continue;
    out[a].push(place(b));
    out[b].push(place(a));
  }
  for (const [a, , x, y, z] of d.near || []) out[a].push([x, y, z]);
  return out
    .map((P, i) => [i, P])
    .filter(([i, P]) => kinds.has(d.atoms[i][0]) && P.length >= 4 && P.length <= 14);
}
/* the convex body around a few points -> a mesh. Every three points whose plane has all others on one side make a triangle. */
function hull(P, color) {
  const pos = [];
  const nor = [];
  const sides = new Map();
  const middle = V.mul(P.reduce(V.add), 1 / P.length);
  const n = P.length;
  for (let i = 0; i < n; i++)
    for (let j = i + 1; j < n; j++)
      for (let k = j + 1; k < n; k++) {
        const c = V.cross(V.sub(P[j], P[i]), V.sub(P[k], P[i]));
        if (V.len(c) < 1e-3) continue;
        let u = V.norm(c);
        if (V.dot(u, V.sub(P[i], middle)) < 0) u = V.mul(u, -1);
        if (P.some(p => V.dot(u, V.sub(p, P[i])) > 0.02)) continue;
        pos.push(...P[i], ...P[j], ...P[k]);
        nor.push(...u, ...u, ...u);
        for (const [a, b] of [
          [i, j],
          [i, k],
          [j, k],
        ])
          sides.set(a + '-' + b, [...(sides.get(a + '-' + b) || []), u]);
      }
  /* edges where two faces meet at an angle; the lines across a flat face are none */
  const rims = [];
  for (const [key, U] of sides)
    if (U.some(u => V.dot(u, U[0]) < 0.99)) {
      const [a, b] = key.split('-').map(Number);
      rims.push([P[a], P[b], 0.018, color.map(x => 0.6 * x)]);
    }
  return { pos: new Float32Array(pos), nor: new Float32Array(nor), color, alpha: 0.5, rims };
}

/* the style of a drawing: how large an atom of radius q is, how thick a bond */
const STYLES = {
  ball: { size: q => 0.33 * q + 0.13, thin: 0.095 },
  stick: { size: () => 0.16, thin: 0.16 },
  fill: { size: q => 1.35 * q },
  poly: { size: q => 0.16 * q + 0.08, thin: 0.05 },
};
const CORNERS = [
  [0, 0, 0],
  [1, 0, 0],
  [0, 1, 0],
  [0, 0, 1],
  [1, 1, 0],
  [1, 0, 1],
  [0, 1, 1],
  [1, 1, 1],
];
const RIMS = [
  [0, 1],
  [0, 2],
  [0, 3],
  [1, 4],
  [1, 5],
  [2, 4],
  [2, 6],
  [3, 5],
  [3, 6],
  [4, 7],
  [5, 7],
  [6, 7],
];
/* the twelve edges of a cell */
export function frame(cell) {
  const F = CORNERS.map(f => V.frac(f, cell));
  return RIMS.map(([a, b]) => [F[a], F[b]]);
}

/* d: {cell, atoms, bonds, links: bonds into the next cell, near: neighbours outside the cell, spins, axis}, as the server describes a crystal; style: a key
   of STYLES; rep: how many cells along each edge. The lists have the form in which the viewer draws them */
export class Contents {
  constructor(d, style, [na, nb, nc]) {
    this.d = d;
    this.style = STYLES[style];
    this.thin = d.spins ? 0.035 : this.style.thin; // the arrows of the moments count more than the bonds
    this.filled = style === 'fill'; // balls that touch: no bonds
    this.solid = style === 'poly';
    this.largest = Math.max(1e-9, ...(d.spins || []).map(Math.abs));
    this.sph = [];
    this.sticks = [];
    this.shafts = [];
    this.heads = [];
    this.hulls = [];
    this.rims = [];
    this.places = new Places();
    this.drawn = new Set(); // bonds and bodies, so that none comes twice
    this.cells = []; // [shift, places of the atoms]
    for (let i = 0; i < na; i++)
      for (let j = 0; j < nb; j++) for (let k = 0; k < nc; k++) this.addCell([i, j, k]);
    for (const c of this.cells) this.finish(...c);
  }
  size(el) {
    return this.style.size(elRad(el));
  }
  /* with moments: only the bonds between a magnetic atom and its other neighbours */
  hidden(a, b) {
    const { spins } = this.d;
    return spins && Math.abs(spins[a]) > 0.3 === Math.abs(spins[b]) > 0.3;
  }
  addCell(shift) {
    const { d } = this;
    const T = d.cell ? V.frac(shift, d.cell) : [0, 0, 0];
    const P = d.atoms.map(([, ...p]) => V.add(p, T));
    P.forEach((p, i) => this.places.add(p) && this.atom(p, i));
    if (!this.filled) for (const [a, b] of d.bonds || []) if (!this.hidden(a, b)) this.bond(P[a], P[b], a, b);
    this.cells.push([T, P]);
  }
  atom(p, i) {
    const { d } = this;
    const el = d.atoms[i][0];
    if (!d.spins) {
      this.sph.push({ p, r: this.size(el), el, i, plain: false });
      return;
    }
    const m = d.spins[i] / this.largest;
    const plain = Math.abs(m) < 0.08;
    this.sph.push({ p, r: plain ? 0.13 : 0.3, el, i, plain });
    if (!plain) this.moment(p, m);
  }
  /* a magnetic moment: an arrow through the atom, one colour for each sense */
  moment(p, m) {
    const u = V.mul(V.norm(this.d.axis || [0, 0, 1]), Math.sign(m));
    const color = rgb(m > 0 ? MORE : LESS);
    const half = 0.75 + 0.55 * Math.abs(m);
    const neck = V.add(p, V.mul(u, half - 0.62));
    this.shafts.push([V.add(p, V.mul(u, -half)), neck, 0.13, color]);
    this.heads.push([neck, V.add(p, V.mul(u, half)), 0.34, color]);
  }
  /* two halves, each in the colour of its atom (a at A, b at B) */
  bond(A, B, a, b) {
    const { atoms } = this.d;
    const key = [A, B].map(at).sort().join('b');
    if (this.drawn.has(key)) return;
    this.drawn.add(key);
    const M = V.mul(V.add(A, B), 0.5);
    this.sticks.push(
      [A, M, this.thin, rgb(elColor(atoms[a][0])), a, b],
      [B, M, this.thin, rgb(elColor(atoms[b][0])), b, a],
    );
  }
  /* what reaches beyond one cell; P: the places of its atoms */
  finish(T, P) {
    const { d, places } = this;
    /* the atoms outside the cell that finish the surroundings of those inside; for polyhedra also of those on its border */
    if (!this.filled && !d.spins)
      for (const [a, b, x, y, z, border] of d.near || []) {
        if (border && !this.solid) continue;
        const p = V.add([x, y, z], T);
        if (places.add(p)) this.sph.push({ p, r: this.size(d.atoms[b][0]), el: d.atoms[b][0], i: b });
        this.bond(P[a], p, a, b);
      }
    /* bonds from one cell to the next, where both atoms are drawn */
    if (!this.filled && this.cells.length > 1)
      for (const [a, b, x, y, z] of d.links || []) {
        const p = V.add([x, y, z], T);
        if (!this.hidden(a, b) && places.has(p)) this.bond(P[a], p, a, b);
      }
    if (this.solid) this.polyhedra(T, P);
  }
  polyhedra(T, P) {
    this.around ||= neighbours(this.d);
    for (const [a, corners] of this.around) {
      const key = 'h' + at(P[a]);
      if (this.drawn.has(key)) continue;
      this.drawn.add(key);
      const body = hull(
        corners.map(p => V.add(p, T)),
        rgb(elColor(this.d.atoms[a][0])),
      );
      this.hulls.push(body);
      this.rims.push(...body.rims);
    }
  }
}
const at = p => p.map(x => x.toFixed(2)).join();
