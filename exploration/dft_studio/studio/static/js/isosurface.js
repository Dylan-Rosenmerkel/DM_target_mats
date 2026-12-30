/* The surface on which a quantity on a grid has one value. */
import { inv3, V } from './vectors.js';

/* isosurface of a periodic grid (fractional space) by marching tetrahedra -> {pos, nor} in Cartesian coordinates */
/* surface where a 3D array crosses `level`. o.origin: corner of the array; o.periodic false: the array ends at its edges */
export function isosurface(D, sh, C, level, o = {}) {
  const [nx, ny, nz] = sh;
  const origin = o.origin || [0, 0, 0];
  const last = o.periodic === false ? 1 : 0;
  const at = (i, j, k) =>
    D[(((i % nx) + nx) % nx) * ny * nz + (((j % ny) + ny) % ny) * nz + (((k % nz) + nz) % nz)];
  const pos = [];
  const nor = [];
  const inv = inv3(C);
  const TET = [
    [0, 5, 1, 6],
    [0, 1, 2, 6],
    [0, 2, 3, 6],
    [0, 3, 7, 6],
    [0, 7, 4, 6],
    [0, 4, 5, 6],
  ];
  const CN = [
    [0, 0, 0],
    [1, 0, 0],
    [1, 1, 0],
    [0, 1, 0],
    [0, 0, 1],
    [1, 0, 1],
    [1, 1, 1],
    [0, 1, 1],
  ];
  const grad = (i, j, k) => [
    (at(i + 1, j, k) - at(i - 1, j, k)) * nx,
    (at(i, j + 1, k) - at(i, j - 1, k)) * ny,
    (at(i, j, k + 1) - at(i, j, k - 1)) * nz,
  ];
  const val = new Array(8);
  const cart = f => V.add(origin, V.frac([f[0] / nx, f[1] / ny, f[2] / nz], C));
  const gc = g =>
    V.norm(
      [0, 1, 2].map(r => -(g[0] * inv[r][0] + g[1] * inv[r][1] + g[2] * inv[r][2]) * Math.sign(level || 1)),
    );
  for (let i = 0; i < nx - last; i++)
    for (let j = 0; j < ny - last; j++)
      for (let k = 0; k < nz - last; k++) {
        let lo = 0;
        for (let c = 0; c < 8; c++) {
          val[c] = at(i + CN[c][0], j + CN[c][1], k + CN[c][2]);
          if (val[c] > level) lo++;
        }
        if (!lo || lo === 8) continue;
        const mid = (a, b) => {
          const t = (level - val[a]) / (val[b] - val[a] || 1e-12);
          const A = CN[a];
          const B = CN[b];
          const ga = grad(i + A[0], j + A[1], k + A[2]);
          const gb = grad(i + B[0], j + B[1], k + B[2]);
          return [
            cart([i + A[0] + t * (B[0] - A[0]), j + A[1] + t * (B[1] - A[1]), k + A[2] + t * (B[2] - A[2])]),
            gc([0, 1, 2].map(m => ga[m] + t * (gb[m] - ga[m]))),
          ];
        };
        const tri = (...v) => {
          for (const [p, n] of v) {
            pos.push(...p);
            nor.push(...n);
          }
        };
        for (const T of TET) {
          const up = T.filter(c => val[c] > level);
          const dn = T.filter(c => val[c] <= level);
          if (up.length === 1 || up.length === 3) {
            const [a, r] = up.length === 1 ? [up[0], dn] : [dn[0], up];
            tri(mid(a, r[0]), mid(a, r[1]), mid(a, r[2]));
          } else if (up.length === 2) {
            const p = mid(up[0], dn[0]);
            const q = mid(up[0], dn[1]);
            const r = mid(up[1], dn[1]);
            const s = mid(up[1], dn[0]);
            tri(p, q, r);
            tri(p, r, s);
          }
        }
      }
  return { pos: new Float32Array(pos), nor: new Float32Array(nor) };
}
