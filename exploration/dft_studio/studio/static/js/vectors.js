/* Vectors [x, y, z] and cells [a, b, c] of three of them. */
export const V = {
  sub: (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]],
  add: (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]],
  mul: (a, s) => [a[0] * s, a[1] * s, a[2] * s],
  dot: (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2],
  len: a => Math.hypot(a[0], a[1], a[2]),
  cross: (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]],
  norm: a => {
    const l = Math.hypot(...a) || 1;
    return [a[0] / l, a[1] / l, a[2] / l];
  },
  frac: (f, C) => [0, 1, 2].map(k => f[0] * C[0][k] + f[1] * C[1][k] + f[2] * C[2][k]),
};
/* the inverse of a cell: its columns are the reciprocal vectors, without 2π */
export function inv3(C) {
  const [a, b, c] = C;
  const v = V.dot(a, V.cross(b, c));
  const x = V.mul(V.cross(b, c), 1 / v);
  const y = V.mul(V.cross(c, a), 1 / v);
  const z = V.mul(V.cross(a, b), 1 / v);
  return [
    [x[0], y[0], z[0]],
    [x[1], y[1], z[1]],
    [x[2], y[2], z[2]],
  ];
}
