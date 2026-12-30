/* Round numbers for the marks of an axis, and how many digits tell them apart. */

/* values that differ by rounding only: steps between them would be too small for a number to move by */
export const alike = (a, b) => !(b - a > 1e-12 * Math.max(Math.abs(a), Math.abs(b)));

export function niceTicks(a, b, n, whole = false) {
  const span = b - a;
  if (alike(a, b)) return [a];
  const s0 = whole ? Math.max(1, span / n) : span / n;
  const p = 10 ** Math.floor(Math.log10(s0));
  const s = (whole ? [1, 2, 5, 10] : [1, 2, 2.5, 5, 10]).map(m => m * p).find(v => v >= s0 * 0.999);
  const out = [];
  for (let v = Math.ceil(a / s - 1e-9) * s; v <= b + s * 1e-9; v += s)
    out.push(Math.abs(v) < s * 1e-9 ? 0 : v);
  return out;
}

export function logTicks(a, b, n) {
  const i = Math.ceil(a - 1e-9);
  const j = Math.floor(b + 1e-9);
  const st = Math.max(1, Math.ceil((j - i + 1) / n));
  const out = [];
  for (let k = i; k <= j; k += st) out.push(k);
  if (out.length < 2) return niceTicks(a, b, 4);
  return out;
}

/* how many digits tell neighbouring ticks apart */
export function tickDigits(t) {
  if (t.length < 2) return 6;
  const size = v => Math.floor(Math.log10(Math.abs(v)));
  return Math.min(14, Math.max(4, size(Math.max(...t.map(Math.abs))) - size(t[1] - t[0]) + 2));
}
