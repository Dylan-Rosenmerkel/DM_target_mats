/* Numbers and names as people write them: 1.2 × 10⁻⁴¹, SrSn₂As₂, 3 min. */
import { h } from './dom.js';

/* text: SrSn2As2 -> subscripts, 1.2e-41 -> 1.2 x 10^-41 */
export function chem(f) {
  const o = h('span');
  let before = '';
  for (const [part] of String(f || '').matchAll(/[^0-9.]+|[0-9.]+/g)) {
    // a number belongs to the element or the group in front of it; "12 Å" and "(110)" are not part of a formula
    o.append(/^[0-9.]/.test(part) && /[A-Za-z)\]]$/.test(before) ? h('sub', part) : part);
    before = part;
  }
  return o;
}

const ELEMENTS = new Set(
  (
    'H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb ' +
    'Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm'
  ).split(' '),
);

/* text with its formulas set as formulas: "SrSn2As2: is it stable?", "half a molecule of H2". PW91 and BP86 are functionals, not compounds */
export const formulas = t =>
  String(t || '')
    .split(/\b((?:[A-Z][a-z]?\d*){2,}|(?:H|N|O|F|Cl|Br|I)2)\b/)
    .map((s, i) =>
      i % 2 &&
      /\d/.test(s) &&
      !/^(PW9\d|BP86)$/.test(s) &&
      [...s.matchAll(/([A-Z][a-z]?)\d*/g)].every(m => ELEMENTS.has(m[1]))
        ? chem(s)
        : s,
    );

/* digits as subscripts, where only plain text can stand; P6_3/mmc -> P6₃/mmc */
export const lowered = t => t.replace(/\d/g, c => '₀₁₂₃₄₅₆₇₈₉'[c]);

export const spaceGroup = t => (t || '').replace(/_(\d)/g, (_, n) => lowered(n));

/* a title inside a sentence: "Band structure" -> "band structure"; names of people and shorthands keep their capital */
export const sentenceCase = t => t.replace(/^\w/, c => c.toUpperCase());

/* a title in the middle of a sentence. Names keep their capital */
const PEOPLE =
  /^(Quantum ESPRESSO|Bader|Berry|Bethe|Born|Brillouin|Chern|Curie|Debye|Eliashberg|Fermi|Grüneisen|Hall|Hirshfeld|Hubbard|Lagrang|Migdal|Néel|Poisson|Raman|Seebeck|Wannier|Young)/;

export const sentence = t => (/^.[a-z ]/.test(t) && !PEOPLE.test(t) ? t[0].toLowerCase() + t.slice(1) : t);

export const ATOMS = n => `${n} ${n === 1 ? 'atom' : 'atoms'}`;

/* formula written as text: a_b, a^b, a_{long} -> subscripts and superscripts */
export function math(t) {
  const out = [];
  let last = 0;
  for (const m of t.matchAll(/([_^])(\{[^}]*\}|[A-Za-z0-9]+|[α-ω]|′)/gu)) {
    out.push(t.slice(last, m.index), h(m[1] === '_' ? 'sub' : 'sup', m[2].replace(/[{}]/g, '')));
    last = m.index + m[0].length;
  }
  out.push(t.slice(last));
  return out;
}

const SUP = { '-': '⁻', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶', 7: '⁷', 8: '⁸', 9: '⁹' };

export const sup = n => String(n).replace(/[-0-9]/g, c => SUP[c]);

export function fmt(x, d = 4) {
  if (x == null || x === '' || Number.isNaN(x)) return '–';
  if (typeof x !== 'number') return String(x);
  if (x === 0) return '0';
  const a = Math.abs(x);
  if (a === Infinity) return x > 0 ? '∞' : '−∞';
  if (Number.isInteger(x) && a < 1e6) return String(x).replace('-', '−'); // a count
  if (a >= 1e5 || a < 1e-3) {
    const [m, e] = x.toExponential((d > 4 ? d : Math.min(d, 3)) - 1).split('e');
    return `${+m} × 10${sup(+e)}`.replace('-', '−');
  }
  return String(+x.toPrecision(Math.max(d, a >= 1000 ? 4 : 1))).replace('-', '−');
}

const UNIT = {
  'eV/A': 'eV/Å',
  'J/m^2': 'J/m²',
  '1/A': '1/Å',
  A: 'Å',
  'A^2': 'Å²',
  'A^3': 'Å³',
  'A^3/atom': 'Å³/atom',
  'cm^-3': 'cm⁻³',
  'cm^-2': 'cm⁻²',
  'uV/K': 'μV/K',
  'uOhm cm': 'μΩ cm',
  m_e: 'mₑ',
  muB: 'μB',
  '10^6 m/s': '× 10⁶ m/s',
  'gamma Tc': 'γ Tc',
  'hartree bohr^6': 'Ha bohr⁶',
  'eV A': 'eV Å',
  '(hbar/e) S/cm': '(ħ/e) S/cm',
  '(hbar/e) e²/h': '(ħ/e) e²/h',
};

export const unit = u => UNIT[u] || u || '';

export const ang = t =>
  String(t || '')
    .replace(/(^|[\s(=])-(?=\d)/g, '$1−')
    .replace(/(\d) A\b/g, '$1 Å')
    .replace(/\bA\^?([23²³])/g, (_, n) => 'Å' + ({ 2: '²', 3: '³' }[n] || n))
    .replace(/\^2\b/g, '²')
    .replace(/10\^6\b/g, '10⁶')
    .replace(/\bmuB\b/g, 'μB')
    .replace(/\bmicro-eV\b/g, 'μeV')
    .replace(/per Angstrom/g, 'per Å')
    .replace(/eV\/A\b/g, 'eV/Å')
    .replace(/cm\^-1/g, 'cm⁻¹');

export function dur(s) {
  if (s == null || !isFinite(s)) return '–';
  s = Math.max(0, s);
  if (s < 90) return Math.round(s) + ' s';
  if (s < 5400) return Math.round(s / 60) + ' min';
  if (s < 172800) return (s / 3600).toFixed(s < 36000 ? 1 : 0) + ' h';
  return (s / 86400).toFixed(1) + ' days';
}

export const ago = t => {
  const s = Date.now() / 1000 - t;
  return s < 60 ? 'just now' : dur(s) + ' ago';
};

/* the smallest and the largest number of a list of any length; a call with every value as an argument fails beyond 100,000 */
export function extent(L) {
  let [lo, hi] = [Infinity, -Infinity];
  for (const v of L) {
    if (v < lo) lo = v;
    if (v > hi) hi = v;
  }
  return [lo, hi];
}

export const words = q => (q || '').toLowerCase().split(/\s+/).filter(Boolean);
