/* DFT Studio interface: small helpers used by every page. Plain JavaScript, no libraries, no build step. */
'use strict';
const S = { boot: null, pages: {}, cleanup: [], mem: {}, opened: {}, at: '' };
const SVGNS = 'http://www.w3.org/2000/svg';
const SVGT = new Set([
  'svg',
  'path',
  'g',
  'line',
  'rect',
  'circle',
  'text',
  'polyline',
  'polygon',
  'clipPath',
  'linearGradient',
  'stop',
  'defs',
  'tspan',
  'title',
]);
/* h('div.card#id', {onclick, class, ...}, children...) -> element */
function h(tag, a, ...kids) {
  const m = tag.match(/^([a-zA-Z0-9]+)?((?:[.#][\w-]+)*)$/);
  const name = m[1] || 'div';
  const e = SVGT.has(name) ? document.createElementNS(SVGNS, name) : document.createElement(name);
  for (const t of m[2].match(/[.#][\w-]+/g) || [])
    t[0] === '.' ? e.classList.add(t.slice(1)) : (e.id = t.slice(1));
  if (a && (typeof a !== 'object' || a.nodeType || Array.isArray(a))) {
    kids.unshift(a);
    a = null;
  }
  for (const k in a || {}) {
    const v = a[k];
    if (v == null || v === false) continue;
    if (k.startsWith('on')) e.addEventListener(k.slice(2), v);
    else if (k === 'class')
      String(v)
        .split(' ')
        .forEach(c => c && e.classList.add(c));
    else if (k === 'style' && typeof v === 'object')
      for (const p in v) p.startsWith('--') ? e.style.setProperty(p, v[p]) : (e.style[p] = v[p]);
    else if (k === 'value' && name !== 'option' && name !== 'li') e.value = v;
    else if (k === 'checked' || k === 'disabled' || k === 'open' || k === 'selected' || k === 'multiple')
      e[k] = !!v;
    else e.setAttribute(k, v === true ? '' : v);
  }
  add(e, kids);
  return e;
}
function add(e, k) {
  for (const x of [k].flat(9))
    if (x != null && x !== false && x !== '') e.append(x.nodeType ? x : document.createTextNode(String(x)));
  return e;
}
const clear = (e, ...k) => {
  e.replaceChildren();
  return add(e, k);
};
/* ---- text: SrSn2As2 -> subscripts, 1.2e-41 -> 1.2 x 10^-41 */
function chem(f) {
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
/* text with its formulas set as formulas: "SrSn2As2: is it stable?". PW91 and BP86 are functionals, not compounds */
const formulas = t =>
  String(t || '')
    .split(/\b((?:[A-Z][a-z]?\d*){2,})\b/)
    .map((s, i) =>
      i % 2 &&
      /\d/.test(s) &&
      !/^(PW9\d|BP86)$/.test(s) &&
      [...s.matchAll(/([A-Z][a-z]?)\d*/g)].every(m => ELEMENTS.has(m[1]))
        ? chem(s)
        : s,
    );
/* digits as subscripts, where only plain text can stand; P6_3/mmc -> P6₃/mmc */
const lowered = t => t.replace(/\d/g, c => '₀₁₂₃₄₅₆₇₈₉'[c]);
const spaceGroup = t => (t || '').replace(/_(\d)/g, (_, n) => lowered(n));
/* a title inside a sentence: "Band structure" -> "band structure"; names of people and shorthands keep their capital */
const sentenceCase = t => t.replace(/^\w/, c => c.toUpperCase());
/* a title in the middle of a sentence. Names keep their capital */
const PEOPLE =
  /^(Quantum ESPRESSO|Bader|Berry|Bethe|Born|Brillouin|Chern|Curie|Debye|Eliashberg|Fermi|Grüneisen|Hall|Hirshfeld|Hubbard|Lagrang|Migdal|Néel|Poisson|Raman|Seebeck|Wannier|Young)/;
const sentence = t => (/^.[a-z ]/.test(t) && !PEOPLE.test(t) ? t[0].toLowerCase() + t.slice(1) : t);
const ATOMS = n => `${n} ${n === 1 ? 'atom' : 'atoms'}`;
/* formula written as text: a_b, a^b, a_{long} -> subscripts and superscripts */
function math(t) {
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
const sup = n => String(n).replace(/[-0-9]/g, c => SUP[c]);
function fmt(x, d = 4) {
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
const unit = u => UNIT[u] || u || '';
const ang = t =>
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
function dur(s) {
  if (s == null || !isFinite(s)) return '–';
  s = Math.max(0, s);
  if (s < 90) return Math.round(s) + ' s';
  if (s < 5400) return Math.round(s / 60) + ' min';
  if (s < 172800) return (s / 3600).toFixed(s < 36000 ? 1 : 0) + ' h';
  return (s / 86400).toFixed(1) + ' days';
}
const ago = t => {
  const s = Date.now() / 1000 - t;
  return s < 60 ? 'just now' : dur(s) + ' ago';
};
/* ---- server */
async function api(path, body) {
  if (S.snapshot) return S.snapshot(path, body);
  let r;
  try {
    r = await fetch(
      '/api/' + path,
      body === undefined
        ? {}
        : {
            method: 'POST',
            headers: { 'Content-Type': 'application/json', 'X-Studio': S.boot ? S.boot.token : '' },
            body: JSON.stringify(body),
          },
    );
  } catch (e) {
    throw new Error(
      S.boot?.app
        ? 'DFT Studio has stopped, as it does when nobody has used it for a while. Open the app again: all runs are kept.'
        : 'Studio is not answering. Is the program still running in its terminal?',
    );
  }
  const t = await r.text();
  let d;
  try {
    d = JSON.parse(t);
  } catch (e) {
    d = t;
  }
  if (!r.ok) throw new Error((d && d.error) || r.statusText);
  return d;
}
/* a short message; undo: {label, act} adds a button and leaves more time to press it */
function toast(t, undo) {
  const e = h(
    'div',
    t,
    undo &&
      h(
        'button',
        {
          onclick: () => {
            e.remove();
            guard(undo.act)();
          },
        },
        undo.label,
      ),
  );
  document.getElementById('toast').append(e);
  setTimeout(() => e.remove(), undo ? 12000 : 5200);
}
/* one line of text asked for in a window; resolves to null when it is closed */
const ask = (title, value, does = 'Save') =>
  new Promise(done => {
    let answer = null;
    const inp = h('input', { value, maxlength: 100, 'aria-label': title });
    const box = dialog(
      title,
      h(
        'form.gap',
        {
          onsubmit: e => {
            e.preventDefault();
            answer = inp.value.trim() || null;
            box.close();
          },
        },
        inp,
        h('div', h('button.primary', { type: 'submit' }, does)),
      ),
      false,
    );
    box.classList.add('small');
    box.addEventListener('close', () => done(answer));
    inp.focus();
    inp.select();
  });
const guard =
  f =>
  async (...a) => {
    try {
      return await f(...a);
    } catch (e) {
      toast(e.message);
      console.warn(e);
    }
  };
/* what fails without anyone waiting for it is said as well */
window.addEventListener('unhandledrejection', e => toast((e.reason && e.reason.message) || String(e.reason)));
function errorBox(e) {
  return h('div.msg.bad', h('b', 'That did not work. '), ang(e.message || e));
}
/* run async work into a box, with a waiting line and a readable error */
async function into(box, f, wait = 'Working…') {
  const k = (box._k = (box._k || 0) + 1);
  clear(box, h('p.muted.small.wait', wait));
  try {
    const r = await f();
    if (box._k === k) clear(box, r);
  } catch (e) {
    if (box._k === k) clear(box, errorBox(e));
    console.warn(e);
  }
  return box;
}
const later = (f, ms = 250) => {
  let t;
  return (...a) => {
    clearTimeout(t);
    t = setTimeout(() => f(...a), ms);
  };
};
function every(ms, f) {
  const t = setInterval(() => {
    if (!document.hidden) f();
  }, ms);
  S.cleanup.push(() => clearInterval(t));
}
const keep = {
  get(k, d) {
    try {
      const v = localStorage.getItem('dfts.' + k);
      return v == null ? d : JSON.parse(v);
    } catch (e) {
      return d;
    }
  },
  set(k, v) {
    try {
      localStorage.setItem('dfts.' + k, JSON.stringify(v));
    } catch (e) {}
  },
};
/* ---- building blocks */
/* more('Title', 'short hint', content or () => content): click-down section; a function is only run when first opened */
/* A section that opens on a click; its content is made only then. What the user opens stays open when the page is drawn again.
   open: open from the start; 'always': even if the user had closed it */
function more(title, hint, body, open) {
  const known = (S.opened[S.at] = S.opened[S.at] || new Map());
  if (open !== 'always') open = known.get(title) ?? open;
  const b = h('div.body');
  const d = h('details.more', { open }, h('summary', h('span', title), hint && h('span.muted', hint)), b);
  let done = false;
  const fill = () => {
    if (done || !d.open) return;
    done = true;
    const r = typeof body === 'function' ? body(b) : body;
    if (r && r.then) into(b, () => r);
    else if (r) add(b, r);
  };
  d.firstChild.addEventListener('click', () => known.set(title, !d.open));
  d.addEventListener('toggle', fill);
  fill();
  return d;
}
/* tabs: [[id, title, () => content]]; what was opened once is kept. on(id) after a change */
function tabs(L, now, on) {
  const made = {};
  const body = h('div.tabbody', { role: 'tabpanel' });
  const bar = h('div.tabs', { role: 'tablist' });
  const open = id => {
    for (const b of bar.children) b.setAttribute('aria-selected', String(b.dataset.id === id));
    made[id] ??= h('div', L.find(t => t[0] === id)[2]());
    clear(body, made[id]);
  };
  add(
    bar,
    L.map(([id, title]) =>
      h(
        'button',
        {
          type: 'button',
          role: 'tab',
          'data-id': id,
          onclick: () => {
            open(id);
            on?.(id);
          },
        },
        title,
      ),
    ),
  );
  open(L.some(t => t[0] === now) ? now : L[0][0]);
  const e = h('div', bar, body);
  e.open = id => bar.querySelector(`[data-id="${id}"]`).click();
  return e;
}
const icon = p => {
  const s = h('svg', { viewBox: '0 0 24 24', 'aria-hidden': 'true' });
  s.innerHTML = p;
  return s;
};
function seg(opts, val, on, label) {
  const e = h('div.seg', { role: 'group', 'aria-label': label });
  const pairs = opts.map(o => (Array.isArray(o) ? o : [o, o]));
  const set = v =>
    [...e.children].forEach((b, i) => b.setAttribute('aria-pressed', String(pairs[i][0] === v)));
  for (const [v, t] of pairs) {
    e.append(
      h(
        'button',
        {
          type: 'button',
          onclick: () => {
            set(v);
            on(v);
          },
        },
        t,
      ),
    );
  }
  set(val);
  e.set = set;
  return e;
}
function field(label, input, hint) {
  return h('label.f', h('span', label), input, hint && (hint instanceof Node ? hint : h('span.hint', hint)));
}
function numField(label, v, on, a = {}, hint) {
  const i = h('input', {
    type: 'number',
    step: 'any',
    value: v ?? '',
    ...a,
    oninput: () => on(i.value === '' ? null : +i.value),
  });
  const f = field(label, i, hint);
  f.input = i;
  return f;
}
/* an energy or a mass as people write it: 1e7 -> "10 MeV" */
const EV = [
  ['GeV', 1e9],
  ['MeV', 1e6],
  ['keV', 1e3],
  ['eV', 1],
  ['meV', 1e-3],
];
function energy(v) {
  if (v == null || !isFinite(v)) return '–';
  const [unit, size] = EV.find(([, s]) => Math.abs(v) >= s * 0.99999) || (v ? EV[4] : EV[3]);
  return `${fmt(v / size, 3)} ${unit}`;
}
/* and back, in eV; a bare number is in eV; "mev" could be either and gives NaN */
function readEnergy(text) {
  const m = text.trim().match(/^(\d*\.?\d+(?:e[+-]?\d+)?|\d+\.)\s*([a-z]*)$/i);
  if (!m) return NaN;
  const unit =
    EV.find(([u]) => u === m[2]) ||
    EV.find(([u]) => !/^mev$/i.test(u) && u.toLowerCase() === m[2].toLowerCase());
  return m[2] ? (unit ? +m[1] * unit[1] : NaN) : +m[1];
}
function energyField(label, v, on) {
  const [unit, size] = EV.find(([, s]) => v >= s * 0.99999) || EV[4];
  const help = h('span.hint', { hidden: true });
  const i = h('input', {
    value: `${+(v / size).toPrecision(12)} ${unit}`,
    spellcheck: 'false',
    title: 'A number with its unit: meV, eV, keV, MeV or GeV',
    oninput: () => {
      const x = readEnergy(i.value);
      help.hidden = x > 0;
      help.textContent = /mev\s*$/i.test(i.value) ? 'meV or MeV?' : 'Such as 500 keV or 10 MeV';
      i.setAttribute('aria-invalid', String(!(x > 0)));
      if (x > 0) on(x);
    },
  });
  return field(label, i, help);
}
/* every functional of libxc: [{id, name, kind, family, usable, why, only, refs}]. only: the one engine that has it, if not all do */
async function loadLibxc() {
  if (!S.libxc) S.libxc = Object.values((await api('libxc')).items);
  return S.libxc;
}
/* asks one question at a time: while an answer is on its way only the newest of the next questions is kept */
function follower(ask, draw) {
  let busy = false;
  let again = null;
  return async function run(...a) {
    if (busy) {
      again = a;
      return;
    }
    busy = true;
    try {
      do {
        const now = again || a;
        again = null;
        let r;
        try {
          r = await ask(...now);
        } catch (e) {
          r = { broken: e.message };
        }
        if (!again) draw(r, ...now);
      } while (again);
    } finally {
      busy = false;
    }
  };
}
/* the smallest and the largest number of a list of any length; a call with every value as an argument fails beyond 100,000 */
function extent(L) {
  let [lo, hi] = [Infinity, -Infinity];
  for (const v of L) {
    if (v < lo) lo = v;
    if (v > hi) hi = v;
  }
  return [lo, hi];
}
/* scientific input: accepts 1e-8 */
function sciField(label, v, on, hint) {
  const big = typeof v === 'number' && v && (Math.abs(v) >= 1e5 || Math.abs(v) < 1e-3);
  const i = h('input', {
    value: big ? v.toExponential().replace('+', '') : String(v),
    inputmode: 'decimal',
    spellcheck: 'false',
    oninput: () => {
      const x = Number(i.value.replace('×10^', 'e'));
      i.setAttribute('aria-invalid', String(!isFinite(x)));
      if (isFinite(x) && i.value.trim()) on(x);
    },
  });
  const f = field(label, i, hint);
  f.input = i;
  return f;
}
function check(label, v, on, hint) {
  const i = h('input', { type: 'checkbox', checked: v, onchange: () => on(i.checked) });
  return h('label.c', i, h('span', label, hint && h('span.hint', hint)));
}
function select(opts, v, on, a = {}) {
  const s = h(
    'select',
    { ...a, onchange: () => on(s.value) },
    opts.map(o => {
      const [k, t] = Array.isArray(o) ? o : [o, o];
      return h('option', { value: k, selected: String(k) === String(v) }, t);
    }),
  );
  return s;
}
function kv(rows) {
  return h(
    'dl.kv',
    rows.filter(r => r && r[1] != null && r[1] !== '').map(([a, b]) => [h('dt', a), h('dd', b)]),
  );
}
/* a crystal that misses a higher symmetry by a hair, with a button that repairs it */
const nearlySymmetric = (info, repair) =>
  info.nearly &&
  h(
    'div.msg',
    `Almost symmetric: moving the atoms by at most ${fmt(info.nearly.moved_A, 1)} Å turns `,
    spaceGroup(info.sg_symbol),
    ' into ',
    spaceGroup(info.nearly.symbol),
    '. Measured or rounded positions often hide the real symmetry; runs then take longer and levels that belong together split. ',
    repair && h('button.sm', { onclick: repair }, 'Use ', spaceGroup(info.nearly.symbol)),
  );
const plusMinus = i => (i.error ? [' ', h('small', `± ${fmt(i.error, 2)}`)] : '');
/* the value of an entry of a section, without its unit */
const saidValue = i =>
  typeof i.value === 'number'
    ? fmt(i.value, i.unit === 'A' ? 5 : 4)
    : i.value == null
      ? '–'
      : typeof i.value === 'string'
        ? ang(i.value).replace(/^\w/, c => c.toUpperCase())
        : i.value;
/* the same with its uncertainty and unit, for a table */
const amount = i => [saidValue(i), plusMinus(i), i.unit && i.value != null ? ' ' + unit(i.unit) : ''];
function item(i) {
  const num = typeof i.value === 'number';
  const v = saidValue(i);
  return h(
    'div.it',
    h('div.l', i.label),
    h(
      'div',
      { class: 'v' + (num || String(v).length < 13 ? '' : ' t') + (/^[A-Za-z ]{7,}$/.test(v) ? ' w' : '') },
      v,
      plusMinus(i),
      i.unit && i.value != null ? [' ', h('small', unit(i.unit))] : '',
    ),
    i.note && h('div.n', formulas(ang(i.note))),
  );
}
/* small coloured label: ok, warn, bad, acc or nothing */
const tag = (kind, ...t) => h('span', { class: 'tag ' + (kind || '') }, t);
const items = L => h('div.items', L.map(item));
/* the first numbers answer the question; the others, and what each one means, are one click away */
const headline = (L, n = 3) => items(L.slice(0, n).map((i, k) => (k ? { ...i, note: null } : i)));
function meaning(L, note, n = 3) {
  const rest = L.slice(n);
  if (!rest.length && !note && !L.some((i, k) => k && i.note)) return null;
  return more(
    rest.length ? 'All numbers' : 'What these numbers mean',
    rest.map(i => i.label).join(', '),
    () => h('div.gap', items(L), note && h('p.note', formulas(ang(note)))),
  );
}
/* one line for a closed section: its first number, or the range over several runs */
function gist(sections) {
  const L = sections.map(s => s.items[0]).filter(Boolean);
  if (!L.length) return '';
  const { label, value, unit: u } = L[0];
  const { id, title } = sections[0];
  const name =
    id === 'dm' ? 'from' : label === title ? '' : label.replace(/^[A-Z](?=[a-z])/, c => c.toLowerCase());
  if (typeof value !== 'number') return (name && name + ': ') + (value ?? '–');
  const V = L.map(i => i.value).filter(v => typeof v === 'number');
  const [lo, hi] = extent(V).map(v => fmt(v, 3));
  return `${name} ${lo === hi ? lo : `${lo} to ${hi}`} ${unit(u) || ''}`.trim();
}
function table(head, rows, a = {}) {
  return h(
    'div',
    { class: a.scroll ? 'scroll' : 'wide' },
    h(
      'table',
      h(
        'thead',
        h(
          'tr',
          head.map((t, i) => h('th', { class: a.num && a.num.includes(i) ? 'num' : null }, t)),
        ),
      ),
      h(
        'tbody',
        rows.map(r =>
          h(
            'tr',
            r.map((c, i) =>
              h(
                'td',
                { class: a.num && a.num.includes(i) ? 'num' : null },
                typeof c === 'number' ? fmt(c, a.d || 5) : c,
              ),
            ),
          ),
        ),
      ),
    ),
  );
}
function dialog(title, body, wide) {
  const d = h(
    'dialog',
    { style: wide ? { width: 'min(1120px,95vw)' } : null },
    h(
      'div.row.between',
      { style: { marginBottom: '14px' } },
      h('h2', title),
      h('button.sm', { onclick: () => d.close(), 'aria-label': 'Close' }, 'Close'),
    ),
    body,
  );
  d.addEventListener('close', () => d.remove());
  d.addEventListener('click', e => {
    if (e.target === d) d.close();
  });
  document.body.append(d);
  d.showModal();
  return d;
}
function save(name, text, type = 'text/plain') {
  const u = URL.createObjectURL(text instanceof Blob ? text : new Blob([text], { type }));
  const a = h('a', { href: u, download: name });
  document.body.append(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(u), 2000);
}
const copy = guard(async t => {
  await navigator.clipboard.writeText(t);
  toast('Copied');
});
const doi = r =>
  r && r[1]
    ? h('a', { href: 'https://doi.org/' + r[1], target: '_blank', rel: 'noopener' }, r[0])
    : r && r[0];
const link = (href, ...t) => h('a', { href }, t);
/* a word with a plain explanation on hover, focus or tap; texts live in guide.js */
const term = (w, key) => {
  const t = GLOSSARY[key || w];
  return t ? h('span.term', { tabindex: 0, title: t, onclick: () => toast(t) }, w) : w;
};
/* ---- pages and addresses: #/name/arg?x=1 */
function page(name, f) {
  S.pages[name] = f;
}
const go = p => {
  location.hash = '#/' + p;
};
function route() {
  const [p, q] = (location.hash.replace(/^#\/?/, '') || S.first || 'home').split('?');
  const a = p.split('/').map(part => {
    try {
      return decodeURIComponent(part);
    } catch {
      return part; // a lone % in an address typed by hand
    }
  });
  return { name: a[0], args: a.slice(1), q: Object.fromEntries(new URLSearchParams(q || '')) };
}
async function show() {
  const r = route();
  const f = S.pages[r.name] || S.pages.home;
  const m = document.getElementById('main');
  S.cleanup.splice(0).forEach(x => x());
  document.querySelectorAll('dialog').forEach(d => d.close());
  S.at = [r.name, ...r.args].join('/');
  nav(r.name);
  column(r);
  clear(m);
  window.scrollTo(0, 0);
  const box = h('div');
  m.append(box);
  try {
    await f(box, r);
  } catch (e) {
    console.error(e);
    clear(box, errorBox(e));
  }
  if (!box.isConnected) return; // someone has gone on to another page in the meantime
  const t = box.querySelector('h1') || document.querySelector('.index #list h2');
  document.title = (t ? t.textContent + ' · ' : '') + 'DFT Studio';
}
const head = (t, sub, ...right) =>
  h('div.head', h('div', h('h1', t), sub && h('p', sub)), right.length ? h('div.row', right) : null);
const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const fn = id =>
  ({ libxc: S.boot.custom, unknown: S.boot.unknown })[id] ||
  S.boot.functionals.find(f => f.id === id) || { id, name: id };
/* the name of the functional in a set of parameters; a choice from libxc is named by its parts */
/* a model written from nothing has no functional and no grid */
const fromNothing = p => p.engine === 'hamiltonian' && p.functional === 'unknown';
const grid = p => (p.kpts && !fromNothing(p) ? p.kpts.join(' × ') : '');
const xcName = p =>
  fromNothing(p)
    ? 'Own model'
    : p.own
      ? p.own.name
      : p.functional === 'libxc' && p.xc?.length
        ? p.xc.join(' + ')
        : fn(p.functional).name;
/* the user's own runs, then the finished ones that come with Studio */
const allRuns = () => [...(S.jobs || []), ...S.boot.examples];
const isExample = id => id.startsWith('example-');
/* what: {id} of a run, {own: true} for the user's entries, {} for the folder of everything */
const folderButtons = (path, what) => [
  S.boot.shows_folders && h('button', { onclick: guard(() => api('show_folder', what)) }, 'Open folder'),
  h('button', { onclick: () => copy(path) }, 'Copy path'),
];
const knownGoal = id =>
  [...S.boot.goals, ...S.boot.calculations, ...S.boot.others.goals].find(g => g.id === id);
const goal = id => knownGoal(id) || { id, name: id.startsWith('own_') ? 'Your calculation' : id };
const engine = id => [...S.boot.engines, ...S.boot.others.engines].find(g => g.id === id) || { id, name: id };
