/* Fields of a form. */
import { h } from './dom.js';
import { fmt } from './text.js';

export function seg(opts, val, on, label) {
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

export function field(label, input, hint) {
  return h('label.f', h('span', label), input, hint && (hint instanceof Node ? hint : h('span.hint', hint)));
}

export function numField(label, v, on, a = {}, hint) {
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

export function energy(v) {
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

export function energyField(label, v, on) {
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

/* scientific input: accepts 1e-8 */
export function sciField(label, v, on, hint) {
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

export function check(label, v, on, hint) {
  const i = h('input', { type: 'checkbox', checked: v, onchange: () => on(i.checked) });
  return h('label.c', i, h('span', label, hint && h('span.hint', hint)));
}

export function select(opts, v, on, a = {}) {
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

export const textField = (label, value, on, hint, a = {}) =>
  field(label, h('input', { value: value || '', oninput: e => on(e.target.value), ...a }), hint);

export const FORMULA = { spellcheck: 'false', autocapitalize: 'off', autocomplete: 'off', class: 'mono' };

export const slider = (value, on, a) =>
  h('input', { type: 'range', ...a, value, oninput: e => on(+e.target.value) });

/* a text field for code: Tab indents, everything else as usual */
export function codeArea(text, on) {
  const area = h('textarea.mono.code', {
    rows: Math.min(34, text.split('\n').length + 2),
    value: text,
    spellcheck: 'false',
    autocapitalize: 'off',
    autocomplete: 'off',
    'aria-label': 'The file',
    oninput: () => on(area.value),
    onkeydown: e => {
      if (e.key !== 'Tab' || e.shiftKey || e.ctrlKey || e.altKey) return;
      e.preventDefault();
      area.setRangeText('    ', area.selectionStart, area.selectionEnd, 'end');
      on(area.value);
    },
  });
  return area;
}
