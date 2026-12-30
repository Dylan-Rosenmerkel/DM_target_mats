/* The question on the first page: which material, and what about it. */
import { clear, h } from './dom.js';
import { addDialog, finder, kindOf } from './picker.js';
import { crystal, runPicture } from './picture.js';
import { S } from './state.js';
import { chem, fmt } from './text.js';

export const materialOf = id => S.boot.materials.find(m => m.id === id);

/* names that are words stay as they are, formulas get their subscripts */
export const nameOf_ = m => (/[a-z]{4}/.test(m.name) || /^(por|mol)-/.test(m.id) ? m.name : chem(m.name));

/* a question with the picture of a finished example as its answer */
export function askButton(g, on, pressed) {
  const j = S.boot.examples.find(x => x.goal === g.id);
  return h(
    'button.pick.ask',
    { type: 'button', 'aria-pressed': pressed == null ? null : String(pressed), onclick: on },
    j ? runPicture(j) : h('div.shot'),
    h('div', h('b', g.name), pressed != null && h('small', g.q)),
  );
}

/* search box with a list under it; on(record) */
export function findMaterial(on) {
  let L = [];
  let at = 0;
  const list = h('ul', { role: 'listbox', id: 'found', hidden: true });
  const close = () => {
    list.hidden = true;
    input.setAttribute('aria-expanded', 'false');
  };
  const take = m => {
    close();
    input.value = '';
    on(m);
  };
  const mark = () => [...list.children].forEach((e, i) => e.setAttribute('aria-selected', String(i === at)));
  const draw = () => {
    const t = finder(input.value);
    L = input.value.trim()
      ? S.boot.materials
          .map((m, i) => [m, t(m), i])
          .filter(x => x[1])
          .sort((a, b) => b[1] - a[1] || a[2] - b[2])
          .slice(0, 6)
          .map(x => x[0])
      : [];
    at = 0;
    const none = input.value.trim().length > 1 && !L.length;
    clear(
      list,
      none &&
        h(
          'li.none',
          h(
            'p',
            'The library has nothing by this name. Try the formula, or get the structure from elsewhere:',
          ),
          !S.snapshot &&
            h(
              'div.row',
              h(
                'button.sm',
                {
                  type: 'button',
                  onpointerdown: e => e.preventDefault(),
                  onclick: () => addDialog(input.value.trim(), take),
                },
                'Use a file, a formula or a database',
              ),
            ),
        ),
      L.map(m =>
        h(
          'li',
          {
            role: 'option',
            onpointerdown: e => {
              e.preventDefault();
              take(m);
            },
          },
          h('div.shot', crystal(m.id, m.name)),
          h('div', h('b', nameOf_(m)), h('div.muted.tiny', kindOf(m))),
          h('span.muted.small', m.gap_exp > 0 ? `${fmt(m.gap_exp, 3)} eV` : ''),
        ),
      ),
    );
    mark();
    list.hidden = !L.length && !none;
    input.setAttribute('aria-expanded', String(!list.hidden));
  };
  const input = h('input', {
    type: 'search',
    role: 'combobox',
    'aria-controls': 'found',
    'aria-expanded': 'false',
    'aria-label': 'Find a material',
    placeholder: 'Find a material: silicon, SrSn2As2, perovskite, gap<0.5',
    oninput: draw,
    onblur: close,
    onkeydown: e => {
      if (e.key === 'Escape') close();
      if (e.key === 'Enter' && L[at]) take(L[at]);
      const d = { ArrowDown: 1, ArrowUp: -1 }[e.key];
      if (d && L.length) {
        e.preventDefault();
        at = (at + d + L.length) % L.length;
        mark();
      }
    },
  });
  return h('div.find', input, list);
}
