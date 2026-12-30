/* Elements of the page: h('div.card', {onclick}, ...children) makes one. Plain JavaScript in modules, no libraries, no build step. */

export const SVGNS = 'http://www.w3.org/2000/svg';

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
export function h(tag, a, ...kids) {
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

export function add(e, k) {
  for (const x of [k].flat(9))
    if (x != null && x !== false && x !== '') e.append(x.nodeType ? x : document.createTextNode(String(x)));
  return e;
}

export const clear = (e, ...k) => {
  e.replaceChildren();
  return add(e, k);
};

export const icon = p => {
  const s = h('svg', { viewBox: '0 0 24 24', 'aria-hidden': 'true' });
  s.innerHTML = p;
  return s;
};

export const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
