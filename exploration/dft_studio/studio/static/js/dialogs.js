/* Messages, questions and windows over the page, and work that may fail. */
import { api } from './api.js';
import { clear, h } from './dom.js';
import { S } from './state.js';
import { ang } from './text.js';

/* a short message; undo: {label, act} adds a button and leaves more time to press it */
export function toast(t, undo) {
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
export const ask = (title, value, does = 'Save') =>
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

/* f, with a message where it fails; the answer is then undefined */
export const guard =
  f =>
  async (...a) => {
    try {
      return await f(...a);
    } catch (e) {
      toast(e.message);
      console.warn(e);
      return undefined;
    }
  };

/* what fails without anyone waiting for it is said as well */
window.addEventListener('unhandledrejection', e => toast((e.reason && e.reason.message) || String(e.reason)));

export function errorBox(e) {
  return h('div.msg.bad', h('b', 'That did not work. '), ang(e.message || e));
}

/* run async work into a box, with a waiting line and a readable error */
export async function into(box, f, wait = 'Working…') {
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

export function dialog(title, body, wide) {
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

export function save(name, text, type = 'text/plain') {
  const u = URL.createObjectURL(text instanceof Blob ? text : new Blob([text], { type }));
  const a = h('a', { href: u, download: name });
  document.body.append(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(u), 2000);
}

export const copy = guard(async t => {
  await navigator.clipboard.writeText(t);
  toast('Copied');
});

/* what: {id} of a run, {own: true} for the user's entries, {} for the folder of everything */
export const folderButtons = (path, what) => [
  S.boot.shows_folders && h('button', { onclick: guard(() => api('show_folder', what)) }, 'Open folder'),
  h('button', { onclick: () => copy(path) }, 'Copy path'),
];
