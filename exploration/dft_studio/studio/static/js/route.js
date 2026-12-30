/* Pages and their addresses: #/name/argument?x=1. page(name, f) adds one. */
import { errorBox } from './dialogs.js';
import { clear, h } from './dom.js';
import { S } from './state.js';

/* pages and addresses: #/name/arg?x=1 */
export function page(name, f) {
  S.pages[name] = f;
}

export const go = p => {
  if (location.hash === '#/' + p)
    show(); // the same address with something new behind it
  else location.hash = '#/' + p;
};

export function route() {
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

/* what stands around every page: functions of the route. start.js puts the menu and the column beside the page here */
export const AROUND = [];
export async function show() {
  const r = route();
  const f = S.pages[r.name] || S.pages.home;
  const m = document.getElementById('main');
  const leaving = S.cleanup.splice(0).map(x => x()); // a promise where something is still being saved
  document.querySelectorAll('dialog').forEach(d => d.close());
  S.at = [r.name, ...r.args].join('/');
  AROUND.forEach(draw => draw(r));
  clear(m);
  window.scrollTo(0, 0);
  const box = h('div');
  m.append(box);
  try {
    await Promise.all(leaving); // the new page may show what the old one saves
    if (!box.isConnected) return;
    await f(box, r);
  } catch (e) {
    console.error(e);
    clear(box, errorBox(e));
  }
  if (!box.isConnected) return; // someone has gone on to another page in the meantime
  const t = box.querySelector('h1') || document.querySelector('.index #list h2');
  document.title = (t ? t.textContent + ' · ' : '') + 'DFT Studio';
}
