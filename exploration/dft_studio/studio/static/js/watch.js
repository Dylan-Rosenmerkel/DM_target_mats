/* Follows the active runs while the page is open: their number in the menu, and a message when one ends. */
import { api } from './api.js';
import { toast } from './dialogs.js';
import { nav } from './menu.js';
import { go, route, show } from './route.js';
import { keep, S } from './state.js';

/* right after an update of Studio the headlines of finished runs are worked out again: lists get them when they are ready */
export async function summaries() {
  const wait = L => (L || []).some(j => j.pending);
  if (S.snapshot || !(wait(S.jobs) || wait(S.boot.examples))) return;
  while (wait(S.jobs) || wait(S.boot.examples)) {
    await new Promise(r => setTimeout(r, 1500));
    try {
      S.jobs = (await api('jobs')).jobs;
      S.boot.examples = (await api('examples')).examples;
      (S.redraw || S.list?.draw)?.();
    } catch (e) {
      console.warn(e);
      return;
    }
  }
  const busy = document.activeElement?.matches('input, textarea, select');
  if (!busy && route().name === 'home') show();
}

/* messages of the browser when a run ends while the page is in the background: a choice of this browser */
export const notifies = () => keep.get('notify', false) && window.Notification?.permission === 'granted';

export async function setNotify(on) {
  if (on && (await Notification.requestPermission()) !== 'granted')
    throw new Error('The browser does not allow messages from this page. Its site settings can change that.');
  keep.set('notify', on);
  if (on) toast('This browser will tell you when a run ends, also while the page is in the background.');
  return on;
}

/* keeps the number of active runs up to date and says when one ends */
export async function watch() {
  try {
    const old = new Map((S.jobs || []).map(j => [j.id, j.status]));
    S.jobs = (await api('jobs')).jobs;
    const ended = S.jobs.filter(j => old.get(j.id) === 'running' && j.status !== 'running');
    for (const j of ended) {
      const what = j.status === 'done' ? j.headline || 'done' : j.status;
      toast(`${j.name}: ${what}`, { label: 'Open', act: () => go('run/' + j.id) });
      if (document.hidden && notifies()) {
        const n = new Notification(j.name, { body: what, tag: j.id });
        n.onclick = () => {
          window.focus();
          go('run/' + j.id);
          n.close();
        };
      }
    }
    const now = S.jobs.filter(j => j.status === 'running').length;
    const badge = document.querySelector('#nav .nl .badge');
    if (String(now || '') !== (badge ? badge.textContent : ''))
      nav(route().name, document.getElementById('nav').classList.contains('unfolded'));
    if (S.jobs.some(j => old.get(j.id) !== j.status)) S.redraw?.();
  } catch (e) {
    console.warn(e);
  }
}
