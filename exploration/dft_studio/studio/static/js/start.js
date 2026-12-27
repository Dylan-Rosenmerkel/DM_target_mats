/* Starts the interface: brings in every page, draws the first one, and follows the runs. */
import { api } from './api.js';
import { errorBox } from './dialogs.js';
import { add, clear, h } from './dom.js';
import { column } from './frame.js';
import { nav } from './menu.js';
import { AROUND, route, show } from './route.js';
import { keep, S } from './state.js';
import { notifies, summaries, watch } from './watch.js';

/* these modules add pages, and nothing else uses them */
import './calc.js';
import './defects.js';
import './gallery.js';
import './home.js';
import './info.js';
import './interfaces.js';
import './materials.js';
import './neutrons.js';
import './own.js';
import './rates.js';
import './runlist.js';
import './sheets.js';
import './speed.js';
import './synthesis.js';
import './tools.js';

async function start() {
  const dark = window.matchMedia('(prefers-color-scheme: dark)').matches;
  const given = document.documentElement.dataset.theme;
  document.documentElement.dataset.theme = given || keep.get('theme', dark ? 'dark' : 'light');
  const main = document.getElementById('main');
  add(main, h('p.muted', 'Loading…'));
  try {
    S.boot = await api('boot');
    S.jobs = (await api('jobs')).jobs;
  } catch (e) {
    clear(main, errorBox(e));
    return;
  }
  AROUND.push(r => nav(r.name), column);
  window.addEventListener('themechange', () => nav(route().name));
  window.addEventListener('hashchange', show);
  await show();
  summaries();
  // the app ends itself when no page asks for anything any more: a window in the background still counts as open
  if (S.boot.app) setInterval(() => api('awake').catch(() => {}), 240000);
  setInterval(() => (document.hidden && !notifies()) || S.snapshot || watch(), 9000);
}

start();
