/* Navigation, theme and start-up. Loaded last. */
'use strict';
const ICON = {
  home: '<path d="M4 20V10l8-6 8 6v10h-6v-6h-4v6z"/>',
  materials: '<path d="M12 3l8 4.5v9L12 21l-8-4.5v-9z"/><path d="M4 7.5l8 4.5 8-4.5M12 12v9"/>',
  new: '<path d="M12 5v14M5 12h14"/>',
  runs: '<path d="M4 19V9M10 19V5M16 19v-7M21 19H3"/>',
  interfaces: '<path d="M3 5h8v14H3zM13 5h8v14h-8z"/>',
  defects:
    '<circle cx="6" cy="6" r="2"/><circle cx="18" cy="6" r="2"/><circle cx="6" cy="18" r="2"/><circle cx="18" cy="18" r="2"/><circle cx="12" cy="12" r="3.2" fill="currentColor"/>',
  hops: '<circle cx="5" cy="17" r="2.4"/><circle cx="19" cy="17" r="2.4"/><path d="M5 11c2-8 12-8 14 0M19 11l-3-1M19 11l1-3"/>',
  synthesis:
    '<path d="M9 3h6M10 3v6L4.8 18a2 2 0 0 0 1.8 3h10.8a2 2 0 0 0 1.8-3L14 9V3"/><path d="M7.5 15h9"/>',
  rates: '<path d="M3 19c4 0 5-13 9-13s4 13 9 13"/><path d="M3 21h18"/>',
  toolbox: '<path d="M14 7a4 4 0 0 1 5-4l-2.5 2.5 2 2L21 5a4 4 0 0 1-5 5L8 18a2 2 0 0 1-3-3z"/>',
  own: '<path d="M4 4h7v7H4zM13 13h7v7h-7zM4 13h7v7H4z"/><path d="M16.5 4v7M13 7.5h7"/>',
  methods: '<path d="M4 5h16M4 10h16M4 15h10M4 20h7"/>',
  speed: '<path d="M4 17a8 8 0 1 1 16 0"/><path d="M12 17l4-6"/>',
  guide: '<path d="M5 4h10a4 4 0 0 1 4 4v12H9a4 4 0 0 1-4-4z"/><path d="M9 9h6M9 13h6"/>',
  settings:
    '<circle cx="12" cy="12" r="3"/><path d="M12 3v3M12 18v3M3 12h3M18 12h3M5.6 5.6l2.1 2.1M16.3 16.3l2.1 2.1M5.6 18.4l2.1-2.1M16.3 7.7l2.1-2.1"/>',
};
const PAGES = [
  ['home', 'Start'],
  ['materials', 'Materials'],
  ['new', 'New calculation'],
  ['runs', 'Runs'],
  'Tools',
  ['interfaces', 'Interfaces'],
  ['defects', 'Defects and doping'],
  ['hops', 'Hops and barriers'],
  ['synthesis', 'Can it be made?'],
  ['rates', 'Rate Lab'],
  ['toolbox', 'Toolbox'],
  ['own', 'Add your own'],
  'Reference',
  ['guide', 'Guide'],
  ['methods', 'Methods'],
  ['speed', 'Speed'],
  ['settings', 'Settings'],
];
const PARENT = { material: 'materials', run: 'runs', sheet: 'runs', compare: 'runs' };

/* opens every section of the page; pressed again, closes them */
function allSections(e) {
  const L = [...document.querySelectorAll('main details.more')].filter(d => d.offsetParent);
  const closed = L.filter(d => !d.open);
  for (const d of closed.length ? closed : L) d.firstChild.click();
  e.target.textContent = closed.length ? 'Close all sections' : 'Open all sections';
}

function nav(name) {
  const here = PARENT[name] || (S.pages[name] ? name : 'home');
  const busy = (S.jobs || []).filter(j => j.status === 'running').length;
  const root = document.getElementById('nav');
  root.classList.remove('open');
  const dark = document.documentElement.dataset.theme === 'dark';
  const menu = h(
    'button.sm#menu',
    {
      'aria-expanded': 'false',
      onclick: () => menu.setAttribute('aria-expanded', String(root.classList.toggle('open'))),
    },
    'Menu',
  );
  clear(
    root,
    h(
      'a.brand',
      { href: '#/home' },
      icon(
        '<path d="M3 3c3.5 0 5 6 9 6s5.5-6 9-6" stroke="var(--empty)" stroke-width="2.6"/><path d="M3 21c3.5 0 5-6 9-6s5.5 6 9 6" stroke="var(--filled)" stroke-width="2.6"/>',
      ),
      'DFT Studio',
    ),
    h(
      'button.seek',
      { onclick: quickFind, title: 'Find anything' },
      icon('<circle cx="11" cy="11" r="6"/><path d="M15.5 15.5L20 20"/>'),
      h('span', 'Find'),
      h('kbd', MAC ? '⌘ K' : 'Ctrl K'),
    ),
    menu,
    PAGES.map(p =>
      Array.isArray(p)
        ? h(
            'a.nl',
            { href: '#/' + p[0], 'aria-current': p[0] === here ? 'page' : null },
            icon(ICON[p[0]]),
            p[1],
            p[0] === 'runs' && busy > 0 && h('span.badge', { title: `${busy} running` }, busy),
          )
        : h('div.sec', p),
    ),
    h(
      'div.foot',
      S.snapshot &&
        h('p.small.muted', 'Preview with recorded answers. New calculations need the program itself.'),
      programsLine(),
      h('button.sm', { onclick: allSections }, 'Open all sections'),
      h(
        'button.sm',
        { onclick: () => setTheme(dark ? 'light' : 'dark') },
        dark ? 'Light background' : 'Dark background',
      ),
    ),
  );
}

/* in the app the window opens before the DFT programs are there: how far they are, at the foot of the navigation */
function programsLine() {
  const s = S.boot && S.boot.setup;
  if (!s || s.state === 'done') return null;
  if (s.state === 'failed')
    return h(
      'div.setup',
      { role: 'alert' },
      h('p.small', s.text),
      h(
        'button.sm',
        {
          onclick: guard(async () => {
            S.boot.setup = await api('install_again', {});
            followSetup();
          }),
        },
        'Try again',
      ),
    );
  return h(
    'div.setup',
    h('p.small', 'Setting up the DFT programs'),
    h('progress', { max: 1, value: s.part || 0, 'aria-label': 'Setting up the DFT programs' }),
    h('p.small.muted', s.text),
  );
}
async function followSetup() {
  if (S.boot.setup?.state !== 'running') return;
  const root = document.getElementById('nav');
  while (S.boot.setup?.state === 'running') {
    const old = root.querySelector('.setup');
    if (old) old.replaceWith(programsLine());
    else nav(route().name);
    await new Promise(r => setTimeout(r, 2000));
    try {
      S.boot.setup = await api('setup');
    } catch (e) {
      console.warn(e);
    }
  }
  if (S.boot.setup?.state === 'done') {
    const r = await api('settings', {}); // asks the programs for their versions again
    S.boot.status = r.status;
    S.boot.pseudo_set = r.pseudo_set;
    toast('All DFT programs are ready.');
  }
  nav(route().name);
}

function setTheme(t) {
  document.documentElement.dataset.theme = t;
  keep.set('theme', t);
  window.dispatchEvent(new Event('themechange'));
  nav(route().name);
}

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
  window.addEventListener('hashchange', show);
  await show();
  summaries();
  followSetup();
  // the app ends itself when no page asks for anything any more: a window in the background still counts as open
  if (S.boot.app) setInterval(() => api('setup').catch(() => {}), 240000);
  setInterval(() => (document.hidden && !notifies()) || S.snapshot || watch(), 9000);
}

/* right after an update of Studio the headlines of finished runs are worked out again: lists get them when they are ready */
async function summaries() {
  const wait = L => (L || []).some(j => j.pending);
  if (S.snapshot || !(wait(S.jobs) || wait(S.boot.examples))) return;
  while (wait(S.jobs) || wait(S.boot.examples)) {
    await new Promise(r => setTimeout(r, 1500));
    try {
      S.jobs = (await api('jobs')).jobs;
      S.boot.examples = (await api('examples')).examples;
      S.list?.draw?.();
    } catch (e) {
      console.warn(e);
      return;
    }
  }
  const busy = document.activeElement?.matches('input, textarea, select');
  if (!busy && route().name === 'home') show();
}

/* messages of the browser when a run ends while the page is in the background: a choice of this browser */
const notifies = () => keep.get('notify', false) && window.Notification?.permission === 'granted';
async function setNotify(on) {
  if (on && (await Notification.requestPermission()) !== 'granted')
    throw new Error('The browser does not allow messages from this page. Its site settings can change that.');
  keep.set('notify', on);
  if (on) toast('This browser will tell you when a run ends, also while the page is in the background.');
  return on;
}

/* keeps the number of active runs up to date and says when one ends */
async function watch() {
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
    const badge = document.querySelector('#nav .badge');
    if (String(now || '') !== (badge ? badge.textContent : '')) nav(route().name);
    if (S.list?.name === 'runs' && S.jobs.some(j => old.get(j.id) !== j.status)) S.list.draw();
  } catch (e) {
    console.warn(e);
  }
}
start();
