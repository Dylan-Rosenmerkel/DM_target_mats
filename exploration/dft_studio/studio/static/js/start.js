/* Navigation, theme and start-up. Loaded last. */
'use strict';
const ICON = {
  home: '<path d="M4 20V10l8-6 8 6v10h-6v-6h-4v6z"/>',
  gallery: '<path d="M3 5h18v14H3z"/><path d="M3 16l5-5 4 4 3-3 6 5"/><circle cx="15.5" cy="9" r="1.4"/>',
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
  tools: '<path d="M4 9h16v11H4zM9 9V5h6v4M4 14h16"/>',
  neutrons: '<circle cx="12" cy="12" r="2.6"/><path d="M2 12h5M17 7l4-4M17 17l4 4M15.5 12H22"/>',
  toolbox: '<path d="M14 7a4 4 0 0 1 5-4l-2.5 2.5 2 2L21 5a4 4 0 0 1-5 5L8 18a2 2 0 0 1-3-3z"/>',
  own: '<path d="M4 4h7v7H4zM13 13h7v7h-7zM4 13h7v7H4z"/><path d="M16.5 4v7M13 7.5h7"/>',
  methods: '<path d="M4 5h16M4 10h16M4 15h10M4 20h7"/>',
  speed: '<path d="M4 17a8 8 0 1 1 16 0"/><path d="M12 17l4-6"/>',
  guide: '<path d="M5 4h10a4 4 0 0 1 4 4v12H9a4 4 0 0 1-4-4z"/><path d="M9 9h6M9 13h6"/>',
  help: '<circle cx="12" cy="12" r="9"/><path d="M9.4 9.4a2.7 2.7 0 1 1 3.9 2.6c-.9.5-1.3 1-1.3 2M12 17v.1"/>',
  settings:
    '<circle cx="12" cy="12" r="3"/><path d="M12 3v3M12 18v3M3 12h3M18 12h3M5.6 5.6l2.1 2.1M16.3 16.3l2.1 2.1M5.6 18.4l2.1-2.1M16.3 7.7l2.1-2.1"/>',
};
/* the menu: [page, name, pages inside it]. Those are listed while one of them is open; before that the page itself introduces them */
const MENU = [
  ['home', 'Start'],
  ['new', 'New calculation'],
  ['runs', 'Runs'],
  ['materials', 'Materials'],
  ['gallery', 'Gallery'],
  ['tools', 'Tools', WORKPLACES.map(([id, name]) => [id, name])],
  [
    'guide',
    'Guide',
    [
      ['methods', 'Functionals, programs'],
      ['speed', 'Speed'],
    ],
  ],
  ['settings', 'Settings'],
];
const PAGES = MENU.flatMap(([id, name, inside = []]) => [[id, name], ...inside]);
/* always in sight at the top of a narrow window */
const ALWAYS = {
  home: 'Start',
  new: 'New',
  runs: 'Runs',
  materials: 'Materials',
  gallery: 'Gallery',
  tools: 'Tools',
};
const PARENT = { material: 'materials', run: 'runs', sheet: 'runs', compare: 'runs', report: 'runs' };

/* unfolded: whether the menu of a phone is open, which it is no more on another page */
function nav(name, unfolded = false) {
  const here = PARENT[name] || (S.pages[name] ? name : 'home');
  const top = MENU.find(([id, , inside = []]) => id === here || inside.some(x => x[0] === here))?.[0];
  const busy = (S.jobs || []).filter(j => j.status === 'running').length;
  const root = document.getElementById('nav');
  root.classList.toggle('unfolded', unfolded);
  const count = () => busy > 0 && h('span.badge', { title: `${busy} running` }, busy);
  const dark = document.documentElement.dataset.theme === 'dark';
  const menu = h(
    'button.sm#menu',
    {
      'aria-expanded': String(unfolded),
      onclick: () => menu.setAttribute('aria-expanded', String(root.classList.toggle('unfolded'))),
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
    h(
      'button.aid_',
      { type: 'button', onclick: showHelp, title: 'What can I do here? (?)' },
      icon(ICON.help),
      h('span', 'Help', h('i', ' on this page')),
    ),
    menu,
    h(
      'div.quick',
      Object.entries(ALWAYS).map(([id, t]) =>
        h('a', { href: '#/' + id, 'aria-current': id === top ? 'page' : null }, t, id === 'runs' && count()),
      ),
    ),
    MENU.map(([id, t, inside = []]) => [
      h(
        'a.nl',
        {
          href: '#/' + id,
          'aria-current': id === here ? 'page' : null,
          class: id === 'guide' ? 'apart' : null,
        },
        icon(ICON[id]),
        t,
        id === 'runs' && count(),
      ),
      id === top &&
        inside.map(([i, name_]) =>
          h('a.nl.inside', { href: '#/' + i, 'aria-current': i === here ? 'page' : null }, name_),
        ),
    ]),
    h(
      'div.foot',
      S.snapshot &&
        h('p.small.muted', 'Preview with recorded answers. New calculations need the program itself.'),
      h(
        'button.sm',
        { onclick: () => setTheme(dark ? 'light' : 'dark') },
        dark ? 'Light background' : 'Dark background',
      ),
    ),
  );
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
  // the app ends itself when no page asks for anything any more: a window in the background still counts as open
  if (S.boot.app) setInterval(() => api('awake').catch(() => {}), 240000);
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
    const badge = document.querySelector('#nav .nl .badge');
    if (String(now || '') !== (badge ? badge.textContent : ''))
      nav(route().name, document.getElementById('nav').classList.contains('unfolded'));
    if (S.jobs.some(j => old.get(j.id) !== j.status)) S.redraw?.();
  } catch (e) {
    console.warn(e);
  }
}
start();
