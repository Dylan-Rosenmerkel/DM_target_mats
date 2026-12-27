/* The menu. */
import { setTheme } from './colors.js';
import { clear, h, icon } from './dom.js';
import { MAC, quickFind } from './find.js';
import { showHelp } from './help.js';
import { ALWAYS, ICON, MENU, PARENT } from './pages.js';
import { S } from './state.js';

/* unfolded: whether the menu of a phone is open, which it is no more on another page */
export function nav(name, unfolded = false) {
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
