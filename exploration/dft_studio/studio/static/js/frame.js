/* The column between the menu and the page: the parts of an open run, the runs of a comparison, the articles of the guide. It stays while one
   goes from entry to entry. */
'use strict';
const ROOM = matchMedia('(min-width: 1240px)'); // menu, column and page next to each other; app.css knows the same width
const LIST_OF = { run: 'contents', compare: 'choices', guide: 'guide' };
const LISTS = {}; // name: root => {mark(route), stop()}; mark shows which entry is open

function column(r) {
  const name = LIST_OF[r.name];
  const root = document.getElementById('list');
  const now = S.list;
  if (now && now.name !== name) {
    now.stop?.();
    S.list = null;
    clear(root);
  }
  document.body.classList.toggle('listed', !!name);
  /* in a narrow window the list of the articles is the first page of the guide */
  document.body.classList.toggle('index', r.name === 'guide' && !r.args.length);
  if (!name) return;
  if (!S.list) S.list = { name, ...LISTS[name](root) };
  S.list.mark?.(r);
}
/* how much room the page itself has: app.css lays its parts out by these classes. Without the column a page is wider in the same window */
new ResizeObserver(([{ contentRect }]) => {
  if (!contentRect.width) return;
  document.body.classList.toggle('mid', contentRect.width < 830);
  document.body.classList.toggle('slim', contentRect.width < 640);
}).observe(document.getElementById('main'));

/* crossing the border between the two layouts: a comparison has a button in one and a list in the other */
ROOM.addEventListener('change', () => route().name === 'compare' && show());

/* the entry that is open, brought into view without moving the page */
function reveal(root) {
  const e = root.querySelector('[aria-current="page"]');
  if (!e || !ROOM.matches) return;
  const box = e.closest('.entries');
  const [a, b] = [e, box].map(x => x.getBoundingClientRect());
  if (a.top < b.top || a.bottom > b.bottom) box.scrollTop += a.top - b.top - b.height / 3;
}

/* the arrow keys go from entry to entry */
function byKeys(box) {
  box.addEventListener('keydown', e => {
    const step = { ArrowDown: 1, ArrowUp: -1 }[e.key];
    if (!step || e.target.matches('input[type=search], select')) return;
    const L = [...box.querySelectorAll('.entry')].filter(x => x.offsetParent);
    const next = L[L.findIndex(x => x.contains(e.target)) + step];
    if (!next) return;
    e.preventDefault();
    (next.matches('a, button') ? next : next.querySelector('input')).focus();
  });
  return box;
}

/* new entries for a list. Who went through it with the keys stays at the same entry */
function relist(body, ...entries) {
  const id = e => e?.href || e?.querySelector('input')?.value || e?.querySelector('b')?.textContent;
  const at = body.contains(document.activeElement) && id(document.activeElement.closest('.entry'));
  clear(body, ...entries);
  if (!at) return;
  const e = [...body.querySelectorAll('.entry')].find(x => id(x) === at);
  (e?.querySelector('input') || e)?.focus({ preventScroll: true });
}

const listHead = (title, ...parts) => h('div.listhead', h('h2', title), parts);
const listSearch = (text, value, on) =>
  h('input', {
    type: 'search',
    placeholder: text,
    'aria-label': text,
    value,
    oninput: e => on(e.target.value),
  });

/* the day of a run in words: today, yesterday, the last seven days, then months */
function dayOf(t) {
  const day = d => new Date(d.getFullYear(), d.getMonth(), d.getDate()).getTime();
  const then = new Date(1000 * t);
  const back = Math.round((day(new Date()) - day(then)) / 864e5);
  if (back <= 0) return 'Today';
  if (back === 1) return 'Yesterday';
  if (back < 7) return 'Last seven days';
  return then.toLocaleDateString('en-GB', { month: 'long', year: 'numeric' });
}

/* ---- the guide */
LISTS.guide = root => {
  let now = null;
  let text = '';
  const body = byKeys(h('div.entries'));
  const draw = () => {
    const fits = a => words(text).every(w => `${a.title} ${a.text}`.toLowerCase().includes(w));
    const L = ARTICLES.filter(fits);
    const one = (id, title) =>
      h(
        'a.entry',
        { href: '#/guide/' + id, 'aria-current': id === now ? 'page' : null },
        h('span.what', title),
      );
    relist(
      body,
      [...new Set(L.map(a => a.group))].map(g => [
        h('h3', g),
        L.filter(a => a.group === g).map(a => one(a.id, a.title)),
      ]),
      !text && [h('h3', 'Look up'), one('words', 'Words explained')],
      !L.length && h('p.muted.small', 'No article says that.'),
    );
  };
  add(root, [
    listHead(
      'Guide',
      listSearch('Search the guide', '', v => {
        text = v;
        draw();
      }),
    ),
    body,
  ]);
  return {
    mark(r) {
      now = r.args[0] || (ROOM.matches ? 'start' : null);
      draw();
      reveal(root);
    },
  };
};
