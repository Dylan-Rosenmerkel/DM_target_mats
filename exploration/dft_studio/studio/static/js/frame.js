/* The column between the menu and the page: the runs, materials, questions or articles that the page belongs to. It stays while one goes
   from entry to entry. In a narrow window it is a page of its own. */
'use strict';
const ROOM = matchMedia('(min-width: 1240px)'); // menu, column and page next to each other; app.css knows the same width
const LIST_OF = {
  runs: 'runs',
  run: 'runs',
  sheet: 'runs',
  compare: 'runs',
  material: 'materials',
  new: 'questions',
  guide: 'guide',
};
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
  document.body.classList.toggle('index', r.name === 'runs' || (r.name === 'guide' && !r.args.length));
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

/* crossing the border between the two layouts: the page of the runs shows a run in one and only the list in the other */
ROOM.addEventListener('change', () => ['runs', 'compare'].includes(route().name) && show());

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

/* ---- runs */
const RUN_FILTER = {
  all: ['All runs', () => true],
  active: ['Active', j => active(j.status)],
  done: ['Finished', j => j.status === 'done'],
  problem: ['Failed or stopped', j => ['failed', 'stopped'].includes(j.status)],
  draft: ['Drafts', j => ['draft', 'exported'].includes(j.status)],
  star: ['Starred', j => j.star],
};
const timeOf = j =>
  j.finished && j.started ? dur(j.finished - j.started) : j.elapsed_s != null ? dur(j.elapsed_s) : null;

/* what is known about a run in two lines; a wide list also shows its picture and how long it took */
function runEntry(j, { open, chosen, choose, material }) {
  const state =
    j.status === 'running'
      ? [progressBar(j.fraction), h('small', ang(j.label), j.eta_s != null && `, about ${dur(j.eta_s)} left`)]
      : j.status === 'done'
        ? h('small.result', ang(j.headline || j.error || 'Finished'))
        : h('small', statusTag(j.status), j.error && [' ', j.error]);
  const name = j.step_label || j.name;
  const inside = [
    runPicture(j),
    h(
      'span.what',
      h(
        'b',
        j.star && h('span.star', { title: 'Starred' }, '★ '),
        formulas(material ? goal(j.goal).name : name),
      ),
      state,
      j.warnings > 0 && h('small', tag('warn', 'Needs a look')),
      j.note && h('small.note', j.note.split('\n')[0]),
    ),
    h('span.how', h('small', xcName(j)), h('small', program(j))),
    h(
      'span.when',
      h('small', { title: timeOf(j) && `Took ${timeOf(j)}` }, ago(j.created).replace(' ago', '')),
      h('small.xc', xcName(j)),
    ),
  ];
  return choose
    ? h(
        'label.entry.run',
        h('input', { type: 'checkbox', value: j.id, checked: chosen, onchange: e => choose(j, e.target) }),
        inside,
      )
    : h('a.entry.run', { href: '#/run/' + j.id, 'aria-current': open ? 'page' : null }, inside);
}

LISTS.runs = root => {
  const M = (S.mem.runs = S.mem.runs || { filter: 'all', text: '', by: 'time', room: 40 });
  const body = byKeys(h('div.entries'));
  const controls = h('div.row.tools_');
  let at = { name: 'runs', args: [] };
  let now = null; // the run that is open
  const comparing = () => at.name === 'compare';
  const found = j =>
    !M.text ||
    `${j.name} ${j.formula} ${j.functional} ${xcName(j)} ${j.goal} ${goal(j.goal).name} ${j.note || ''}`
      .toLowerCase()
      .includes(M.text.trim().toLowerCase());
  const entry = (j, a) => runEntry(j, { open: j.id === now, ...a });

  /* for the comparison: the finished runs, those like the first chosen one on top */
  const choices = () => {
    const ids = at.args.slice(0, MOST);
    const done = allRuns().filter(j => j.status === 'done');
    const first = done.find(j => j.id === ids[0]);
    const choose = (j, box) => {
      if (box.checked && ids.length >= MOST) {
        box.checked = false;
        return toast(`At most ${MOST} runs fit into one chart.`);
      }
      const next = box.checked ? [...ids, j.id] : ids.filter(x => x !== j.id);
      history.replaceState(null, '', '#/compare/' + next.map(encodeURIComponent).join('/'));
      return show();
    };
    const what = j => goal(j.goal).name;
    const groups = first
      ? [
          [
            [what(first), ' of ', chem(first.formula)],
            j => j.goal === first.goal && j.formula === first.formula,
          ],
          [['Other runs of ', chem(first.formula)], j => j.formula === first.formula],
          [[what(first), ' of other materials'], j => j.goal === first.goal],
          ['All other runs', () => true],
        ]
      : [['Finished runs', () => true]];
    const left = new Set(done.filter(j => found(j) || ids.includes(j.id)));
    return groups.map(([title, fits]) => {
      const L = [...left].filter(fits);
      L.forEach(j => left.delete(j));
      return L.length > 0 && [h('h3', title), L.map(j => entry(j, { choose, chosen: ids.includes(j.id) }))];
    });
  };

  /* the runs of a set stand together, at the place of the newest one */
  const newest = L => {
    const out = [];
    const sets = new Map();
    for (const j of L) {
      if (!j.group) out.push([j]);
      else if (sets.has(j.group)) sets.get(j.group).push(j);
      else {
        sets.set(j.group, [j]);
        out.push(sets.get(j.group));
      }
    }
    return out;
  };
  const setOf = g => {
    const ended = g.filter(j => j.status === 'done').length;
    return h(
      'div.set',
      h(
        'a.entry.sheet',
        {
          href: '#/sheet/' + encodeURIComponent(g[0].group),
          'aria-current': at.name === 'sheet' && at.args[0] === g[0].group ? 'page' : null,
        },
        h('b', formulas(g[0].group_name || g[0].group)),
        h('small', `Property sheet, ${ended} of ${g.length} done`),
      ),
      [...g].reverse().map(j => entry(j)),
    );
  };
  const listed = L => {
    const out = [];
    let title = null;
    let n = 0;
    const kinds = [...new Set(L.map(j => j.formula))];
    const rows =
      M.by === 'material'
        ? kinds.flatMap(f => L.filter(j => j.formula === f).map(j => [chem(f), f, [j]]))
        : newest(L).map(g => [dayOf(g[0].created), dayOf(g[0].created), g]);
    for (const [text, key, g] of rows) {
      if (n >= M.room) break;
      n += g.length;
      if (key !== title) out.push(h('h3', text));
      title = key;
      out.push(
        g[0].group && M.by !== 'material'
          ? setOf(g)
          : g.map(j => entry(j, { material: M.by === 'material' })),
      );
    }
    return [
      out,
      L.length > n &&
        h(
          'button.sm.rest',
          {
            onclick: () => {
              M.room = n + 60;
              draw();
            },
          },
          `Show earlier runs (${L.length - n} more)`,
        ),
    ];
  };

  const sheetOfExamples = () => at.name === 'sheet' && S.boot.examples.some(j => j.group === at.args[0]);
  function draw() {
    const jobs = S.jobs || [];
    if (comparing()) return relist(body, choices());
    const L = jobs.filter(j => RUN_FILTER[M.filter][1](j) && found(j));
    const place = L.findIndex(j => j.id === now);
    if (place >= M.room) M.room = place + 20;
    return relist(
      body,
      M.filter === 'problem' &&
        !S.snapshot &&
        L.length > 0 &&
        h(
          'button.sm.rest',
          { onclick: () => remove(L).then(load) },
          L.length === 1 ? 'Delete this run' : `Delete these ${L.length} runs`,
        ),
      jobs.length > 0 &&
        !L.length &&
        h(
          'p.muted.small',
          M.filter === 'star' && !M.text
            ? 'Open a run and press the star next to its name to keep it here.'
            : 'No run matches.',
        ),
      !jobs.length && h('p.muted.small', 'Your calculations will be listed here, with live progress.'),
      listed(L),
      S.boot.examples.length > 0 &&
        h(
          'details.examples',
          { open: !jobs.length || (now && isExample(now)) || sheetOfExamples() || (!!M.text && !L.length) },
          h('summary', h('h3', 'Examples'), h('small.muted', 'finished runs that come with Studio')),
          newest(S.boot.examples.filter(found)).map(g => (g.length > 1 ? setOf(g) : entry(g[0]))),
        ),
    );
  }
  const load = async () => {
    S.jobs = (await api('jobs')).jobs;
    draw();
    nav(route().name);
  };
  const drawControls = () =>
    clear(
      controls,
      comparing()
        ? [
            h('span.small', 'Tick the runs to compare.'),
            h(
              'a.btn.sm',
              { href: '#/' + (at.args[0] ? 'run/' + encodeURIComponent(at.args[0]) : 'runs') },
              'Done',
            ),
          ]
        : [
            select(
              Object.entries(RUN_FILTER).map(([k, [t]]) => [k, t]),
              M.filter,
              v => {
                M.filter = v;
                draw();
              },
              { 'aria-label': 'Which runs' },
            ),
            select(
              [
                ['time', 'Newest first'],
                ['material', 'By material'],
              ],
              M.by,
              v => {
                M.by = v;
                draw();
              },
              { 'aria-label': 'Order' },
            ),
          ],
    );
  add(root, [
    listHead(
      'Runs',
      listSearch('Search runs', M.text, v => {
        M.text = v;
        draw();
      }),
      controls,
    ),
    body,
    h(
      'div.listfoot',
      h('a.btn.sm', { href: '#/new' }, 'New calculation'),
      !S.snapshot && h('button.sm', { onclick: () => openResults() }, 'Open results'),
    ),
  ]);
  const clock = setInterval(() => {
    if (!document.hidden && (S.jobs || []).some(j => active(j.status))) load().catch(() => {});
  }, 4000);
  return {
    mark(r) {
      const was = at.name;
      at = r;
      if (r.name === 'runs') now = ROOM.matches ? newestRun()?.id : null;
      else now = r.name === 'run' ? r.args[0] : null;
      if (was !== r.name || !controls.firstChild) drawControls();
      draw();
      reveal(root);
    },
    draw,
    stop: () => clearInterval(clock),
  };
};
/* the run that the page "Runs" opens with */
const newestRun = () =>
  (S.jobs || []).find(j => j.status !== 'draft') || (S.jobs || [])[0] || S.boot.examples[0];

/* ---- materials: the same search and shelf as on the page with the pictures */
LISTS.materials = root => {
  const M = S.mem;
  M.me = M.me || new Set();
  let now = null;
  let room = 60;
  const body = byKeys(h('div.entries'));
  const count = h('small.muted');
  const draw = () => {
    const L = foundMaterials(M.mq || '', M.mf || 'all', M.me);
    const place = L.findIndex(m => m.id === now);
    if (place >= room) room = place + 20;
    count.textContent = `${L.length} ${L.length === 1 ? 'material' : 'materials'}`;
    relist(
      body,
      L.slice(0, room).map(m =>
        h(
          'a.entry.crystal_',
          { href: '#/material/' + m.id, 'aria-current': m.id === now ? 'page' : null },
          h('span.shot', crystal(m.id, m.name)),
          h('span.what', h('b', nameOf_(m)), h('small', kindOf(m))),
          h(
            'span.when',
            h('small', m.gap_exp > 0 ? `${fmt(m.gap_exp, 3)} eV` : m.gap_exp === 0 ? 'metal' : ''),
          ),
        ),
      ),
      L.length > room &&
        h(
          'button.sm.rest',
          {
            onclick: () => {
              room += 100;
              draw();
            },
          },
          `Show more (${L.length - room} left)`,
        ),
      !L.length && h('p.muted.small', 'No material matches.'),
    );
  };
  add(root, [
    listHead(
      'Materials',
      listSearch('Formula, name or gap<0.5', M.mq || '', v => {
        M.mq = v;
        room = 60;
        draw();
      }),
      h(
        'div.row.tools_',
        select(
          FILTERS,
          M.mf || 'all',
          v => {
            M.mf = v;
            room = 60;
            draw();
          },
          { 'aria-label': 'Kind of material' },
        ),
        count,
      ),
    ),
    body,
    h(
      'div.listfoot',
      h('a.btn.sm', { href: '#/materials' }, 'All with pictures'),
      !S.snapshot && h('button.sm', { onclick: () => addDialog() }, 'Add a material'),
    ),
  ]);
  return {
    mark(r) {
      now = r.args[0];
      draw();
      reveal(root);
    },
    draw,
  };
};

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
