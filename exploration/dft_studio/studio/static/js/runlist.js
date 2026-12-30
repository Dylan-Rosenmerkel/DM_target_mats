/* The page of all runs, and the two lists that can stand next to a page: the parts of an open run, and the runs to tick for a comparison. */
import { api, every } from './api.js';
import { MOST } from './compare.js';
import { toast } from './dialogs.js';
import { add, clear, h } from './dom.js';
import { select } from './fields.js';
import { byKeys, dayOf, listHead, LISTS, listSearch, relist } from './frame.js';
import { nav } from './menu.js';
import { openResults } from './open.js';
import { runPicture } from './picture.js';
import { head, tag } from './pieces.js';
import { page, show } from './route.js';
import { openChecks, remove } from './runs.js';
import { allRuns, goal, S, xcName } from './state.js';
import { active, program, progressBar, STATUS, statusTag } from './status.js';
import { ago, ang, chem, dur, formulas } from './text.js';

const RUN_FILTER = {
  all: ['All', () => true],
  active: ['Running', j => active(j.status)],
  done: ['Finished', j => j.status === 'done'],
  problem: ['Failed or stopped', j => ['failed', 'stopped'].includes(j.status)],
  draft: ['Drafts', j => ['draft', 'exported'].includes(j.status)],
  star: ['Starred', j => j.star],
};
const timeOf = j =>
  j.finished && j.started ? dur(j.finished - j.started) : j.elapsed_s != null ? dur(j.elapsed_s) : null;
const says = (j, text) =>
  `${j.name} ${j.formula} ${j.functional} ${xcName(j)} ${j.goal} ${goal(j.goal).name} ${j.note || ''}`
    .toLowerCase()
    .includes(text.trim().toLowerCase());

/* the runs of a set stand together, at the place of the newest one */
function bySet(L) {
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
}

/* what came out of a run, or how far it is */
function outcome(j) {
  if (j.status === 'running')
    return [
      progressBar(j.fraction),
      h('small', ang(j.label), j.eta_s != null && `, about ${dur(j.eta_s)} left`),
    ];
  if (j.status === 'done') return h('span', ang(j.headline || j.error || 'Finished'));
  return [statusTag(j.status), j.error && h('small', j.error)];
}

/* ---- all runs: one line each. What was asked, what came out, how, and when */
const runRow = (j, name) =>
  h(
    'a.runrow',
    { href: '#/run/' + encodeURIComponent(j.id) },
    runPicture(j),
    h(
      'span.what',
      h('b', j.star && h('span.star', { title: 'Starred' }, '★ '), formulas(name || j.step_label || j.name)),
      j.note && h('small.note', j.note.split('\n')[0]),
    ),
    h('span.came', outcome(j), j.warnings > 0 && h('small', tag('warn', 'Needs a look'))),
    h('span.how', h('small', xcName(j)), h('small', program(j))),
    h('span.when', h('small', ago(j.created)), h('small', timeOf(j) && `took ${timeOf(j)}`)),
  );

/* a set of runs: one line that unfolds, with its property sheet on top */
function setRow(g, open, on) {
  const { group, group_name } = g[0];
  const ended = g.filter(j => j.status === 'done').length;
  return h(
    'details.runset',
    { open },
    h(
      'summary.runrow',
      { onclick: e => on(!e.currentTarget.parentElement.open) }, // by hand: a search that unfolds it leaves no trace
      runPicture(g.find(j => j.picture) || g[0]),
      h('span.what', h('b', formulas(group_name || group))),
      h(
        'span.came',
        h('span', ended === g.length ? `${g.length} runs, all done` : `${ended} of ${g.length} runs done`),
      ),
      h('span.how', h('small', 'A set')),
      h('span.when', h('small', ago(g[0].created))),
    ),
    h(
      'div.inset',
      h(
        'a.runrow.all',
        { href: '#/sheet/' + encodeURIComponent(group) },
        h('span.what', h('b', 'Property sheet'), h('small', 'Every number of the set on one page')),
      ),
      [...g].reverse().map(j => runRow(j)),
    ),
  );
}

page('runs', box => {
  const mine = () => S.jobs || [];
  const M = (S.mem.runs = S.mem.runs || { filter: 'all', text: '', by: 'time', room: 40, open: new Set() });
  if (!mine().length) M.filter = 'examples';
  const chips = h('div.chips');
  const body = h('div.runtable');
  const source = () => (M.filter === 'examples' ? S.boot.examples : mine().filter(RUN_FILTER[M.filter][1]));
  const unfolds = g => {
    const { group } = g[0];
    const open = M.open.has(group) || (!!M.text && g.length > 0) || g.some(j => active(j.status));
    return setRow(g, open, on => M.open[on ? 'add' : 'delete'](group));
  };
  const listed = L => {
    const out = [];
    let title = null;
    let n = 0;
    const byMaterial = M.by === 'material';
    const rows = byMaterial
      ? [...new Set(L.map(j => j.formula))].flatMap(f =>
          L.filter(j => j.formula === f).map(j => [chem(f), f, [j]]),
        )
      : bySet(L).map(g => [dayOf(g[0].created), dayOf(g[0].created), g]);
    for (const [text, key, g] of rows) {
      if (n >= M.room) break;
      n += g.length;
      if (key !== title && (byMaterial || M.filter !== 'examples')) out.push(h('h3', text));
      title = key;
      out.push(
        g[0].group && !byMaterial ? unfolds(g) : g.map(j => runRow(j, byMaterial && goal(j.goal).name)),
      );
    }
    return [
      out,
      L.length > n &&
        h(
          'button.rest',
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
  const pickFilter = k => {
    M.filter = k;
    M.room = 40;
    draw();
  };
  const nothing = () => {
    if (M.filter === 'star' && !M.text)
      return 'Open a run and press the star next to its name to keep it here.';
    if (!M.text) return 'None at the moment.';
    const other = M.filter === 'examples' ? mine() : S.boot.examples;
    const n = other.filter(j => says(j, M.text)).length;
    return [
      'No run matches. ',
      n > 0 &&
        h(
          'button.sm',
          { onclick: () => pickFilter(M.filter === 'examples' ? 'all' : 'examples') },
          `${n} among ${M.filter === 'examples' ? 'your own runs' : 'the examples'}`,
        ),
    ];
  };
  function draw() {
    const kinds = Object.entries(RUN_FILTER)
      .map(([k, [name, fits]]) => [k, name, mine().filter(fits).length])
      .filter(([k, , n]) => n || k === M.filter);
    kinds.push(['examples', 'Examples', S.boot.examples.length]);
    clear(
      chips,
      kinds.map(([k, name, n]) =>
        h(
          'button.chip',
          { type: 'button', 'aria-pressed': String(k === M.filter), onclick: () => pickFilter(k) },
          name,
          ' ',
          h('small', n),
        ),
      ),
    );
    const L = source().filter(j => !M.text || says(j, M.text));
    clear(
      body,
      M.filter === 'examples' &&
        h(
          'p.muted',
          mine().length
            ? 'Finished runs that come with Studio.'
            : 'You have no runs of your own yet. These finished runs come with Studio: open one to see what a result looks like.',
        ),
      listed(L),
      !L.length && h('p.muted', nothing()),
      M.filter === 'problem' &&
        !S.snapshot &&
        L.length > 0 &&
        h(
          'button.rest',
          { onclick: () => remove(L).then(load) },
          L.length === 1 ? 'Delete this run' : `Delete these ${L.length} runs`,
        ),
    );
  }
  const load = async () => {
    S.jobs = (await api('jobs')).jobs;
    if (!box.isConnected) return;
    draw();
    nav('runs');
  };
  add(box, [
    head(
      'Runs',
      null,
      !S.snapshot && h('button', { onclick: () => openResults() }, 'Open results'),
      h('a.btn.primary', { href: '#/new' }, 'New calculation'),
    ),
    h(
      'div.finder',
      listSearch('Search by material, question, method or note', M.text, v => {
        M.text = v;
        draw();
      }),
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
    ),
    chips,
    body,
  ]);
  draw();
  S.redraw = draw;
  S.cleanup.push(() => (S.redraw = null));
  every(4000, () => mine().some(j => active(j.status)) && load().catch(() => {}));
});

/* ---- next to an open run: its parts, the way back, and other runs of the same set or crystal */
LISTS.contents = root => {
  let now = null; // the RunPage
  const body = byKeys(h('div.entries'));
  const entry = (href, name, text, more_) =>
    h('a.entry', { href, ...more_ }, h('span.what', h('b', name), text && h('small', text)));
  const relatives = job => {
    const others = allRuns().filter(j => j.id !== job.id);
    const L = others.filter(j => (job.group ? j.group === job.group : j.formula === job.formula));
    if (!L.length) return null;
    return [
      h('h3', job.group ? 'The same set' : ['More runs of ', chem(job.formula)]),
      job.group &&
        entry('#/sheet/' + encodeURIComponent(job.group), 'Property sheet', 'All numbers together'),
      (job.group ? L.reverse() : L)
        .slice(0, 9)
        .map(j =>
          entry(
            '#/run/' + encodeURIComponent(j.id),
            formulas(job.group ? j.step_label || j.name : goal(j.goal).name),
            j.status === 'done' ? ang(j.headline || '') : (STATUS[j.status] || [j.status])[0],
          ),
        ),
    ];
  };
  const draw = () => {
    if (!now) return clear(body);
    const { job } = now.d;
    const group = (title, about) => [
      h('h3', title),
      now.parts
        .filter(p => !!p.about === about)
        .map(p =>
          entry(now.address(p.id), [p.title, ' ', openChecks(p)], p.say, {
            'aria-current': p.id === now.part ? 'page' : null,
            onclick: e => {
              if (e.ctrlKey || e.metaKey || e.shiftKey) return;
              e.preventDefault();
              now.open(p.id);
            },
          }),
        ),
    ];
    return relist(body, group('Results', false), group('About this run', true), relatives(job));
  };
  add(root, [h('div.listhead', h('a.back', { href: '#/runs' }, '‹ All runs')), body]);
  return {
    mark(r) {
      if (now?.d.job.id === r.args[0]) return;
      now = null;
      draw();
    },
    show(page_) {
      now = page_;
      draw();
    },
  };
};

/* ---- next to a comparison: the finished runs to tick, those like the first chosen one on top */
LISTS.choices = root => {
  let ids = [];
  let text = '';
  const body = byKeys(h('div.entries'));
  const back = h('a.btn.sm', { href: '#/runs' }, 'Done');
  const entry = j =>
    h(
      'label.entry',
      h('input', {
        type: 'checkbox',
        value: j.id,
        checked: ids.includes(j.id),
        onchange: e => choose(j, e.target),
      }),
      h('span.what', h('b', formulas(j.step_label || j.name)), h('small', ang(j.headline || 'Finished'))),
      h('span.when', h('small', xcName(j))),
    );
  const choose = (j, box) => {
    if (box.checked && ids.length >= MOST) {
      box.checked = false;
      return toast(`At most ${MOST} runs fit into one chart.`);
    }
    const next = box.checked ? [...ids, j.id] : ids.filter(x => x !== j.id);
    history.replaceState(null, '', '#/compare/' + next.map(encodeURIComponent).join('/'));
    return show();
  };
  const draw = () => {
    const done = allRuns().filter(j => j.status === 'done');
    const first = done.find(j => j.id === ids[0]);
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
    const left = new Set(done.filter(j => !text || says(j, text) || ids.includes(j.id)));
    relist(
      body,
      groups.map(([title, fits]) => {
        const L = [...left].filter(fits);
        L.forEach(j => left.delete(j));
        return L.length > 0 && [h('h3', title), L.map(entry)];
      }),
    );
  };
  add(root, [
    listHead(
      'Runs to compare',
      listSearch('Search runs', '', v => {
        text = v;
        draw();
      }),
      h('div.row.tools_', h('span.small', `Tick up to ${MOST}.`), back),
    ),
    body,
  ]);
  return {
    mark(r) {
      ids = r.args.slice(0, MOST);
      back.href = '#/' + (ids[0] ? 'run/' + encodeURIComponent(ids[0]) : 'runs');
      draw();
    },
    draw,
  };
};
