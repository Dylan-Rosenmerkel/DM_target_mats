/* What goes into a paper: the methods paragraph of a run with its references, and a page with all numbers and figures to print. */
import { api } from './api.js';
import { copy, guard, save, toast } from './dialogs.js';
import { add, h } from './dom.js';
import { doi, head, items, kv, link, table, tag } from './pieces.js';
import { page } from './route.js';
import { sectionsOf, settingsTable } from './sections.js';
import { goal, xcName } from './state.js';
import { LEVEL, program } from './status.js';
import { ang, chem, formulas, sentence } from './text.js';
import { viewer } from './viewer.js';

/* d: what /api/report returned */
function references(d) {
  return h(
    'ol.refs',
    d.references.map(r => h('li', doi([r.text, r.doi]))),
  );
}
const plainReport = (d, name) =>
  [
    ...d.runs.map((r, i) => (name ? name(r, i) + '\n' : '') + r.methods),
    d.references.map((r, i) => `[${i + 1}] ${r.text}. https://doi.org/${r.doi}`).join('\n'),
  ].join('\n\n');
export function methodsBox(d) {
  return h(
    'div.gap',
    h('p.prose', d.runs[0].methods),
    references(d),
    h(
      'div.row',
      h('button.sm', { onclick: () => copy(plainReport(d)) }, 'Copy text'),
      h('button.sm', { onclick: () => save('references.bib', d.bibtex) }, 'BibTeX'),
    ),
    h(
      'p.muted.small',
      'Made from the settings of this run. Read it once against what you did before you print it.',
    ),
  );
}

/* the numbers of a section, its charts and its table, all in the open */
function reportSection(s, draw) {
  const shown = s.table && s.table.rows.slice(0, 24);
  return h(
    'section.gap',
    h('h3', s.title),
    s.items.length > 0 && items(s.items),
    draw(s.id),
    shown &&
      table(
        s.table.cols.map(ang),
        shown.map(r => r.map(x => (x == null ? '–' : x))),
      ),
    shown &&
      shown.length < s.table.rows.length &&
      h(
        'p.muted.small',
        `The first ${shown.length} of ${s.table.rows.length} rows. The CSV file of the run has all.`,
      ),
    s.note && h('p.note', ang(s.note)),
  );
}
function reportRun(d, text, alone) {
  const { job } = d;
  const { list, draw } = sectionsOf(d);
  const view = viewer(d.view, { bare: true, still: true, height: 210 });
  view.spin = false;
  const problems = (d.trust || []).filter(t => t.level !== 'ok');
  const passed = (d.trust || []).filter(t => t.level === 'ok').map(t => sentence(t.title));
  return h(
    'article.gap',
    !alone && h('h2', formulas(job.step_label || job.name)),
    h(
      'div.grid.masthead',
      h(
        'div.gap',
        kv([
          ['Material', chem(job.formula)],
          ['Calculation', goal(job.goal).name],
          ['Method', `${xcName(job.params)}, ${program(job, true)}`],
          ['Finished', d.state.finished && new Date(1000 * d.state.finished).toLocaleDateString()],
          ['Result', d.headline && ang(d.headline)],
        ]),
        job.note && h('p.remark', job.note),
      ),
      view.el,
    ),
    list.map(s => reportSection(s, draw)),
    (problems.length > 0 || passed.length > 0) &&
      h(
        'section.gap',
        h('h3', 'Checks'),
        problems.length > 0 &&
          h(
            'div.trust',
            problems.map(t =>
              h(
                'div',
                tag(LEVEL[t.level][1], LEVEL[t.level][0]),
                h('div', h('b', t.title), h('div.small.muted', ang(t.text))),
              ),
            ),
          ),
        passed.length > 0 && h('p.small', `Passed: ${passed.join(', ')}.`),
      ),
    h('section.gap', h('h3', 'Methods'), h('p.prose', text)),
    h('section.gap.fine', h('h3', 'Settings'), settingsTable(job)),
  );
}

/* prints the page once everything on it is drawn */
async function printed(box) {
  const pending = () => box.querySelector('.report .wait');
  if (pending()) toast('Finishing the pictures first');
  for (let i = 0; i < 300 && pending(); i++) await new Promise(r => setTimeout(r, 100));
  window.print();
}

/* #/report/ID or #/report/sheet/GROUP */
page('report', async (box, r) => {
  let ids = r.args;
  let name = null;
  if (ids[0] === 'sheet') {
    const s = await api('sheet?group=' + encodeURIComponent(ids[1]));
    ids = s.jobs
      .filter(j => j.status === 'done')
      .sort((a, b) => a.created - b.created)
      .map(j => j.id);
    name = s.name;
  }
  if (!ids.length) {
    add(box, [head('Report', 'None of these calculations has finished yet.')]);
    return;
  }
  const [text, ...runs] = await Promise.all([
    api('report?id=' + ids.map(encodeURIComponent).join(',')),
    ...ids.map(id => api('job?id=' + encodeURIComponent(id))),
  ]);
  await Promise.all(
    runs.map(async d => {
      if (!d.view) d.view = (await api('structure', { structure: d.job.structure })).view;
    }),
  );
  const alone = runs.length === 1;
  const title = name || runs[0].job.name;
  const back = r.args[0] === 'sheet' ? '#/sheet/' + encodeURIComponent(r.args[1]) : '#/run/' + ids[0];
  add(box, [
    h('p.crumb', link(back, formulas(title))),
    head(
      formulas(title),
      alone ? 'Everything this run found, ready to print.' : `${runs.length} calculations, ready to print.`,
      h('button.primary', { onclick: guard(() => printed(box)) }, 'Print or save as PDF'),
      h(
        'button',
        {
          onclick: () =>
            copy(plainReport(text, alone ? null : (_, i) => runs[i].job.step_label || runs[i].job.name)),
        },
        'Copy methods',
      ),
      h('button', { onclick: () => save('references.bib', text.bibtex) }, 'BibTeX'),
    ),
    h(
      'div.report',
      runs.map((d, i) => reportRun(d, text.runs[i].methods, alone)),
      h('section.gap', alone ? h('h3', 'References') : h('h2', 'References'), references(text)),
    ),
  ]);
});
