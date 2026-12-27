/* Several runs side by side: a sheet of results, a ranking. */
import { api, every } from './api.js';
import { compared, MOST } from './compare.js';
import { save } from './dialogs.js';
import { add, clear, h } from './dom.js';
import { gist, head, items, link, more, table, tag } from './pieces.js';
import { page } from './route.js';
import { active, LEVEL, progressBar, statusTag } from './status.js';
import { ang, fmt, spaceGroup } from './text.js';

function rankingCard(R) {
  const [a, b] = R;
  const close = b.above < 20;
  return h(
    'div.card.gap',
    h(
      'h2',
      b.same_as ? 'Two of them became the same structure' : close ? 'Too close to call' : 'Lowest energy',
    ),
    h(
      'p',
      link('#/run/' + a.job, a.name),
      b.same_as
        ? ' is lowest, and another one relaxed into it.'
        : close
          ? ` is lowest, but only by ${fmt(b.above, 2)} meV per atom. DFT cannot decide so small a difference.`
          : ` is ${fmt(b.above, 3)} meV per atom below the next one.`,
    ),
    table(
      ['Structure', 'Energy (meV per atom)', 'Space group now', 'Volume (Å³ per atom)'],
      R.map(x => [
        [link('#/run/' + x.job, x.name), x.same_as && h('div.small.muted', `The same as ${x.same_as}`)],
        x.above ? '+' + fmt(x.above, 3) : '0',
        spaceGroup(x.sg_symbol),
        fmt(x.volume, 3),
      ]),
    ),
    h(
      'p.muted.small',
      'Only these structures were compared. For numbers to rely on, repeat the lowest two or three with Standard accuracy.',
    ),
  );
}

/* property sheet: everything a recipe found out about one material */
page('sheet', async (box, r) => {
  const group = r.args[0];
  const body = h('div.gap');
  let d;
  const load = async () => {
    d = await api('sheet?group=' + encodeURIComponent(group));
    if (!d.jobs.length)
      return clear(body, h('div.empty', h('p', 'This set of calculations no longer exists.')));
    const busy = d.jobs.filter(j => active(j.status));
    const text = () =>
      [
        'quantity,value,uncertainty,unit,functional and settings,run',
        ...d.sections.flatMap(s =>
          s.items.map(i =>
            [i.label, i.value, i.error, i.unit, s.by, s.job]
              .map(x => `"${String(x ?? '').replace(/"/g, '""')}"`)
              .join(),
          ),
        ),
      ].join('\n');
    /* the finished runs of the kind that occurs most often, without the relaxations before them */
    const ended = d.jobs.filter(j => j.status === 'done' && j.goal !== 'relax');
    const kinds = [...new Set(ended.map(j => j.goal))].map(g => ended.filter(j => j.goal === g));
    const curves = (kinds.sort((a, b) => b.length - a.length)[0] || []).slice(0, MOST);
    const by = new Map();
    for (const s of d.sections) {
      if (s.id === 'energy') continue;
      const k = s.title;
      if (!by.has(k)) by.set(k, []);
      by.get(k).push(s);
    }
    return clear(
      body,
      head(
        d.name,
        'Everything these calculations found. Open a line for all numbers and the method behind each.',
        curves.length > 1 &&
          h(
            'a.btn',
            { href: '#/compare/' + curves.map(j => encodeURIComponent(j.id)).join('/') },
            'Compare curves',
          ),
        h('button', { onclick: () => save(`${group}.csv`, text(), 'text/csv') }, 'Download table'),
        d.jobs.some(j => j.status === 'done') &&
          h('a.btn', { href: '#/report/sheet/' + encodeURIComponent(group) }, 'Report'),
      ),
      busy.length > 0 &&
        h(
          'div.card.gap',
          h('h2', `${busy.length} of ${d.jobs.length} still to come`),
          busy.map(j =>
            h(
              'div.row.between',
              link('#/run/' + j.id, j.step_label || j.name),
              j.status === 'running'
                ? h('div', { style: { width: '40%' } }, progressBar(j.fraction))
                : statusTag(j.status),
            ),
          ),
        ),
      d.ranking && rankingCard(d.ranking),
      by.size > 0 &&
        h(
          'div.card.stack',
          [...by].map(([title, L]) =>
            more(title, gist(L) + (L.length > 1 ? `, ${L.length} runs` : ''), () =>
              h(
                'div.gap',
                L.length > 1
                  ? compared(L)
                  : [
                      items(L[0].items),
                      h('p.muted.small', L[0].by, '. ', link('#/run/' + L[0].job, 'Charts and details')),
                    ],
              ),
            ),
          ),
        ),
      d.warnings.length > 0 &&
        h(
          'div.card.stack',
          more('Points to check', `${d.warnings.length} from all runs`, () =>
            h(
              'div.trust',
              d.warnings.map(t =>
                h(
                  'div',
                  tag(LEVEL[t.level][1], t.step),
                  h(
                    'div',
                    h('b', t.title),
                    h('div.small.muted', ang(t.text), ' ', link('#/run/' + t.job, 'Open')),
                  ),
                ),
              ),
            ),
          ),
        ),
      h(
        'div.card.stack',
        more('All runs of this set', `${d.jobs.length}`, () =>
          h(
            'div.gap',
            d.jobs.map(j =>
              h(
                'div.row.between',
                link('#/run/' + j.id, j.step_label || j.name),
                h('span.muted.small', ang(j.headline || j.error || '')),
                statusTag(j.status),
              ),
            ),
          ),
        ),
      ),
    );
  };
  add(box, body);
  await load();
  every(5000, () => d.jobs.some(j => active(j.status)) && load().catch(() => {}));
});
