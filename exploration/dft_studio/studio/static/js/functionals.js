/* Functionals: which one suits, what each is good for, and every one of the library libxc. */
import { later, loadLibxc } from './api.js';
import { into } from './dialogs.js';
import { clear, h } from './dom.js';
import { doi, kv, more, table } from './pieces.js';
import { engine, S } from './state.js';
import { ang, fmt, words } from './text.js';

export const FIT = {
  best: 'Suggested',
  good: 'Good choice',
  ok: '',
  avoid: 'Not advised',
  no: 'Not possible',
};

export const FIT_ORDER = { best: 0, good: 1, ok: 2, avoid: 3, no: 4 };

const COST = ['', 'about as fast as PBE', '2 to 3 times PBE', '5 to 10 times PBE', '30 to 100 times PBE'];

export function functionalPick(f, fit, pressed, on) {
  const tag = fit && FIT[fit.fit];
  return h(
    'button.pick',
    {
      type: 'button',
      'aria-pressed': String(pressed),
      'aria-disabled': String(!!fit && fit.fit === 'no'),
      onclick: on,
    },
    h('div.row.between', h('b', f.name), tag && h('span.tag.' + fit.fit, tag)),
    h('small', ang(f.short)),
  );
}

/* brief: one sentence, the rest folded */
export function functionalFacts(f, brief) {
  const test = S.boot.tests[f.id] || {};
  const ran = Object.entries(test).filter(([, t]) => t.ok);
  const gaps = Object.entries(S.boot.accuracy).filter(([, a]) => a[f.id] != null);
  const list = (title, L) =>
    h(
      'div',
      h('h4', title),
      h(
        'ul.tight',
        L.map(t => h('li', t)),
      ),
    );
  const uses = h('div.grid.fit', list('Use it for', f.use), list('Avoid it for', f.avoid));
  const data = [
    kv([
      ['Band gaps', f.gap],
      ['Lattice constants', f.lattice],
      ['Time', COST[f.cost]],
      ['Reference', doi(f.ref)],
      [
        'Tested on Si',
        ran.length ? ran.map(([e, t]) => `${engine(e).name}: gap ${fmt(t.gap, 3)} eV`).join('; ') : null,
      ],
    ]),
    gaps.length > 0 &&
      more('Gaps computed in this project', `${gaps.length} crystals, against experiment`, () =>
        table(
          ['Crystal', `${f.name} (eV)`, 'Measured (eV)', 'Difference'],
          gaps.map(([m, a]) => [
            m.replace('_', ' '),
            a[f.id].toFixed(2),
            a.expt.toFixed(2),
            (a[f.id] - a.expt >= 0 ? '+' : '−') + Math.abs(a[f.id] - a.expt).toFixed(2),
          ]),
          { num: [1, 2, 3] },
        ),
      ),
  ];
  return h(
    'div.gap',
    h('p', h('b', f.name + '. '), ang(f.short)),
    !brief && uses,
    h(
      'div.stack',
      brief
        ? more('When to use it', 'strengths, weaknesses, accuracy, reference', () => h('div.gap', uses, data))
        : more('Accuracy, cost and reference', '', () => h('div.gap', data)),
    ),
  );
}

/* all functionals by family, with a filter */
export function functionalList(all, fits, current, choose) {
  const out = h('div.stack');
  const draw = q => {
    const groups = {};
    for (const f of all) {
      const text = `${f.name} ${f.short} ${f.group} ${f.year || ''}`.toLowerCase();
      if (!q || text.includes(q.toLowerCase())) (groups[f.group] = groups[f.group] || []).push(f);
    }
    clear(
      out,
      Object.entries(groups).map(([g, L]) =>
        more(
          g,
          L.map(f => f.name).join(', '),
          () =>
            h(
              'div.picks',
              L.map(f => functionalPick(f, fits && fits[f.id], f.id === current, () => choose(f))),
            ),
          q ? 'always' : L.some(f => f.id === current),
        ),
      ),
      more(
        'Expert',
        `combine any of ${S.boot.libxc_usable} parts from the libxc library`,
        () =>
          h(
            'div.picks',
            functionalPick(S.boot.custom, null, current === 'libxc', () => choose(S.boot.custom)),
          ),
        current === 'libxc',
      ),
    );
  };
  draw('');
  return h(
    'div.gap',
    h('input', {
      type: 'search',
      placeholder: 'Filter, for example: van der Waals, hybrid, 2020',
      oninput: e => draw(e.target.value),
    }),
    out,
  );
}

/* choose one XC, or one X and one C, from the full libxc list */
export const PART = { X: 'exchange', C: 'correlation', XC: 'both' };

export const about = x =>
  `${x.id} ${x.name} ${PART[x.kind]} ${x.refs.map(r => r[0]).join(' ')}`.toLowerCase();

export function libxcPicker(chosen, changed) {
  const out = h('div');
  const list = h('div');
  const show_ = () =>
    clear(
      list,
      chosen.length
        ? chosen.map(n =>
            h(
              'button.chip',
              {
                type: 'button',
                'aria-pressed': 'true',
                title: 'Remove',
                onclick: () => {
                  chosen.splice(chosen.indexOf(n), 1);
                  show_();
                  changed();
                },
              },
              n,
              ' ×',
            ),
          )
        : h('span.muted.small', 'Nothing chosen yet.'),
    );
  const draw = later(q => {
    const hits = S.libxc.filter(x => x.usable && words(q).every(w => about(x).includes(w))).slice(0, 40);
    clear(
      out,
      table(
        ['Name', 'Kind', 'Part', 'Description', 'Gap of Si (eV)', ''],
        hits.map(x => [
          h('code', x.id),
          x.family.replace('HYB_', 'hybrid ').replace('MGGA', 'meta-GGA'),
          PART[x.kind],
          x.name,
          x.si_gap,
          h(
            'button.sm',
            {
              type: 'button',
              onclick: () => {
                const same = chosen.findIndex(
                  n => n.includes('_XC_') || x.kind === 'XC' || n.includes(`_${x.kind}_`),
                );
                if (x.kind === 'XC') chosen.length = 0;
                else if (same >= 0) chosen.splice(same, 1);
                chosen.push(x.id);
                show_();
                changed();
              },
            },
            'Use',
          ),
        ]),
        { scroll: true },
      ),
    );
  }, 120);
  const box = h(
    'div.gap',
    h(
      'p',
      h('b', 'Any libxc functional. '),
      'Choose one combined functional, or one exchange and one correlation part. Hybrids (names with HYB) run in the built-in engine only.',
    ),
    h('div.row', list),
    h('input', {
      type: 'search',
      placeholder: `Search ${S.boot.libxc_usable} functionals by name, author or year`,
      'aria-label': 'Search libxc',
      oninput: e => draw(e.target.value),
    }),
    out,
  );
  show_();
  into(
    out,
    async () => {
      await loadLibxc();
      draw('');
      return null;
    },
    'Loading the list…',
  );
  return box;
}
