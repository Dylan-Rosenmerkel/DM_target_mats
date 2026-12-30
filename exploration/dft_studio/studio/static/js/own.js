/* Add your own: functionals, interactions of dark matter, Hamiltonians, and calculations. Each is one file in the user's folder; nothing in Studio changes. */
import { api } from './api.js';
import { calcLink, calcList, calcShelf, calcStart, needText } from './calculations.js';
import { chart } from './charts.js';
import { folderButtons } from './dialogs.js';
import { add, clear, h } from './dom.js';
import { ADD, ownButtons, watcher } from './entries.js';
import { check, codeArea, field, FORMULA, sciField, select, textField } from './fields.js';
import { modelBench, modelShelf } from './hamiltonians.js';
import { functionalEditor } from './ownfunctional.js';
import { head, link, more, table } from './pieces.js';
import { go, page } from './route.js';
import { S } from './state.js';
import { ang, math } from './text.js';

/* the entries of each kind, from the menus they appear in */
const mine = kind =>
  ({
    functional: S.boot.functionals,
    model: S.boot.models,
    calculation: S.boot.goals,
    hamiltonian: S.boot.hamiltonians,
  })[kind].filter(x => x.own);

page('own', async (box, r) => {
  const [kind, id] = r.args;
  const { base } = r.q;
  if (kind === 'start') await calcStart(box, id, base);
  else if (!ADD[kind]) drawOwn(box);
  else if (kind === 'hamiltonian') await (id ? modelBench(box, id, base) : modelShelf(box, base));
  else if (kind === 'calculation' && !id) await calcShelf(box, base);
  else await drawEditor(box, kind, id);
});

const NEW_CALCULATION = { new: 'A calculation', after: 'A calculation on a finished run' };
/* id: an entry of this kind, none for a new one, or a key of NEW_CALCULATION */
async function drawEditor(box, kind, id) {
  const script = kind === 'calculation';
  const entry = (script ? calcList() : mine(kind)).find(x => x.id === id);
  const fresh = script ? NEW_CALCULATION[id] : !id && ADD[kind].name;
  if (!entry && !fresh) add(box, [head('Not found'), h('p', 'This entry does not exist any more.')]);
  else add(box, [head(entry ? entry.name : fresh, ADD[kind].what), await EDITOR[kind](entry, id)]);
}

function drawOwn(box) {
  const broken = Object.entries(S.boot.broken || {});
  add(box, [
    head(
      'Add your own',
      'New functionals, forces, Hamiltonians and calculations, without touching the code of Studio.',
    ),
    h(
      'div.gap',
      Object.entries(ADD).map(([kind, a]) =>
        h(
          'div.card.gap',
          h(
            'div.row.between',
            h('div', h('h2', a.name), h('p.muted', a.what)),
            h('a.btn.primary', { href: '#/own/' + kind }, 'Add'),
          ),
          mine(kind).length > 0 &&
            h(
              'div.picks',
              mine(kind).map(x =>
                h(
                  'a.pick',
                  { href: `#/own/${kind}/${x.id}` },
                  h('b', x.name),
                  h('small', math(ang(x.short || x.plain || x.what || ''))),
                ),
              ),
            ),
        ),
      ),
      broken.length > 0 &&
        h(
          'div.msg.warn',
          h('b', 'Files that cannot be used: '),
          broken.map(([name, why]) => h('div', h('code', name), ' ', why)),
        ),
      h(
        'p.muted.small',
        'Each of them is one file in ',
        h('span.mono', S.boot.own.folder),
        '. Copy a file to that folder on another computer and it works there too. ',
        link('#/guide/own', 'How this works'),
      ),
      !S.snapshot && h('div.row', folderButtons(S.boot.own.folder, { own: true })),
    ),
  ]);
}

/* ---- an interaction */
/* at least two decades, so that a constant force looks constant */
const span = y => {
  const [lo, hi] = [Math.min(...y.filter(v => v > 0)), Math.max(...y)];
  return [Math.min(lo / 1.5, 0.1), Math.max(hi * 1.5, 10)];
};
const DOES = [
  ['electron', 'It scatters off electrons'],
  ['migdal', 'It strikes nuclei, which shake electrons loose'],
  ['phonon', 'It strikes nuclei and makes the crystal vibrate'],
  ['absorption', 'It is absorbed by electrons'],
];
const EXAMPLE_FORCE = {
  electron: 'g_chi*g_e/(q^2 + m_med^2)',
  migdal: 'g_chi*g_n/(q^2 + m_med^2)',
  phonon: 'g_chi*g_n/(q^2 + m_med^2)',
  absorption: 'kappa',
};

function modelEditor(old) {
  const q = old
    ? structuredClone({
        ...old,
        tex: /^(V\(q\)|k\(w\)) = /.test(old.tex) ? '' : old.tex,
        params: old.params.map(p => ({ ...p, name: undefined })),
      })
    : {
        name: '',
        channel: 'electron',
        acts: 'density',
        formula: EXAMPLE_FORCE.electron,
        params: [],
        tex: '',
        plain: '',
      };
  const out = h('div', { 'aria-live': 'polite' });
  const params = h('div.gap');
  const rest = h('div.gap');
  let shown = '';
  const look = watcher(
    'model',
    () => q,
    r => {
      if (r.params) {
        q.params = r.params;
        const names = r.params.map(p => p.id).join();
        if (names !== shown) drawParams();
        shown = names;
      }
      clear(
        out,
        r.error
          ? h('div.msg.warn', r.error)
          : r.text
            ? h('p', math(r.text))
            : h('p', 'The formula is complete and its units fit.'),
        r.curve &&
          chart({
            series: [{ x: r.curve.q.map(x => x / 1000), y: r.curve.F }],
            x: { label: 'Momentum handed over (keV)', log: true },
            y: { label: 'Strength, 1 at 3.7 keV', log: true, lim: span(r.curve.F) },
            title: 'How the force depends on the momentum',
            read: 'How the strength of the force changes with the momentum handed over. A flat line is a heavy mediator, a line that falls steeply a light one.',
            file: 'force',
            height: 260,
          }),
      );
    },
  );
  const drawParams = () =>
    clear(
      params,
      q.params.length > 0 && h('h3', 'What stands in the formula'),
      q.params.length > 0 &&
        table(
          ['', 'Value', 'Unit', 'Meaning'],
          q.params.map(p => [
            h('code', p.id),
            sciField('', p.default, v => {
              p.default = v;
              look();
            }).input,
            select(
              S.boot.own.units.map(u => [u, u || 'none']),
              p.unit,
              v => {
                p.unit = v;
                look();
              },
              { 'aria-label': 'Unit of ' + p.id },
            ),
            h('input', {
              value: p.label === p.id ? '' : p.label || '',
              placeholder: 'coupling, mass, …',
              'aria-label': 'Meaning of ' + p.id,
              oninput: e => (p.label = e.target.value),
            }),
          ]),
        ),
    );
  const formula = h('input', {
    value: q.formula,
    ...FORMULA,
    oninput: e => {
      q.formula = e.target.value;
      look();
    },
  });
  const drawRest = () => {
    const absorbed = q.channel === 'absorption';
    clear(
      rest,
      field(
        absorbed ? 'Strength k(w), compared with light =' : 'Potential V(q) =',
        formula,
        absorbed
          ? 'w is the energy handed over, equal to the mass (eV). The result is a pure number.'
          : 'q is the momentum handed over (eV), m the mass of the dark matter. The result has the unit 1/eV², as for two charges with a carrier of mass M between them: g1*g2/(q^2 + M^2).',
      ),
      more('Constants that you can use', '', () =>
        table(
          ['Name', 'What it is'],
          Object.entries({
            ...S.boot.own.constants,
            ...Object.fromEntries(
              (absorbed ? ['w', 'm'] : ['q', 'm']).map(k => [k, S.boot.own.variables[k]]),
            ),
          }).map(([k, v]) => [h('code', k), v]),
        ),
      ),
      absorbed &&
        check(
          'The crystal does not screen it',
          q.bare,
          v => {
            q.bare = v;
            look();
          },
          'Forces that act like an electric field are screened. Axion-like particles are taken as not screened.',
        ),
    );
  };
  drawRest();
  look();
  return h(
    'div.grid.g2',
    h(
      'div.card.gap',
      textField('Name', q.name, v => (q.name = v), '', {
        placeholder: 'For example: Light scalar with a form factor',
      }),
      field(
        'What does the dark matter do?',
        select(DOES, q.channel, v => {
          if (q.formula === EXAMPLE_FORCE[q.channel]) formula.value = q.formula = EXAMPLE_FORCE[v];
          q.channel = v;
          drawRest();
          look();
        }),
      ),
      field(
        'What does it take hold of?',
        select(Object.entries(S.boot.own.acts), q.acts || 'density', v => {
          q.acts = v;
          look();
        }),
      ),
      rest,
      params,
      more('Lagrangian and a note', 'shown in the Rate Lab', () =>
        h(
          'div.gap',
          textField(
            'Lagrangian',
            q.tex,
            v => (q.tex = v),
            'Only shown, not computed from. a_b and a^b become sub- and superscripts.',
            {
              placeholder: 'L = g_χ φ χ̄χ + g_e φ ēe',
            },
          ),
          textField('In words', q.plain, v => (q.plain = v), ''),
        ),
      ),
      ownButtons('model', old, () => q, [
        [
          'Save and open in the Rate Lab',
          id => {
            go('rates?model=' + id);
          },
        ],
      ]),
    ),
    h('div.card.gap', h('h2', 'What it means'), out),
  );
}

/* ---- a calculation */
/* known: one that exists; else a new one, id 'after' for one that works on finished runs */
async function calculationEditor(known, id) {
  const first = await api(
    known ? `own_source?kind=calculation&id=${known.id}` : `own_template?earlier=${+(id === 'after')}`,
  );
  const old = known && !known.id.startsWith('own_studio_') ? known : null; // one that comes with Studio is saved as a copy
  let text = first.text;
  const out = h('div.gap', { 'aria-live': 'polite' });
  const look = watcher(
    'calculation',
    () => text,
    r => {
      if (r.error) return clear(out, h('div.msg.warn', r.error));
      const L = Object.values(r.options);
      return clear(
        out,
        h('p', h('b', r.name), r.what && `: ${r.what}`),
        h(
          'p',
          r.dft && r.earlier
            ? `Starts from a finished run with ${needText({ ...r, dft: false })}, and runs DFT.`
            : r.earlier
              ? `Works on a finished run with ${needText(r)}. No DFT.`
              : 'Runs DFT with GPAW.',
        ),
        r.programs.length > 0 && h('p', `Starts other programs: ${r.programs.join(', ')}.`),
        L.length > 0 &&
          table(
            ['Field on the page', 'Starts with'],
            L.map(o => [o.name, String(o.value)]),
          ),
      );
    },
  );
  const area = codeArea(text, t => {
    text = t;
    look();
  });
  look();
  return h(
    'div.grid.side',
    h(
      'div.card.gap',
      area,
      ownButtons('calculation', old, () => text, [
        [
          'Save and use it',
          saved => {
            location.hash = calcLink(calcList().find(x => x.id === saved));
          },
        ],
      ]),
    ),
    h(
      'div.stick.gap',
      h('div.card.gap', h('h2', 'What Studio reads from it'), out),
      h(
        'div.card.gap',
        h('h2', 'What run() can return'),
        h(
          'ul.small',
          Object.entries(S.boot.own.shape).map(([k, t]) =>
            h('li', h('code', k), ': ' + t.replace(/^list of /, '')),
          ),
        ),
      ),
      h(
        'div.msg.warn',
        'The file runs as a program with your rights on this computer or your cluster. Only add files whose code you have read.',
      ),
    ),
  );
}

const EDITOR = { functional: functionalEditor, model: modelEditor, calculation: calculationEditor };
