/* Add your own: functionals, interactions of dark matter, Hamiltonians, and calculations. Each is one file in the user's folder; nothing in Studio changes. */
'use strict';

const ADD = {
  functional: {
    name: 'A functional',
    what: 'Change the share of exact exchange, combine library parts, or write the exchange as a formula.',
    done: 'It is in the list of functionals now, under "Yours".',
  },
  model: {
    name: 'An interaction of dark matter',
    what: 'Write down the force as a formula. The Rate Lab turns it into rates, spectra and reach.',
    done: 'It is in the Rate Lab now, under "Yours".',
  },
  calculation: {
    name: 'A calculation',
    also: 'python, script, program, post-processing, analysis, workflow, plugin, extension, finished run, map, film',
    what: 'A short Python function: with new DFT, on a finished run, or around another program. Studio starts it, follows it and draws what it returns.',
    done: 'It is on the page of own calculations now, under "Yours".',
  },
  hamiltonian: {
    name: 'A Hamiltonian',
    also: 'tight binding, hopping, model, lattice, Hubbard, Haldane, Kane-Mele, Zeeman, field, strain, superconductor, Majorana, Chern',
    what: 'Your own orbitals and terms, or a change to the bands of a finished run. Sliders move the bands while you watch.',
    done: 'It is on the page of Hamiltonians now, under "Yours".',
  },
};
const PROGRAMS = ['calculation', 'hamiltonian']; // kinds that are Python files
/* the entries of each kind, from the menus they appear in */
const mine = kind =>
  ({
    functional: S.boot.functionals,
    model: S.boot.models,
    calculation: S.boot.goals,
    hamiltonian: S.boot.hamiltonians,
  })[kind].filter(x => x.own);

/* saving and deleting return the menus anew */
function takeMenus({ functionals, models, goals, hamiltonians, broken }) {
  Object.assign(S.boot, { functionals, models, goals, hamiltonians, broken });
  if (S.mem.draft) S.mem.draft.params = null; // the advice does not know the new ones
  if (S.mem.rates) for (const m of models) if (m.own) delete S.mem.rates.params[m.id];
}

page('own', async (box, r) => {
  const [kind, id] = r.args;
  if (kind === 'start') return calcStart(box, id, r.q.base);
  if (!ADD[kind]) return drawOwn(box);
  if (kind === 'hamiltonian') return id ? modelBench(box, id, r.q.base) : modelShelf(box, r.q.base);
  if (kind === 'calculation') {
    if (!id) return calcShelf(box, r.q.base);
    const known = calcList().find(x => x.id === id);
    const fresh = { new: 'A calculation', after: 'A calculation on a finished run' }[id];
    if (!known && !fresh) return add(box, [head('Not found'), h('p', 'This entry does not exist any more.')]);
    return add(box, [
      head(known ? known.name : fresh, ADD[kind].what),
      await calculationEditor(known, id === 'after'),
    ]);
  }
  const entry = id && mine(kind).find(x => x.id === id);
  if (id && !entry) return add(box, [head('Not found'), h('p', 'This entry does not exist any more.')]);
  const title = entry ? entry.name : ADD[kind].name;
  add(box, [head(title, ADD[kind].what), await EDITOR[kind](entry)]);
});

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

/* the row of buttons under an editor. get(): the entry; next: [[label, id => go somewhere]] */
function ownButtons(kind, old, get, next) {
  const keep = then =>
    guard(async () => {
      const r = await api('own_save', { kind, entry: get(), replaces: old && old.id });
      takeMenus(r);
      toast(ADD[kind].done);
      then(r.id);
    });
  return h(
    'div.row',
    next.map(([label, then], i) => h(i ? 'button' : 'button.primary', { onclick: keep(then) }, label)),
    h('button', { onclick: keep(() => go('own')) }, 'Save'),
    old && h('span', { style: { flex: 1 } }),
    old &&
      h(
        'button.quiet',
        {
          onclick: guard(async () => {
            const { text } = await api(`own_source?kind=${kind}&id=${old.id}`);
            save(old.id + (PROGRAMS.includes(kind) ? '.py' : '.json'), text);
          }),
        },
        'Download the file',
      ),
    old &&
      h(
        'button.quiet',
        {
          onclick: guard(async () => {
            const entry = await api(`own_source?kind=${kind}&id=${old.id}`);
            takeMenus(await api('own_delete', { kind, id: old.id }));
            go('own');
            toast(`${old.name} deleted`, {
              label: 'Undo',
              act: async () => {
                const again = PROGRAMS.includes(kind) ? entry.text : JSON.parse(entry.text);
                takeMenus(await api('own_save', { kind, entry: again }));
                show();
              },
            });
          }),
        },
        'Delete',
      ),
  );
}

const textField = (label, value, on, hint, a = {}) =>
  field(label, h('input', { value: value || '', oninput: e => on(e.target.value), ...a }), hint);
const FORMULA = { spellcheck: 'false', autocapitalize: 'off', autocomplete: 'off', class: 'mono' };

/* what a check found: passed, worth a look, or a plain statement */
const findings = L =>
  h(
    'div.trust',
    L.map(c =>
      h(
        'div',
        h(
          'span.tag.' + (c.ok == null ? 'info' : c.ok ? 'ok' : 'warn'),
          c.ok == null ? 'Note' : c.ok ? 'Good' : 'Look',
        ),
        h('div', c.text),
      ),
    ),
  );

/* asks the server what it thinks of an entry whenever it changed; only the last answer is drawn */
function watcher(kind, get, draw) {
  let turn = 0;
  return later(async () => {
    const now = ++turn;
    let r;
    try {
      r = await api('own_check', { kind, entry: get() });
    } catch (e) {
      r = { error: e.message };
    }
    if (now === turn) draw(r);
  }, 300);
}

/* ---- a functional */
/* the names in a formula that stand for numbers: not s, not a function such as exp(…), not the e of 1e-5 */
function namesIn(formula) {
  const out = new Set();
  for (const m of formula.matchAll(/[\p{L}_][\p{L}\p{N}_]*|\d*\.?\d+(?:[eE][+-]?\d+)?/gu))
    if (!/^[\d.]/.test(m[0]) && m[0] !== 's' && !/^\s*\(/.test(formula.slice(m.index + m[0].length)))
      out.add(m[0]);
  return [...out];
}
const CORRELATIONS = ['GGA_C_PBE', 'GGA_C_PBE_SOL', 'GGA_C_LYP', 'GGA_C_PW91', 'LDA_C_PW'];

async function functionalEditor(old) {
  await loadLibxc();
  const q = {
    kind: 'hybrid',
    name: '',
    base: 'HSE06',
    fraction: 0.3,
    parts: [
      ['GGA_X_PBE', 1],
      ['GGA_C_PBE', 1],
    ],
    formula: '1 + kappa - kappa/(1 + mu*s^2/kappa)',
    params: [
      { id: 'kappa', default: 0.804 },
      { id: 'mu', default: 0.2195 },
    ],
    correlation: 'GGA_C_PBE',
    ...(old ? structuredClone(old.definition) : {}),
  };
  const form = h('div.gap');
  const out = h('div', { 'aria-live': 'polite' });
  const params = h('div.fields');
  const look = watcher('functional', () => q, draw);
  function draw(r) {
    clear(
      out,
      r.error && h('div.msg.warn', r.error),
      r.curves &&
        chart({
          series: Object.entries(r.curves).map(([name, y], i) => ({
            name,
            x: r.s,
            y,
            slot: i,
            dash: i && '5 4',
          })),
          x: { label: 'Reduced gradient s' },
          y: { label: 'Enhancement F(s)' },
          title: 'Exchange compared with a uniform electron gas',
          read: 'How much more exchange energy the electrons gain where their density changes quickly, compared with an even gas. At 1 the formula gives what LDA gives. PBE is drawn for comparison.',
          file: 'enhancement',
          height: 280,
        }),
      r.checks && r.checks.length > 0 && findings(r.checks),
    );
  }
  /* one field for every name in the formula, apart from s */
  const readNames = () => {
    q.params = namesIn(q.formula).map(id => q.params.find(p => p.id === id) || { id, default: 1 });
    clear(
      params,
      q.params.map(p =>
        numField(math(p.id), p.default, v => {
          p.default = v;
          look();
        }),
      ),
    );
  };
  const KIND = {
    hybrid: () => [
      h(
        'p.muted',
        'Exact exchange opens the gap: about 1 eV for 25 % in silicon. One over the electronic dielectric constant is a good first guess for the share.',
      ),
      h(
        'div.fields',
        field(
          'Start from',
          select(
            [
              ['HSE06', 'HSE06: exact exchange at short range'],
              ['PBE0', 'PBE0: exact exchange at every range'],
            ],
            q.base,
            v => {
              q.base = v;
              look();
            },
          ),
        ),
        numField(
          'Exact exchange (%)',
          +(100 * q.fraction).toFixed(6),
          v => {
            q.fraction = v == null ? null : v / 100;
            look();
          },
          { min: 0, max: 100 },
          'HSE06 and PBE0 have 25 %.',
        ),
      ),
    ],
    sum: () => {
      const rows = h('div.gap');
      const redraw = () =>
        clear(
          rows,
          q.parts.map((p, i) =>
            h(
              'div.row',
              h('code', { style: { flex: 1 } }, p[0]),
              h('input', {
                type: 'number',
                step: 'any',
                value: p[1],
                style: { width: '100px' },
                'aria-label': 'Weight of ' + p[0],
                oninput: e => {
                  p[1] = e.target.value === '' ? null : +e.target.value;
                  look();
                },
              }),
              h(
                'button.sm.quiet',
                {
                  'aria-label': 'Remove ' + p[0],
                  onclick: () => {
                    q.parts.splice(i, 1);
                    redraw();
                    look();
                  },
                },
                '✕',
              ),
            ),
          ),
        );
      redraw();
      return [
        h(
          'p.muted',
          'Parts of the library with a weight for each. Quantum ESPRESSO can use it when all weights are 1.',
        ),
        rows,
        more('Add a part', 'from the libxc library', () =>
          partSearch(x => {
            if (q.parts.some(p => p[0] === x.id)) return;
            q.parts.push([x.id, 1]);
            redraw();
            look();
          }),
        ),
      ];
    },
    formula: () => {
      readNames();
      const known = S.libxc
        .filter(x => x.usable && !x.only && x.kind === 'C' && x.family !== 'MGGA')
        .map(x => x.id);
      return [
        h(
          'p.muted',
          'The factor by which the exchange energy exceeds that of a uniform electron gas, as a function of s, the size of the density gradient. PBE and PBEsol differ in it by one number.',
        ),
        textField(
          'F(s) =',
          q.formula,
          v => {
            q.formula = v;
            readNames();
            look();
          },
          'Use + − * / ^, brackets, sqrt, exp, log, tanh, arctan. Every other name becomes a number that you set below.',
          FORMULA,
        ),
        params,
        field(
          'Correlation',
          select(
            [...new Set([...CORRELATIONS, ...known])].map(x => [x, x]),
            q.correlation,
            v => {
              q.correlation = v;
              look();
            },
          ),
        ),
      ];
    },
  };
  const drawForm = () => clear(form, KIND[q.kind]());
  drawForm();
  look();
  const tryIt = id => {
    go(`new?m=cur-Si-diamond&goal=scf&functional=${id}`);
  };
  return h(
    'div.grid.g2',
    h(
      'div.card.gap',
      textField('Name', q.name, v => (q.name = v), '', { placeholder: 'For example: HSE for GaAs' }),
      seg(
        [
          ['hybrid', 'Share of exact exchange'],
          ['sum', 'Library parts'],
          ['formula', 'Formula'],
        ],
        q.kind,
        v => {
          q.kind = v;
          drawForm();
          look();
        },
        'How it is made',
      ),
      form,
      ownButtons('functional', old, () => q, [['Save and try it on silicon', tryIt]]),
    ),
    h('div.card.gap', h('h2', 'How it looks'), out),
  );
}

/* the parts of libxc that can be used, with a search */
function partSearch(use) {
  const out = h('div');
  const draw = later(q => {
    const hits = S.libxc
      .filter(x => x.usable && !x.only && words(q).every(w => about(x).includes(w)))
      .slice(0, 30);
    clear(
      out,
      table(
        ['Name', 'Part', 'Description', ''],
        hits.map(x => [
          h('code', x.id),
          PART[x.kind],
          x.name,
          h('button.sm', { type: 'button', onclick: () => use(x) }, 'Add'),
        ]),
        { scroll: true },
      ),
    );
  }, 120);
  draw('');
  return h(
    'div.gap',
    h('input', {
      type: 'search',
      placeholder: 'Search by name, author or year',
      'aria-label': 'Search the library',
      oninput: e => draw(e.target.value),
    }),
    out,
  );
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
async function calculationEditor(known, after) {
  const first = await api(
    known ? `own_source?kind=calculation&id=${known.id}` : `own_template?earlier=${+!!after}`,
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
          id => {
            location.hash = calcLink(calcList().find(x => x.id === id));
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

const EDITOR = { functional: functionalEditor, model: modelEditor };
