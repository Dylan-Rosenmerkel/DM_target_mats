/* First page: choose a material, ask a question, go on with what is there. */
'use strict';
const ASKED_FIRST = ['bands', 'optics', 'phonons', 'dos', 'relax', 'eos'];
const SHOWPIECES = [
  'prj-SrSn2As2',
  'por-irmof-1',
  'cur-CsPbI3-perovskite',
  'cur-MoS2-2H',
  'mol-naphthalene',
  'por-zif-8',
  'cur-Bi2Te3-tetradymite',
  'cur-SrTiO3-perovskite',
];
const SHELVES = [
  ['semi', 'Semiconductors', 'cur-GaAs-zincblende'],
  ['layer', 'Layered crystals', 'cur-MoS2-2H'],
  ['magnet', 'Magnets', 'cur-MnO-rocksalt'],
  ['mof', 'MOFs, COFs, ZIFs', 'por-irmof-1'],
  ['zeo', 'Zeolites', 'por-fau-si'],
  ['org', 'Organic crystals', 'mol-naphthalene'],
  ['molecule', 'Molecules', 'mol-g2-c6h6'],
  ['metal', 'Metals', 'cur-Cu-fcc'],
];
const materialOf = id => S.boot.materials.find(m => m.id === id);
/* names that are words stay as they are, formulas get their subscripts */
const nameOf_ = m => (/[a-z]{4}/.test(m.name) || /^(por|mol)-/.test(m.id) ? m.name : chem(m.name));

/* a question with the picture of a finished example as its answer */
function askButton(g, on, pressed) {
  const j = S.boot.examples.find(x => x.goal === g.id);
  return h(
    'button.pick.ask',
    { type: 'button', 'aria-pressed': pressed == null ? null : String(pressed), onclick: on },
    j ? runPicture(j) : h('div.shot'),
    h('div', h('b', g.name), pressed != null && h('small', g.q)),
  );
}

/* copies along a and b that give a long, thin cell a usable shape */
const wide = ([a, b, c], natoms) => {
  const n = [1, 1, 1];
  for (const [i, d] of [a, b].entries()) while (d * n[i] * 1.9 < c && natoms * n[0] * n[1] < 200) n[i]++;
  return n;
};

/* search box with a list under it; on(record) */
function findMaterial(on) {
  let L = [];
  let at = 0;
  const list = h('ul', { role: 'listbox', id: 'found', hidden: true });
  const close = () => {
    list.hidden = true;
    input.setAttribute('aria-expanded', 'false');
  };
  const take = m => {
    close();
    input.value = '';
    on(m);
  };
  const mark = () => [...list.children].forEach((e, i) => e.setAttribute('aria-selected', String(i === at)));
  const draw = () => {
    const t = finder(input.value);
    L = input.value.trim()
      ? S.boot.materials
          .map((m, i) => [m, t(m), i])
          .filter(x => x[1])
          .sort((a, b) => b[1] - a[1] || a[2] - b[2])
          .slice(0, 6)
          .map(x => x[0])
      : [];
    at = 0;
    clear(
      list,
      L.map(m =>
        h(
          'li',
          {
            role: 'option',
            onpointerdown: e => {
              e.preventDefault();
              take(m);
            },
          },
          h('div.shot', crystal(m.id, m.name)),
          h('div', h('b', nameOf_(m)), h('div.muted.tiny', kindOf(m))),
          h('span.muted.small', m.gap_exp > 0 ? `${fmt(m.gap_exp, 3)} eV` : ''),
        ),
      ),
    );
    mark();
    list.hidden = !L.length;
    input.setAttribute('aria-expanded', String(!!L.length));
  };
  const input = h('input', {
    type: 'search',
    role: 'combobox',
    'aria-controls': 'found',
    'aria-expanded': 'false',
    'aria-label': 'Find a material',
    placeholder: 'Find a material: Si, SrSn2As2, perovskite, gap<0.5',
    oninput: draw,
    onblur: close,
    onkeydown: e => {
      if (e.key === 'Escape') close();
      if (e.key === 'Enter' && L[at]) take(L[at]);
      const d = { ArrowDown: 1, ArrowUp: -1 }[e.key];
      if (d && L.length) {
        e.preventDefault();
        at = (at + d + L.length) % L.length;
        mark();
      }
    },
  });
  return h('div.find', input, list);
}

page('home', async box => {
  const shown = SHOWPIECES.filter(materialOf);
  let m = materialOf(S.mem.home) || materialOf(shown[0]) || S.boot.materials[0];
  const view = viewer(null, { bare: true });
  const cap = h('div.cap');
  const about = h('div.row.between.about');
  const asks = h('div.asks');
  const pick = guard(async x => {
    m = x;
    S.mem.home = m.id;
    draw();
    const one = await api(
      'structure',
      m.source === 'porous' ? { id: m.id, ops: [{ op: 'conventional' }] } : { id: m.id },
    );
    const n = wide(one.info.cellpar, one.info.natoms);
    const all =
      n[0] * n[1] > 1
        ? await api('structure', { id: m.id, ops: [{ op: 'supercell', n }] }).catch(() => one)
        : one;
    if (m !== x) return; // another one was chosen in the meantime
    view.set(all.view);
    view.spin = !matchMedia('(prefers-reduced-motion: reduce)').matches;
    view.loop();
  });
  function draw() {
    clear(
      cap,
      h(
        'div',
        h('b', nameOf_(m)),
        h(
          'span.muted',
          [
            kindOf(m),
            m.gap_exp > 0 ? `gap ${fmt(m.gap_exp, 3)} eV` : m.gap_exp === 0 ? 'metal or semimetal' : '',
          ]
            .filter(Boolean)
            .join(', '),
        ),
      ),
      h(
        'div.row',
        h('a.btn', { href: '#/material/' + m.id }, 'Look closer'),
        h(
          'button',
          { onclick: () => pick(materialOf(shown[(shown.indexOf(m.id) + 1) % shown.length])) },
          'Another',
        ),
      ),
    );
    const ask = g =>
      guard(async () => {
        await chooseMaterial(m.id);
        go('new?goal=' + g.id);
      });
    clear(
      about,
      h('b', 'What do you want to know about ', /[a-z]{4}/.test(m.name) ? m.name : chem(m.name), '?'),
    );
    clear(
      asks,
      ASKED_FIRST.map(goal).map(g => askButton(g, ask(g))),
    );
  }
  const kinds = new Set();
  const recent = [
    ...(S.jobs || []).filter(j => j.status === 'running'),
    ...allRuns().filter(j => j.status === 'done' && j.picture),
  ]
    .filter(j => !kinds.has(j.goal + j.formula) && kinds.add(j.goal + j.formula))
    .slice(0, 6);
  add(box, [
    h(
      'div.open',
      h(
        'div.ask-side',
        h('h1', 'Choose a material, then ask it a question'),
        findMaterial(pick),
        about,
        asks,
        h(
          'div.row',
          h(
            'button.primary',
            {
              onclick: guard(async () => {
                await chooseMaterial(m.id);
                go('new');
              }),
            },
            'More questions',
          ),
          h('a.btn', { href: '#/guide' }, 'New to DFT? Start here'),
        ),
      ),
      h('div.plate', view.el, cap),
    ),
    h(
      'div.card.stack',
      recent.length > 0 &&
        more(
          (S.jobs || []).length ? 'Latest runs' : 'Finished examples',
          recent
            .slice(0, 3)
            .map(j => j.name)
            .join(', '),
          () => [
            h(
              'div.tiles.six',
              recent.map(j =>
                h(
                  'a.tile',
                  { href: '#/run/' + j.id },
                  runPicture(j),
                  h('b', formulas(j.name)),
                  h(
                    'small',
                    j.status === 'running'
                      ? `Running, ${Math.round(100 * (j.fraction || 0))} %`
                      : ang(j.headline),
                  ),
                ),
              ),
            ),
            h('p', link('#/runs', 'All runs')),
          ],
          (S.jobs || []).length > 0,
        ),
      more(
        'Browse the materials',
        `${S.boot.materials.filter(x => x.source !== 'prototype').length} crystals and molecules, from semiconductors to MOFs`,
        () => [
          h(
            'div.tiles.four',
            SHELVES.map(([f, name, cover]) => {
              const L = S.boot.materials.filter(x => matches(x, f));
              const first = L.find(x => x.id === cover) || L[0];
              return (
                first &&
                h(
                  'a.tile',
                  { href: '#/materials?f=' + f },
                  h('div.shot', crystal(first.id, first.name)),
                  h('b', name),
                  h('small', String(L.length)),
                )
              );
            }),
          ),
          h('p', link('#/materials', 'All materials')),
        ],
      ),
      more(
        'More to do here',
        'junctions, doping, dark-matter rates, quick answers without a calculation',
        () =>
          h(
            'div.picks',
            [
              ['interfaces', 'Interfaces', 'Join two crystals, or cut one open.'],
              ['defects', 'Defects and doping', 'Exchange, remove or add an atom.'],
              ['hops', 'Hops and barriers', 'How easily an atom gets to its next place.'],
              ['rates', 'Rate Lab', 'From a Lagrangian to events per kilogram and year.'],
              ['toolbox', 'Toolbox', 'Units, carriers, junctions, solar cells.'],
              ['runs', 'Open results', 'Read the output of a calculation done elsewhere.'],
              ['guide', 'Guide', 'What DFT does, and how far to trust it.'],
            ].map(([to, name, text]) => h('a.pick', { href: '#/' + to }, h('b', name), h('small', text))),
          ),
      ),
    ),
  ]);
  view.draw(); // the background, until the structure is there
  await pick(m);
});
