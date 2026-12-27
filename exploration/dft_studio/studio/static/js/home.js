/* First page: choose a material, ask a question, go on with what is there. */
import { api } from './api.js';
import { askButton, findMaterial, materialOf, nameOf_ } from './ask.js';
import { guard } from './dialogs.js';
import { add, clear, h } from './dom.js';
import { chooseMaterial } from './draft.js';
import { workplace, WORKPLACES } from './pages.js';
import { kindOf, matches } from './picker.js';
import { crystal, runPicture } from './picture.js';
import { link, more } from './pieces.js';
import { go, page } from './route.js';
import { allRuns, goal, S } from './state.js';
import { ang, chem, fmt, formulas } from './text.js';
import { viewer } from './viewer.js';

export const ASKED_FIRST = ['bands', 'optics', 'phonons', 'dos', 'relax', 'eos'];
export const SHOWPIECES = [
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
/* copies along a and b that give a long, thin cell a usable shape */
const wide = ([a, b, c], natoms) => {
  const n = [1, 1, 1];
  for (const [i, d] of [a, b].entries()) while (d * n[i] * 1.9 < c && natoms * n[0] * n[1] < 200) n[i]++;
  return n;
};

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
        () => h('div.benches', WORKPLACES.map(workplace)),
      ),
    ),
  ]);
  view.draw(); // the background, until the structure is there
  await pick(m);
});
