/* Materials: the list, and the page of one, where it is looked at, analysed and changed. */
import {
  atomsTable,
  emptySpace,
  exportButtons,
  instantBands,
  powderPattern,
  zoneAndPath,
} from './analysis.js';
import { api } from './api.js';
import { dataSheet } from './datasheet.js';
import { guard, toast } from './dialogs.js';
import { add, clear, h } from './dom.js';
import { chooseMaterial } from './draft.js';
import { editor, Workpiece } from './editor.js';
import { addDialog, facts, FILTERS, kindOf, matPicker, online, orderOf, refresh } from './picker.js';
import { head, kv, link, more } from './pieces.js';
import { go, page } from './route.js';
import { S } from './state.js';
import { ang, chem, fmt } from './text.js';
import { viewer } from './viewer.js';

page('materials', (box, r) => {
  if (FILTERS.some(([k]) => k === r.q.f)) S.mem.mf = r.q.f;
  S.mem.me = S.mem.me || new Set();
  add(box, [
    head(
      'Materials',
      'Blue and orange mark filled and empty states; the space between them is the band gap, drawn to scale.',
      h('button', { onclick: () => online('') }, 'Search online databases'),
      h('button.primary', { onclick: () => addDialog() }, 'Add a material'),
    ),
    matPicker(null, { q: S.mem.mq, filter: S.mem.mf, elements: S.mem.me, remember: true }),
    h(
      'p.muted.tiny',
      { style: { marginTop: '26px' } },
      'Gaps are measured values (low temperature where known). MOFs and zeolites: structure files of RASPA 2 (MIT licence). Structure types: AFLOW prototypes. Details on each material page.',
    ),
  ]);
});

/* ---- one material: c is the crystal as it is on screen, rec the entry of the library */
page('material', async (box, r) => {
  const id = r.args[0];
  const d = await api('structure', { id });
  const rec = { ...S.boot.materials.find(m => m.id === id), ...(d.record || {}) };
  const title = rec.name || d.info.formula;
  const picked = h('div.small.muted', { style: { marginTop: '8px' } });
  const sayPicked = a =>
    clear(picked, a ? `Selected: ${a.el}. Its editing tools are under "Change the structure".` : '');
  const picture = viewer(d.view, { height: 420, onpick: sayPicked });
  const side = h('div.gap');
  const folds = h('div.card.stack');
  const known = dataSheet(id, d);
  const changed = h(
    'p.muted',
    'You changed the crystal. What was computed and measured belongs to the original; Undo brings both back.',
  );
  const piece = new Workpiece(d, c => {
    picture.set(c.view);
    draw();
  });
  const draw = () => {
    const c = piece.now;
    clear(
      side,
      shownFacts(piece, rec),
      h('div.stack', moreFacts(c, rec), c.same && rec.gap_exp > 0 && asTarget(id, rec.gap_exp)),
    );
    known.hidden = !c.same;
    changed.hidden = c.same;
    clear(folds, tools(piece, rec, title));
  };
  add(box, [
    h('p.crumb', link('#/materials', 'Materials')),
    heading(piece, rec, title),
    h('div.grid.view', h('div', picture.el, picked), side),
    h('div.known', known, changed),
    folds,
  ]);
  draw();
});

/* ---- the head of the page */
function heading(piece, rec, title) {
  const { id } = rec;
  /* an untouched library entry goes out in its smallest cell, an edited one exactly as it is on screen */
  const calculate = guard(async () => {
    const { structure, info, view, character, same } = piece.now;
    const gap = same ? rec.gap_exp : undefined;
    if (piece.changed)
      S.mem.structure = { structure, info, view, character, name: title + ' (edited)', id, gap };
    else await chooseMaterial(id);
    go('new');
  });
  const inWords = rec.source === 'porous' || rec.source === 'molecular' || /[a-z]{4}/.test(title);
  return head(
    inWords ? title : chem(title),
    [kindOf(rec), rec.note ? h('span', { style: { display: 'block' } }, ang(rec.note)) : ''],
    id.startsWith('usr-') && removeButton(rec, piece.first.structure),
    h('a.btn', { href: '#/interfaces?a=' + id }, 'Build a junction'),
    h('a.btn', { href: '#/defects?m=' + id }, 'Dope it'),
    h('a.btn', { href: '#/hops?m=' + id }, 'Move an atom'),
    h('button.primary', { onclick: calculate }, 'Calculate'),
  );
}
function removeButton(rec, structure) {
  const putBack = async () => {
    const { name, note = '', link: address, gap_exp } = rec;
    const { id } = await api('save_material', { name, structure, note, link: address, gap_exp });
    await refresh();
    go('material/' + id);
  };
  const remove = guard(async () => {
    await api('delete_material', { id: rec.id });
    await refresh();
    go('materials');
    toast('Material removed. Its runs are kept.', { label: 'Undo', act: putBack });
  });
  return h('button.danger', { onclick: remove }, 'Remove');
}

/* ---- the facts beside the picture */
function gapInWords({ gap_exp: g, gap_type: kind }, same) {
  if (!same) return 'none for a changed crystal';
  if (g == null) return 'not stored';
  return g === 0 ? 'none (metal or semimetal)' : `${fmt(g, 4)} eV${kind ? ', ' + kind : ''}`;
}
function shownFacts(piece, rec) {
  const c = piece.now;
  const measured = [['Measured gap', gapInWords(rec, c.same)]];
  if (rec.magnet && c.same) measured.push(['Magnetic order', orderOf(rec.magnet)]);
  return facts(
    c,
    measured,
    guard(() => piece.apply({ op: 'symmetrise' })),
  );
}
const SOURCE = {
  curated: 'Textbook lattice constants and gaps',
  project: 'This repository',
  prototype: 'AFLOW prototype library',
};
const moreFacts = (c, rec) =>
  more('More facts', 'density, distances, source', () => {
    const i = c.info;
    const angles = (i.cellpar || []).slice(3).map(v => fmt(v, 5) + '°');
    const smallest = i.natoms_primitive < i.natoms ? ` (${i.natoms_primitive} in the smallest cell)` : '';
    const near = i.min_distance;
    return kv([
      ['Angles', angles.join('  ')],
      ['Atoms in this cell', i.natoms + smallest],
      ['Density', fmt(i.density_g_cm3, 4) + ' g/cm³'],
      ['Shortest distance', near && `${fmt(near.d, 4)} Å (${near.pair.join('–')})`],
      ['Gap between layers', i.layer_gap_A && fmt(i.layer_gap_A, 3) + ' Å'],
      ['Remark', rec.gap_note],
      [
        'Source',
        rec.link
          ? h('a', { href: rec.link, target: '_blank', rel: 'noopener' }, rec.note || 'entry')
          : rec.ref || SOURCE[rec.source],
      ],
    ]);
  });
/* the lightest halo particle whose whole kinetic energy (at 776 km/s) reaches the gap; both in eV */
const lightest = gap => (2 * gap) / (776 / 299792.458) ** 2;
function asTarget(id, gap) {
  const mass = fmt(lightest(gap) / 1000, 3);
  return more('As a dark-matter target', `from ${mass} keV`, () =>
    h(
      'div',
      h(
        'p',
        `Dark matter heavier than ${mass} keV can lift an electron across the gap. Dark matter that is absorbed needs only ${fmt(gap, 3)} eV.`,
      ),
      h('a.btn', { href: '#/rates?m=' + id }, 'Estimate the event rate'),
    ),
  );
}

/* ---- what can be done with it, each closed at first */
function tools(piece, rec, title) {
  const c = piece.now;
  const { formula } = piece.first.info;
  const sites = c.sites.length;
  const porous = c.character === 'porous' || rec.source === 'porous';
  return [
    more('Change the structure', 'supercell, single layer, strain, swap atoms, alloy', () =>
      editor(piece, rec, title),
    ),
    more('Atoms', `${sites || '?'} distinct ${sites === 1 ? 'site' : 'sites'}`, () => atomsTable(c)),
    more('X-ray powder pattern', 'compare with a measurement', () => powderPattern(c)),
    more('Brillouin zone and band path', 'where the special points are', () => zoneAndPath(c)),
    c.same &&
      S.boot.epm.includes(formula) &&
      more('Instant band structure', 'empirical pseudopotentials, no DFT run', () => instantBands(formula)),
    more(
      'Pores and empty space',
      porous ? 'cavity size, channels, surface area' : 'largest holes, where extra atoms could sit',
      () => emptySpace(c),
    ),
    c.character === 'molecular' && c.units?.length > 0 && molecules(piece),
    more('Export', 'CIF, POSCAR, XYZ, Quantum ESPRESSO', () => exportButtons(c)),
  ];
}
const molecules = piece =>
  more('Molecules in the crystal', piece.now.units.map(u => `${u.count} × ${u.formula}`).join(', '), () =>
    h(
      'div.row',
      h(
        'button',
        { onclick: guard(() => piece.apply({ op: 'molecule' })) },
        'Take one molecule out into a box',
      ),
      h('span.muted.small', 'Compare its energy and gap with the crystal.'),
    ),
  );
