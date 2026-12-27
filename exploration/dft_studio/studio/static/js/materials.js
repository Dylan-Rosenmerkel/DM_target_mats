/* Materials: the list, and the page of one, where it is looked at, analysed and changed. */
import { api } from './api.js';
import { bandChart } from './bands.js';
import { chart } from './charts.js';
import { dataSheet } from './datasheet.js';
import { ask, guard, into, save, toast } from './dialogs.js';
import { add, clear, h } from './dom.js';
import { chooseMaterial } from './draft.js';
import { select } from './fields.js';
import { addDialog, facts, FILTERS, kindOf, matPicker, online, orderOf, refresh } from './picker.js';
import { head, items, kv, link, more, table } from './pieces.js';
import { go, page } from './route.js';
import { S } from './state.js';
import { ang, chem, fmt } from './text.js';
import { bzView, viewer } from './viewer.js';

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
/* ---- one material */
function finerFacts(r) {
  const i = r.info;
  const c = i.cellpar || [];
  return [
    [
      'Angles',
      c.length &&
        c
          .slice(3)
          .map(v => fmt(v, 5) + '°')
          .join('  '),
    ],
    [
      'Atoms in this cell',
      i.natoms + (i.natoms_primitive < i.natoms ? ` (${i.natoms_primitive} in the smallest cell)` : ''),
    ],
    ['Density', fmt(i.density_g_cm3, 4) + ' g/cm³'],
    [
      'Shortest distance',
      i.min_distance && `${fmt(i.min_distance.d, 4)} Å (${i.min_distance.pair.join('–')})`,
    ],
    ['Gap between layers', i.layer_gap_A && fmt(i.layer_gap_A, 3) + ' Å'],
  ];
}
/* the lightest halo particle whose whole kinetic energy (at 776 km/s) reaches the gap; both in eV */
const lightest = gap => (2 * gap) / (776 / 299792.458) ** 2;

page('material', async (box, r) => {
  const id = r.args[0];
  const base = S.boot.materials.find(m => m.id === id);
  const d = await api('structure', { id });
  /* what was measured belongs to the crystal of the library: it stays only as long as the crystal is the same one */
  const SAME = ['primitive', 'conventional', 'supercell', 'symmetrise'];
  d.same = true;
  let cur = d;
  const hist = [d];
  const rec = { ...base, ...(d.record || {}) };
  const V0 = viewer(d.view, {
    height: 420,
    onpick: a => drawSel(a),
  });
  const selBox = h('div.small.muted', { style: { marginTop: '8px' } });
  function drawSel(a) {
    clear(selBox, a ? `Selected: ${a.el}. Its editing tools are under "Change the structure".` : '');
  }
  const title = rec.name || d.info.formula;
  /* an untouched library entry goes out in its smallest cell, an edited one exactly as it is on screen */
  const compute = guard(async () => {
    if (cur === d) await chooseMaterial(id);
    else
      S.mem.structure = {
        structure: cur.structure,
        info: cur.info,
        view: cur.view,
        character: cur.character,
        name: title + ' (edited)',
        id,
        gap: cur.same ? rec.gap_exp : undefined,
      };
    go('new');
  });
  const H = head(
    rec.source === 'porous' || rec.source === 'molecular' || /[a-z]{4}/.test(title) ? title : chem(title),
    [kindOf(rec), rec.note ? h('span', { style: { display: 'block' } }, ang(rec.note)) : ''],
    id.startsWith('usr-') &&
      h(
        'button.danger',
        {
          onclick: guard(async () => {
            await api('delete_material', { id });
            await refresh();
            go('materials');
            toast('Material removed. Its runs are kept.', {
              label: 'Undo',
              act: async () => {
                const s = await api('save_material', {
                  name: rec.name,
                  structure: d.structure,
                  note: rec.note || '',
                  link: rec.link,
                  gap_exp: rec.gap_exp,
                });
                await refresh();
                go('material/' + s.id);
              },
            });
          }),
        },
        'Remove',
      ),
    h('a.btn', { href: '#/interfaces?a=' + id }, 'Build a junction'),
    h('a.btn', { href: '#/defects?m=' + id }, 'Dope it'),
    h('a.btn', { href: '#/hops?m=' + id }, 'Move an atom'),
    h('button.primary', { onclick: compute }, 'Calculate'),
  );
  const apply = async ops => {
    const list = [].concat(ops);
    const n = await api('structure', { structure: cur.structure, ops: list });
    n.same = cur.same && list.every(o => SAME.includes(o.op));
    hist.push(n);
    cur = n;
    V0.set(n.view);
    draw();
  };
  const undo = h(
    'button.sm',
    {
      onclick: () => {
        if (hist.length > 1) {
          hist.pop();
          cur = hist[hist.length - 1];
          V0.set(cur.view);
          draw();
        }
      },
    },
    'Undo',
  );
  const side = h('div.gap');
  const low = h('div.card.stack');
  const known = dataSheet(id, d);
  const changed = h(
    'p.muted',
    'You changed the crystal. What was computed and measured belongs to the original; Undo brings both back.',
  );
  add(box, [
    h('p.crumb', link('#/materials', 'Materials')),
    H,
    h('div.grid.view', h('div', V0.el, selBox), side),
    h('div.known', known, changed),
    low,
  ]);
  function draw() {
    const g = cur.same ? rec.gap_exp : null;
    const gap = [
      'Measured gap',
      !cur.same
        ? 'none for a changed crystal'
        : g == null
          ? 'not stored'
          : g === 0
            ? 'none (metal or semimetal)'
            : `${fmt(g, 4)} eV${rec.gap_type ? ', ' + rec.gap_type : ''}`,
    ];
    const source = rec.link
      ? h('a', { href: rec.link, target: '_blank', rel: 'noopener' }, rec.note || 'entry')
      : rec.ref ||
        {
          curated: 'Textbook lattice constants and gaps',
          project: 'This repository',
          prototype: 'AFLOW prototype library',
        }[rec.source];
    clear(
      side,
      facts(
        cur,
        rec.magnet && cur.same ? [gap, ['Magnetic order', orderOf(rec.magnet)]] : [gap],
        guard(() => apply({ op: 'symmetrise' })),
      ),
      h(
        'div.stack',
        more('More facts', 'density, distances, source', () =>
          kv([...finerFacts(cur), ['Remark', rec.gap_note], ['Source', source]]),
        ),
        g > 0 &&
          more('As a dark-matter target', `from ${fmt(lightest(g) / 1000, 3)} keV`, () =>
            h(
              'div',
              h(
                'p',
                `Dark matter heavier than ${fmt(lightest(g) / 1000, 3)} keV can lift an electron across the gap. Dark matter that is absorbed needs only ${fmt(g, 3)} eV.`,
              ),
              h('a.btn', { href: '#/rates?m=' + id }, 'Estimate the event rate'),
            ),
          ),
      ),
    );
    undo.hidden = hist.length < 2;
    known.hidden = !cur.same;
    changed.hidden = cur.same;
    clear(
      low,
      more('Change the structure', 'supercell, single layer, strain, swap atoms, alloy', () => editor()),
      more('Atoms', `${cur.sites.length || '?'} distinct ${cur.sites.length === 1 ? 'site' : 'sites'}`, () =>
        atomsTable(),
      ),
      more('X-ray powder pattern', 'compare with a measurement', xrd),
      more('Brillouin zone and band path', 'where the special points are', bz),
      cur.same &&
        S.boot.epm.includes(d.info.formula) &&
        more('Instant band structure', 'empirical pseudopotentials, no DFT run', bandsNow),
      more(
        'Pores and empty space',
        cur.character === 'porous' || rec.source === 'porous'
          ? 'cavity size, channels, surface area'
          : 'largest holes, where extra atoms could sit',
        holes,
      ),
      cur.units &&
        cur.units.length &&
        cur.character === 'molecular' &&
        more('Molecules in the crystal', cur.units.map(u => `${u.count} × ${u.formula}`).join(', '), () =>
          h(
            'div.row',
            h(
              'button',
              { onclick: guard(() => apply({ op: 'molecule' })) },
              'Take one molecule out into a box',
            ),
            h('span.muted.small', 'Compare its energy and gap with the crystal.'),
          ),
        ),
      more('Export', 'CIF, POSCAR, XYZ, Quantum ESPRESSO', exporter),
    );
  }
  function editor() {
    const n = [2, 2, 2];
    const st = [0, 0, 0];
    let fac = 1;
    const els = cur.info.elements;
    const sw = { from: els[0], to: '' };
    const al = { from: els[0], to: '', x: 0.25 };
    const elIn = (o, k) =>
      h('input', {
        placeholder: 'e.g. Ge',
        style: { width: '90px' },
        oninput: e => (o[k] = e.target.value.trim()),
      });
    const line = (t, ...k) =>
      h(
        'div.row',
        { style: { padding: '7px 0' } },
        h('span', { style: { minWidth: '160px' }, class: 'small muted' }, t),
        k,
      );
    const num = (a, i) =>
      h('input', {
        type: 'number',
        min: 1,
        max: 12,
        value: a[i],
        style: { width: '62px' },
        oninput: e => (a[i] = +e.target.value),
      });
    const G = o => guard(() => apply(typeof o === 'function' ? o() : o));
    return h(
      'div',
      h(
        'div.row',
        undo,
        cur !== d &&
          h(
            'button.sm',
            {
              onclick: guard(async () => {
                const nme = await ask('Name for the new material', title + ' edited');
                if (nme) {
                  const s = await api('save_material', {
                    name: nme,
                    structure: cur.structure,
                    note: 'edited from ' + title,
                  });
                  await refresh();
                  go('material/' + s.id);
                }
              }),
            },
            'Save as a new material',
          ),
      ),
      line(
        'Cell',
        h('button.sm', { onclick: G({ op: 'primitive' }) }, 'Smallest cell'),
        h('button.sm', { onclick: G({ op: 'conventional' }) }, 'Standard cell'),
      ),
      line(
        'Repeat',
        num(n, 0),
        num(n, 1),
        num(n, 2),
        h('button.sm', { onclick: G(() => ({ op: 'supercell', n })) }, 'Make supercell'),
      ),
      cur.character === 'layered' &&
        line(
          'Single layer',
          h('button.sm', { onclick: G({ op: 'monolayer', vacuum: 15 }) }, 'Peel off one layer'),
          h('button.sm', { onclick: () => go('interfaces?ribbon=' + rec.id) }, 'Cut a ribbon'),
        ),
      !['molecule', 'molecular'].includes(cur.character) &&
        line('Quantum dot', h('button.sm', { onclick: () => go('interfaces?dot=' + rec.id) }, 'Cut a dot')),
      line(
        'Strain along a, b, c (%)',
        [0, 1, 2].map(i =>
          h('input', {
            type: 'number',
            step: 0.5,
            value: 0,
            style: { width: '72px' },
            oninput: e => (st[i] = +e.target.value),
          }),
        ),
        h('button.sm', { onclick: G(() => ({ op: 'strain', percent: st })) }, 'Apply'),
      ),
      line(
        'Scale every length by',
        h('input', {
          type: 'number',
          step: 0.005,
          value: 1,
          style: { width: '90px' },
          oninput: e => (fac = +e.target.value),
        }),
        h('button.sm', { onclick: G(() => ({ op: 'scale', factor: fac })) }, 'Apply'),
      ),
      line(
        'Replace all',
        select(els, sw.from, v => (sw.from = v), { style: 'width:80px' }),
        'by',
        elIn(sw, 'to'),
        h('button.sm', { onclick: G(() => ({ op: 'swap', from: sw.from, element: sw.to })) }, 'Replace'),
      ),
      line(
        'Random alloy: replace',
        h('input', {
          type: 'number',
          step: 0.05,
          min: 0,
          max: 1,
          value: 0.25,
          style: { width: '78px' },
          oninput: e => (al.x = +e.target.value),
        }),
        'of',
        select(els, al.from, v => (al.from = v), { style: 'width:80px' }),
        'by',
        elIn(al, 'to'),
        h(
          'button.sm',
          { onclick: G(() => ({ op: 'alloy', from: al.from, element: al.to, x: al.x })) },
          'Mix',
        ),
      ),
      h(
        'p.muted.small',
        'The mix is chosen so that its neighbour pairs are as close as possible to a perfectly random alloy. Make a supercell first. Single impurities and vacancies are on the ',
        link('#/defects?m=' + id, 'Defects and doping'),
        ' page. After a change of shape or chemistry, relax the structure before you trust other results.',
      ),
    );
  }
  const atomsTable = () =>
    h(
      'div',
      h(
        'p.muted.small',
        'Positions are fractions of the cell vectors. Atoms on the same line are equivalent by symmetry.',
      ),
      table(
        ['Element', 'Equivalent atoms', 'x', 'y', 'z'],
        cur.sites.map(s => {
          const a = cur.structure.atoms[s.index];
          return [a[0], s.count, a[1].toFixed(5), a[2].toFixed(5), a[3].toFixed(5)];
        }),
        { num: [1, 2, 3, 4], scroll: true },
      ),
    );
  const xrd = () => {
    const out = h('div');
    let wl = 1.5406;
    let probe = 'x';
    const run = () =>
      into(out, async () => {
        const p = (await api('tools/xrd', { structure: cur.structure, wavelength: wl, probe })).peaks;
        const x = [];
        const y = [];
        for (let t = 5; t <= 90; t += 0.05) {
          x.push(+t.toFixed(2));
          let s = 0;
          for (const q of p) {
            const u = (t - q.tt) / 0.11;
            if (Math.abs(u) < 30) s += q.I / (1 + u * u);
          }
          y.push(s);
        }
        const top = [...p].sort((a, b) => b.I - a.I).slice(0, 7);
        return h(
          'div',
          chart({
            title: 'Powder pattern',
            read: `What ${probe === 'x' ? 'an X-ray machine' : 'a neutron diffractometer'} records from a powder of this crystal. Each peak belongs to one family of planes, named by the three numbers above it. Compare the positions with a measurement to see whether it is the same crystal.${probe === 'x' ? '' : ' Neutrons see the nuclei: light elements such as hydrogen and oxygen stand out as much as heavy ones.'}`,
            file: probe === 'x' ? 'xrd' : 'neutron-pattern',
            height: 270,
            x: { label: 'Diffraction angle 2θ (degrees)', lim: [5, 90] },
            y: { label: 'Intensity (strongest = 100)', zero: true },
            series: [{ x, y, width: 1.5 }],
            texts: top.map(q => ({ x: q.tt, y: q.I, text: q.hkl, dy: -6 })),
          }),
          h(
            'details.more',
            h('summary', 'Lines'),
            h(
              'div.body',
              table(
                ['Plane', '2θ (°)', 'Spacing (Å)', 'Intensity', 'Equivalent planes'],
                p
                  .filter(q => q.I > 0.3)
                  .map(q => [q.hkl, q.tt.toFixed(3), q.d.toFixed(4), q.I.toFixed(1), q.mult]),
                { num: [1, 2, 3, 4], scroll: true },
              ),
            ),
          ),
        );
      });
    run();
    return h(
      'div',
      h(
        'div.row',
        { style: { marginBottom: '8px' } },
        h('span.small.muted', 'Radiation'),
        select(
          [
            ['1.5406', 'Cu Kα₁ (1.5406 Å)'],
            ['0.7093', 'Mo Kα₁ (0.7093 Å)'],
            ['1.7889', 'Co Kα₁ (1.7889 Å)'],
            ['1.0', 'Synchrotron, 1.0 Å'],
            ['n1.5406', 'Neutrons, 1.54 Å'],
            ['n2.4', 'Neutrons, 2.4 Å'],
          ],
          '1.5406',
          v => {
            probe = v[0] === 'n' ? 'neutrons' : 'x';
            wl = +v.replace('n', '');
            run();
          },
          { style: 'width:auto' },
        ),
      ),
      out,
      h(
        'p.muted.tiny',
        'Kinematic theory, atoms at rest; neutral-atom form factors for X-rays, scattering lengths of the natural elements for neutrons. Line positions depend only on the cell; heights are approximate.',
      ),
    );
  };
  const bz = async () => {
    const b = await api('tools/bz', { structure: cur.structure });
    return h(
      'div.grid.g2',
      h('div', bzView(b).el, h('p.muted.tiny', 'Orange: the path along which bands are drawn.')),
      h(
        'div',
        h(
          'p.small',
          `Lattice: ${b.lattice || 'general'}. Path: ${(b.path || '').replace(/G/g, 'Γ').replace(/,/g, ' | ')}`,
        ),
        table(
          ['Point', 'Fractions of the reciprocal vectors'],
          Object.entries(b.frac || {}).map(([k, v]) => [
            k === 'G' ? 'Γ' : k,
            v.map(x => fmt(x, 4)).join('  '),
          ]),
          { scroll: true },
        ),
      ),
    );
  };
  const bandsNow = async () => {
    const b = await api('tools/epm', { material: d.info.formula });
    const P = b.points;
    return h(
      'div',
      bandChart({
        x: b.x,
        ticks: b.ticks,
        e: [b.e],
        file: 'epm-bands',
        ref: 0,
        lim: [-13, 8],
        title: `${d.info.formula}, empirical pseudopotentials`,
      }),
      h(
        'p.muted.small',
        `Fitted to optical data by Cohen and Bergstresser (Phys. Rev. 141, 789, 1966), without spin-orbit coupling. A teaching and preview tool: use DFT for anything new. Direct gap at Γ ${fmt(P.G[4] - P.G[3], 3)} eV; lowest conduction state along Γ–X ${fmt(P.Delta_min.E, 3)} eV.`,
      ),
    );
  };
  const holes = async () => {
    const [v, p] = await Promise.all([
      api('tools/voids', { structure: cur.structure }),
      cur.info.natoms <= 700 ? api('tools/pores', { structure: cur.structure }) : null,
    ]);
    const ch = p ? p.channels.filter(Boolean).length : 0;
    return h(
      'div.gap',
      p &&
        items([
          {
            label: 'Largest cavity',
            value: p.lcd,
            unit: 'Å',
            note: 'Diameter of the biggest ball that fits inside',
          },
          {
            label: 'Widest channel',
            value: p.pld,
            unit: 'Å',
            note:
              p.pld > 0
                ? `Biggest ball that can travel through (${ch === 3 ? 'in all directions' : ch + (ch === 1 ? ' direction' : ' directions')})`
                : 'Closed: nothing can pass',
          },
          {
            label: 'Empty volume',
            value: 100 * p.void,
            unit: '%',
            note: 'Outside all van der Waals spheres',
          },
          { label: 'Pore volume', value: p.pore_volume_cm3_g, unit: 'cm³/g' },
          {
            label: 'Inner surface',
            value: Math.round(p.area_m2_g),
            unit: 'm²/g',
            note: 'Reachable by a nitrogen-sized ball (radius 1.86 Å)',
          },
        ]),
      v.sites.length
        ? h(
            'div',
            h('h4', 'Possible sites for extra atoms'),
            table(
              ['Position (fractions)', 'Room (Å)', 'Surroundings'],
              v.sites.map(s => [
                s.pos.map(x => x.toFixed(3)).join('  '),
                s.radius.toFixed(2),
                ang(s.neighbours),
              ]),
              { num: [1] },
            ),
          )
        : h('p.muted.small', 'Dense crystal: no hole larger than 0.6 Å.'),
      h(
        'p.muted.tiny',
        'Hard spheres with tabulated van der Waals radii. Checked against published values for IRMOF-1, ZIF-8, Mg-MOF-74 and HKUST-1.',
      ),
    );
  };
  const exporter = () =>
    h(
      'div.row',
      [
        ['cif', 'CIF'],
        ['vasp', 'POSCAR'],
        ['xyz', 'XYZ'],
        ['espresso', 'Quantum ESPRESSO'],
      ].map(([k, t]) =>
        h(
          'button.sm',
          {
            onclick: guard(async () => {
              const t_ = await api('tools/export', { structure: cur.structure, format: k });
              save(
                cur.info.formula + { cif: '.cif', vasp: '.vasp', xyz: '.xyz', espresso: '.in' }[k],
                t_.text,
              );
            }),
          },
          t,
        ),
      ),
    );
  draw();
});
