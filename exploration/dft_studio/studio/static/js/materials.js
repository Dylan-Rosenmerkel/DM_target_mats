/* Materials: browse, look at, analyse, edit, add. */
'use strict';
const FILTERS = [
  ['all', 'All'],
  ['semi', 'Semiconductors'],
  ['metal', 'Metals'],
  ['narrow', 'Gap below 1.2 eV'],
  ['layer', 'Layered'],
  ['magnet', 'Magnets'],
  ['mof', 'MOFs, COFs, ZIFs'],
  ['zeo', 'Zeolites'],
  ['org', 'Organic crystals'],
  ['molecule', 'Molecules'],
  ['project', 'This project'],
  ['proto', 'Structure types'],
  ['user', 'Yours'],
];
const LAYERWORD = /layer|graphite|hexagonal bn|2H|1T|tetradymite|black phos|A7/i;
function matches(r, f) {
  const g = r.gap_exp;
  const p = r.proto_name || '';
  switch (f) {
    case 'semi':
      return g > 0 && g < 4;
    case 'metal':
      return g === 0;
    case 'narrow':
      return g != null && g > 0 && g < 1.2;
    case 'layer':
      return LAYERWORD.test(p) || /^prj/.test(r.id);
    case 'magnet':
      return !!r.magnet;
    case 'mof':
      return /MOF|COF|ZIF/.test(p);
    case 'zeo':
      return p === 'Zeolite';
    case 'org':
      return /Organic|Molecular crystal|Polymer/.test(p);
    case 'molecule':
      return p === 'Molecule';
    case 'project':
      return r.source === 'project';
    case 'proto':
      return r.source === 'prototype';
    case 'user':
      return r.id.startsWith('usr-');
  }
  return r.source !== 'prototype' && p !== 'Molecule';
}
/* "Si", "silicon", "gallium arsenide", "ga as", "SrSn2As2", "perovskite", "gap<1" */
function finder(q) {
  q = q.trim();
  if (!q) return () => 1;
  const common = COMMON_NAME[q.toLowerCase()];
  const m = q.match(/^gap\s*([<>])=?\s*([\d.]+)$/i);
  if (m) return r => (r.gap_exp != null && (m[1] === '<' ? r.gap_exp < +m[2] : r.gap_exp > +m[2]) ? 1 : 0);
  const low = q.toLowerCase();
  const els = q.split(/[\s,-]+/);
  const elements = els.length > 1 && els.every(e => /^[A-Z][a-z]?$/.test(e));
  const set = f => new Set(f.match(/[A-Z][a-z]?/g) || []);
  /* the same text for the same formula, whatever the order of the elements */
  const sorted = f =>
    [...f.matchAll(/([A-Z][a-z]?)(\d*)/g)]
      .map(m => m[1] + (m[2] || 1))
      .sort()
      .join(' ');
  const symbol = PERIODIC.some(row => row.includes(q)); // then only what contains the element, not 'dichalcogenide' for Ge
  const same = /^([A-Z][a-z]?\d*)+$/.test(q) ? sorted(q) : common && sorted(common);
  const named = !elements && !symbol && !common && elementsNamed(q);
  return r => {
    if (named) {
      const s = set(r.formula);
      /* the element or compound itself, then what is called so, then what contains it */
      if (named.every(e => s.has(e)))
        return s.size === named.length ? 4 : (r.name || '').toLowerCase().startsWith(low) ? 3 : 1;
    }
    if (elements) {
      const s = set(r.formula);
      return els.every(e => s.has(e)) ? 1 : 0;
    }
    const f = r.formula.toLowerCase();
    const n = (r.name || '').toLowerCase();
    if (f === low || n === low || (same && sorted(r.formula) === same))
      return common && n.includes(low) ? 5 : 4;
    if (symbol) return set(r.formula).has(q) ? 2 + f.startsWith(low) : 0;
    if (n.startsWith(low) || f.startsWith(low)) return 3;
    const kind = (r.proto_name || '').toLowerCase();
    if (kind.includes(low) || kind.replace(/ /g, '').includes(low)) return named ? 0.5 : 1; // zinc is also in zincblende
    return n.includes(low) || (low.length > 2 && f.includes(low)) ? 1 : 0;
  };
}
const SYSTEM = {
  a: 'Triclinic',
  m: 'Monoclinic',
  o: 'Orthorhombic',
  t: 'Tetragonal',
  h: 'Hexagonal',
  c: 'Cubic',
};
/* the structure type in words. AFLOW labels hold the crystal system, the space group and often the Strukturbericht name */
function kindOf(r) {
  const p = r.proto_name || '';
  const a = p.match(/^AFLOW \w+?_([amothc])([A-Z])\d+_(\d+)_[^,]*(?:, (.+))?$/);
  if (a) {
    const system = a[1] === 'h' && a[2] === 'R' ? 'Rhombohedral' : SYSTEM[a[1]];
    return a[4]
      ? `${system}, ${a[4].replace(/\\/g, '').replace(/_(\w+)/, (_, s) => lowered(s))} type`
      : `${system}, space group ${a[3]}`;
  }
  return p
    .replace(/\(.*?\)/g, '')
    .replace(/;.*/, '')
    .replace(/ A\d? B\d?( C\d?)?(?=[ ,]|$)/, '')
    .replace(/\s+/g, ' ')
    .trim();
}
/* 'antiferromagnet below 118 K, 4.6 μB' */
const orderOf = m =>
  m.order + (m.T ? ` below ${fmt(m.T, 4)} K` : '') + (m.moment ? `, ${fmt(m.moment, 2)} μB` : '');
function matCard(r, href, shelf) {
  const g = r.gap_exp;
  const big = r.source === 'porous' || r.source === 'molecular';
  const fact =
    shelf === 'magnet'
      ? r.magnet.order[0].toUpperCase() + orderOf({ ...r.magnet, moment: null }).slice(1)
      : big && r.natoms
        ? `${r.natoms} atoms per cell`
        : g != null
          ? g === 0
            ? 'Metal or semimetal'
            : `Gap ${fmt(g, 3)} eV${r.gap_type ? ', ' + r.gap_type : ''}`
          : r.gap_calc != null
            ? `Computed gap ${fmt(r.gap_calc, 3)} eV`
            : '';
  return h(
    'a.mat',
    { href },
    h('div.shot', crystal(r.id, r.name)),
    h('b', big || /[a-z]{4}/.test(r.name) ? r.name : chem(r.name)),
    h('small', big ? chem(r.formula) : kindOf(r)),
    fact && h('small', fact),
    g != null && shelf !== 'magnet' && gapLine(g),
  );
}
const PERIODIC = [
  'H . . . . . . . . . . . . . . . . He',
  'Li Be . . . . . . . . . . B C N O F Ne',
  'Na Mg . . . . . . . . . . Al Si P S Cl Ar',
  'K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr',
  'Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe',
  'Cs Ba La Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn',
  '. . . Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu .',
  '. . . Th Pa U Np Pu Am Cm . . . . . . . .',
].map(l => l.split(' '));
const elementsOf = r => (r._els ??= new Set(r.formula.match(/[A-Z][a-z]?/g) || []));
/* periodic table: elements that every shown material must contain; on() after each change. .limit(records) greys out the rest */
function periodicTable(chosen, on) {
  const B = {};
  const e = h(
    'div.ptable',
    { role: 'group', 'aria-label': 'Elements the material must contain' },
    PERIODIC.flat().map(x => {
      if (x === '.') return h('span');
      B[x] = h(
        'button',
        {
          type: 'button',
          style: { '--c': elColor(x) },
          'aria-pressed': String(chosen.has(x)),
          onclick: () => {
            if (!chosen.delete(x)) chosen.add(x);
            B[x].setAttribute('aria-pressed', String(chosen.has(x)));
            on();
          },
        },
        x,
      );
      return B[x];
    }),
  );
  e.limit = L => {
    const there = new Set(L.flatMap(r => [...elementsOf(r)]));
    for (const x in B) B[x].disabled = !there.has(x) && !chosen.has(x);
  };
  return e;
}
/* reusable picker: search + chips + cards; on(record) */
const FIRST_CARDS = 20;
/* the entries of the library that fit a search, a shelf and the chosen elements, best first */
function foundMaterials(q, f, els) {
  const t = finder(q);
  return S.boot.materials
    .map((r, i) => [r, q ? t(r) : 1, i])
    .filter(([r, s]) => s && ((q || els.size) && f === 'all' ? true : matches(r, f)))
    .filter(([r]) => [...els].every(x => elementsOf(r).has(x)))
    .sort((a, b) => b[1] - a[1] || a[2] - b[2])
    .map(x => x[0]);
}
function matPicker(on, o = {}) {
  let q = o.q || '';
  let f = o.filter || 'all';
  let n = FIRST_CARDS;
  const els = o.elements || new Set();
  const grid = h('div.mats');
  const count = h('span.muted.small');
  const rest = h('div', { style: { marginTop: '32px', textAlign: 'center' } });
  const draw = () => {
    const L = foundMaterials(q, f, els);
    elements.limit(L);
    choose.textContent = els.size ? `Elements: ${[...els].join(', ')}` : 'Elements';
    clear(
      grid,
      L.slice(0, n).map(r => {
        const c = matCard(r, '#/material/' + r.id, f);
        if (o.chosen) {
          c.setAttribute('role', 'button');
          c.setAttribute('aria-pressed', String(o.chosen.has(r.id)));
        }
        if (on)
          c.addEventListener('click', e => {
            e.preventDefault();
            on(r);
            if (o.chosen) c.setAttribute('aria-pressed', String(o.chosen.has(r.id)));
          });
        return c;
      }),
    );
    clear(
      count,
      `${L.length} ${L.length === 1 ? 'material' : 'materials'} `,
      o.chosen &&
        L.length < 60 &&
        L.length > 1 &&
        h(
          'button.sm',
          {
            onclick: () => {
              for (const x of L) if (!o.chosen.has(x.id)) on(x);
              draw();
            },
          },
          `Add all ${L.length}`,
        ),
    );
    clear(
      rest,
      L.length > n &&
        h(
          'button',
          {
            onclick: () => {
              n += 60;
              draw();
            },
          },
          `Show more (${L.length - n} left)`,
        ),
      !L.length &&
        h(
          'div.empty',
          h('p', 'Nothing here matches. Search the online databases, or let Studio propose structures.'),
          h(
            'div.row.center',
            h('button', { onclick: () => online(q) }, 'Search online'),
            h('button', { onclick: () => addDialog(q) }, 'Start from the formula'),
          ),
        ),
    );
  };
  const inp = h('input', {
    type: 'search',
    placeholder: 'Formula, elements, name or type: SrSn2As2 · Ga As · perovskite · gap<0.5',
    value: q,
    'aria-label': 'Search materials',
    oninput: () => {
      q = inp.value;
      n = FIRST_CARDS;
      draw();
      if (o.remember) S.mem.mq = q;
    },
  });
  const elements = periodicTable(els, () => {
    n = FIRST_CARDS;
    draw();
  });
  const drawer = h('div.wide', { hidden: !els.size, id: 'elements' }, elements);
  const choose = h('button', {
    type: 'button',
    'aria-controls': 'elements',
    'aria-expanded': String(!!els.size),
    onclick: () => {
      drawer.hidden = !drawer.hidden;
      choose.setAttribute('aria-expanded', String(!drawer.hidden));
    },
  });
  const chips = h(
    'div.chips',
    FILTERS.map(([k, t]) =>
      h(
        'button.chip',
        {
          type: 'button',
          'aria-pressed': String(k === f),
          onclick: e => {
            f = k;
            n = FIRST_CARDS;
            if (o.remember) S.mem.mf = k;
            [...chips.children].forEach(c => c.setAttribute('aria-pressed', String(c === e.currentTarget)));
            draw();
          },
        },
        t,
      ),
    ),
  );
  draw();
  return h(
    'div.gap',
    h('div.row', h('div', { style: { flex: '1 1 320px' } }, inp), choose),
    drawer,
    h('div.row.between', chips, count),
    grid,
    rest,
  );
}
/* several materials at once; chosen: records to begin with */
const pickMany = (title, chosen, on) => {
  const all = new Map(chosen.map(r => [r.id, r]));
  const use = h('button.primary', {
    onclick: () => {
      d.close();
      on([...all.values()]);
    },
  });
  const names = h('span.muted.small');
  const say = () => {
    use.textContent = all.size ? `Use these ${all.size}` : 'Use none';
    names.textContent = [...all.values()].map(r => r.name).join(', ');
  };
  say();
  const d = dialog(
    title,
    h(
      'div.gap',
      h('div.picked', use, names),
      matPicker(
        r => {
          if (!all.delete(r.id)) all.set(r.id, r);
          say();
        },
        { chosen: all },
      ),
    ),
    true,
  );
};
const pickDialog = (title, on, o) => {
  const d = dialog(
    title,
    matPicker(r => {
      d.close();
      on(r);
    }, o),
    true,
  );
};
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
/* ---- online search */
function online(q, on) {
  const out = h('div.gap');
  const D = S.boot.databases;
  const sel = new Set(keep.get('dbs', ['mp', 'cod', 'jarvis', 'oqmd']));
  const inp = h('input', {
    value: q || '',
    placeholder: 'SrSn2As2, or elements: Sr Sn As',
    'aria-label': 'Formula or elements',
  });
  let cap = 60;
  const run = () => {
    if (inp.value.trim())
      into(
        out,
        async () => {
          const r = await api('search', { text: inp.value, databases: [...sel], max_atoms: cap });
          return h(
            'div.gap',
            r.results.map(d =>
              h(
                'section',
                h(
                  'div.row.between',
                  h('h3', d.name),
                  h(
                    'span.muted.small',
                    d.error ? '' : `${d.items.length} shown${d.total ? ` of ${d.total}` : ''}`,
                  ),
                ),
                d.error
                  ? h('p.muted.small', d.error)
                  : !d.items.length
                    ? h('p.muted.small', 'No entry.')
                    : table(
                        ['Formula', 'Atoms', 'Computed gap', 'Entry', ''],
                        d.items.map(x => [
                          chem(x.formula),
                          x.natoms,
                          x.gap_calc != null ? fmt(x.gap_calc, 3) + ' eV' : '',
                          x.link
                            ? h('a', { href: x.link, target: '_blank', rel: 'noopener' }, x.id.split(':')[1])
                            : x.id.split(':')[1],
                          x.problem
                            ? h('span.muted.small', x.problem)
                            : h(
                                'button.sm',
                                {
                                  onclick: guard(async () => {
                                    const s = await api('save_material', {
                                      name: x.formula,
                                      structure: { cell: x.cell, atoms: x.atoms },
                                      note: `${x.source} entry ${x.id.split(':')[1]}`,
                                      link: x.link,
                                    });
                                    await refresh();
                                    dlg.close();
                                    on ? on(s) : go('material/' + s.id);
                                  }),
                                },
                                'Use',
                              ),
                        ]),
                      ),
              ),
            ),
            h('details', h('summary.muted.small', 'Question sent'), h('code', r.filter)),
          );
        },
        'Asking the databases…',
      );
  };
  inp.addEventListener('keydown', e => {
    if (e.key === 'Enter') run();
  });
  const dlg = dialog(
    'Search online databases',
    h(
      'div.gap',
      h(
        'p.muted',
        'One question goes to all databases you tick, through the shared OPTIMADE interface. Only what you type here is sent.',
      ),
      h('div.row', h('div', { style: { flex: 1 } }, inp), h('button.primary', { onclick: run }, 'Search')),
      h(
        'div.chips',
        D.map(d => {
          const b = h(
            'button.chip',
            {
              type: 'button',
              title: `${d.note} (${d.kind} structures)`,
              'aria-pressed': String(sel.has(d.id)),
              onclick: () => {
                sel.has(d.id) ? sel.delete(d.id) : sel.add(d.id);
                b.setAttribute('aria-pressed', String(sel.has(d.id)));
                keep.set('dbs', [...sel]);
              },
            },
            d.name,
          );
          return b;
        }),
      ),
      h(
        'details.more',
        h('summary', 'About these databases'),
        h(
          'div.body',
          table(
            ['Database', 'Structures', 'Good for'],
            D.map(d => [d.name, d.kind, d.note]),
          ),
        ),
      ),
      check('Only structures with at most 60 atoms', true, v => (cap = v ? 60 : 0)),
      out,
    ),
    true,
  );
  if (q) run();
}
const refresh = async () => {
  const b = await api('boot');
  S.boot = b;
};
/* the button that fetches a pseudopotential set; then() runs once it is there */
const getPseudos = then => {
  const b = h(
    'button.sm',
    {
      onclick: guard(async () => {
        b.disabled = true;
        b.textContent = 'Downloading, about a minute…';
        try {
          const { files } = await api('get_pseudos', {});
          await refresh();
          toast(`${files} pseudopotential files are ready`);
        } finally {
          b.disabled = false;
          b.textContent = label;
        }
        then();
      }),
    },
    `Get the PseudoDojo set (${S.boot.pseudo_set.MB} MB)`,
  );
  const label = b.textContent;
  return b;
};
/* ---- a compound of which only the formula is known */
function fromFormula(formula, leave, use) {
  const out = h('div');
  const inp = h('input', {
    type: 'search',
    value: formula || '',
    placeholder: 'SrSn2As2',
    'aria-label': 'Formula',
    onkeydown: e => e.key === 'Enter' && find(),
  });
  const find = () =>
    into(out, async () => found(await api('propose', { formula: inp.value })), 'Comparing structure types…');
  const found = d => {
    const L = d.candidates;
    const on = new Set(L.filter(c => !c.skip).slice(0, 4));
    const start = h('button.primary', {
      onclick: guard(async () => {
        const r = await api('launch_proposals', { formula: d.formula, candidates: [...on].map(plain) });
        leave();
        go('sheet/' + encodeURIComponent(r.group));
      }),
    });
    const plain = c => ({ name: c.label, structure: c.structure });
    const keep = h(
      'button',
      {
        onclick: guard(async () => {
          let s;
          for (const c of on)
            s = await api('save_material', {
              ...plain(c),
              note: `Guessed structure: the type of ${c.name}, not relaxed.`,
            });
          await refresh();
          leave();
          on.size === 1 ? use(s) : go('materials?f=user');
        }),
      },
      'Add without computing',
    );
    const say = () => {
      const t = [...on].reduce((s, c) => s + c.seconds, 0);
      start.textContent = on.size > 1 ? `Relax these ${on.size} and compare energies` : 'Relax this one';
      start.disabled = keep.disabled = !on.size;
      clear(time, on.size > 0 && `About ${dur(t)} on ${CORES(S.boot.cores)}`);
    };
    const time = h('span.muted.small');
    say();
    return h(
      'div.gap',
      d.known.length > 0 &&
        h(
          'p',
          'Already here: ',
          d.known.map((r, i) => [
            i > 0 && ', ',
            h(
              'a',
              { href: '#/material/' + r.id, onclick: leave },
              `${r.name}${r.proto_name ? ` (${r.proto_name})` : ''}`,
            ),
          ]),
          '.',
        ),
      L.length
        ? [
            h(
              'p.muted',
              `Compounds with the same ratio of elements crystallise like this. Studio put the atoms of `,
              chem(d.formula),
              ' in their places. The most similar come first.',
            ),
            h(
              'div.mats',
              L.map((c, i) => {
                const b = h(
                  'button.mat',
                  {
                    type: 'button',
                    disabled: !!c.skip,
                    title: c.skip || c.name,
                    'aria-pressed': String(on.has(c)),
                    onclick: () => {
                      if (!on.delete(c)) on.add(c);
                      b.setAttribute('aria-pressed', String(on.has(c)));
                      say();
                    },
                  },
                  h('div.shot', crystal(`guess:${d.formula}:${i}`, `${d.formula} like ${c.like}`, c.picture)),
                  h(
                    'b',
                    c.label.replace(`${d.formula}, `, '').replace(/^./, k => k.toUpperCase()),
                  ),
                  h('small', `${spaceGroup(c.sg_symbol)}, ${ATOMS(c.natoms)}`),
                );
                return b;
              }),
            ),
            h('div.row', start, keep, time),
          ]
        : h(
            'div.empty',
            h('p', 'No structure type on the shelf has this ratio of elements.'),
            h('p.muted', 'Search the online databases, or paste a structure file.'),
          ),
      h(
        'div.stack',
        more('A measured structure is better', 'search the databases first', () =>
          h(
            'div.gap',
            h(
              'p',
              'If the compound has been made, its structure is probably in the Crystallography Open Database. Computed databases hold many compounds that nobody has made yet.',
            ),
            h(
              'button',
              {
                onclick: () => {
                  leave();
                  online(d.formula, use);
                },
              },
              'Search for ',
              chem(d.formula),
            ),
          ),
        ),
        L.length > 0 &&
          more('How far to trust a guess', 'what is known and what is not', () =>
            h(
              'div.gap',
              h(
                'p',
                'Each element replaces the one it resembles most in size, electronegativity and place in the periodic table. The cell is scaled to the room the atoms need. In a test on 304 known compounds, each hidden in turn, the true structure type was the first proposal for 84 % and among the first three for 96 %.',
              ),
              h(
                'p',
                'The energies then rank the types that were tried. They cannot tell you that a type nobody tried is lower still, nor that the compound can be made: it may fall apart into other compounds.',
              ),
              h('p', 'Differences below about 20 meV per atom are too small for DFT to decide.'),
            ),
          ),
      ),
    );
  };
  if (formula) find();
  return h(
    'div.gap',
    h(
      'div.row',
      h('div', { style: { flex: 1 } }, inp),
      h('button.primary', { onclick: find }, 'Propose structures'),
    ),
    out,
  );
}
/* ---- add by hand */
/* on(record) says what happens with the new material; without it its page opens */
function addDialog(formula, on = m => go('material/' + m.id)) {
  const out = h('div');
  const nm = h('input', { placeholder: 'Name' });
  const ta = h('textarea', {
    rows: 11,
    spellcheck: 'false',
    placeholder:
      'Paste a structure file here: CIF, POSCAR, XYZ, Quantum ESPRESSO or ABINIT input, …\n\nOr drop a file onto this box.',
  });
  let ready = null;
  const test = later(() => {
    ready = null;
    if (!ta.value.trim()) return clear(out);
    into(
      out,
      async () => {
        const r = await api('structure', { text: ta.value });
        ready = r;
        if (!nm.value) nm.value = r.info.formula;
        return h('div.grid.g2', viewer(r.view, { height: 270 }).el, facts(r));
      },
      'Reading…',
    );
  }, 400);
  ta.addEventListener('input', test);
  const readFile = async f => {
    ta.value = await f.text();
    if (!nm.value) nm.value = f.name.replace(/\.\w+$/, '');
    test();
  };
  ta.addEventListener('dragover', e => e.preventDefault());
  ta.addEventListener('drop', e => {
    e.preventDefault();
    if (e.dataTransfer.files[0]) readFile(e.dataTransfer.files[0]);
  });
  const sg = { num: 227, a: 5.431, b: null, c: null, al: 90, be: 90, ga: 90, rows: 'Si 0.125 0.125 0.125' };
  const byGroup = h(
    'div.gap',
    h(
      'p.muted.small',
      'Give the space group, the cell and only the symmetry-distinct atoms. Studio makes the rest. An empty b or c is taken to be as long as a. Groups with two origin choices use choice 2 (centre of symmetry at the origin).',
    ),
    h(
      'div.fields',
      numField('Space group number', sg.num, v => (sg.num = v), { min: 1, max: 230 }),
      ...[
        ['a', 'a (Å)'],
        ['b', 'b (Å)'],
        ['c', 'c (Å)'],
        ['al', 'α (°)'],
        ['be', 'β (°)'],
        ['ga', 'γ (°)'],
      ].map(([k, t]) => numField(t, sg[k], v => (sg[k] = v))),
    ),
    field(
      'Atoms: element x y z, one per line',
      h('textarea', { rows: 4, value: sg.rows, oninput: e => (sg.rows = e.target.value) }),
    ),
    h(
      'button',
      {
        onclick: () =>
          into(out, async () => {
            const r = await api('structure', {
              structure: {
                spacegroup: sg.num,
                cellpar: [sg.a, sg.b || sg.a, sg.c || sg.a, sg.al, sg.be, sg.ga],
                sites: sg.rows
                  .trim()
                  .split('\n')
                  .map(l => {
                    const p = l.trim().split(/\s+/);
                    return [p[0], +p[1], +p[2], +p[3]];
                  }),
              },
            });
            ready = r;
            if (!nm.value) nm.value = r.info.formula;
            return h('div.grid.g2', viewer(r.view, { height: 270 }).el, facts(r));
          }),
      },
      'Build',
    ),
  );
  const tab = h(
    'div',
    ta,
    h(
      'div.row',
      { style: { marginTop: '8px' } },
      h(
        'label.btn.sm',
        'Choose a file',
        h('input', {
          type: 'file',
          style: { display: 'none' },
          onchange: e => e.target.files[0] && readFile(e.target.files[0]),
        }),
      ),
    ),
  );
  const own = h(
    'div.gap',
    { hidden: true },
    out,
    h(
      'div.row',
      h('div', { style: { flex: '0 1 280px' } }, nm),
      h(
        'button.primary',
        {
          onclick: guard(async () => {
            if (!ready) throw new Error('First paste or build a structure that can be read.');
            const s = await api('save_material', {
              name: nm.value || ready.info.formula,
              structure: ready.structure,
            });
            await refresh();
            d.close();
            on(s);
          }),
        },
        'Add to my materials',
      ),
    ),
  );
  const byFormula = fromFormula(formula, () => d.close(), on);
  const body = h('div', byFormula);
  const d = dialog(
    'Add a material',
    h(
      'div.gap',
      seg(
        [
          ['f', 'From its formula'],
          ['p', 'Paste or open a file'],
          ['g', 'From a space group'],
          ['o', 'Search online'],
        ],
        'f',
        v => {
          if (v === 'o') {
            d.close();
            return online('', on);
          }
          own.hidden = v === 'f';
          clear(body, { f: byFormula, p: tab, g: byGroup }[v]);
        },
        'Way to add',
      ),
      body,
      own,
    ),
    true,
  );
}
/* ---- one material */
const KIND = {
  molecule: 'Single molecule in a box',
  molecular: 'Molecular crystal: separate molecules held by weak forces',
  layered: 'Layered crystal: sheets held by weak forces',
  porous: 'Open framework',
  solid: 'Three-dimensional solid',
};
/* the facts that identify a crystal, then the finer ones */
function facts(r, known = [], repair = null) {
  const i = r.info;
  const c = i.cellpar || [];
  return h(
    'div.gap',
    kv([
      ['Formula', chem(i.formula)],
      ['Space group', i.spacegroup ? [spaceGroup(i.sg_symbol), ' (', i.spacegroup, ')'] : null],
      [
        'Cell',
        c.length &&
          `${c
            .slice(0, 3)
            .map(v => fmt(v, 5))
            .join(' × ')} Å`,
      ],
      ...known,
    ]),
    nearlySymmetric(i, repair),
    i.warnings.map(w => h('div.msg.warn', ang(w))),
  );
}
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
    let st = [0, 0, 0];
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
