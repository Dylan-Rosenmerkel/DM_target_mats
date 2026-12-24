/* Several runs over each other: the same curve of each, what differs in their settings, and their numbers side by side. */
'use strict';
const MOST = 8; // as many as there are colours

/* choose the runs; first: a run that is already chosen, whose kind is offered first */
function pickRuns(first) {
  const done = allRuns().filter(j => j.status === 'done');
  const chosen = new Set(first ? [first.id] : []);
  const use = h('button.primary', {
    onclick: () => {
      box.close();
      go('compare/' + [...chosen].map(encodeURIComponent).join('/'));
    },
  });
  const say = () => {
    use.disabled = chosen.size < 2;
    use.textContent = chosen.size < 2 ? 'Choose at least two' : `Compare these ${chosen.size}`;
  };
  const row = j =>
    h(
      'label.c.timed',
      h('input', {
        type: 'checkbox',
        checked: chosen.has(j.id),
        onchange: e => {
          if (e.target.checked && chosen.size >= MOST) {
            e.target.checked = false;
            toast(`At most ${MOST} runs fit into one chart.`);
          } else if (e.target.checked) chosen.add(j.id);
          else chosen.delete(j.id);
          say();
        },
      }),
      h(
        'span',
        h('b', formulas(j.name)),
        h('span.hint', [xcName(j), program(j), ang(j.headline || '')].filter(Boolean).join(', ')),
      ),
      h('span.time', ago(j.created)),
    );
  const alike = first ? done.filter(j => j.goal === first.goal) : done;
  const others = done.filter(j => !alike.includes(j));
  say();
  const box = dialog(
    'Compare runs',
    h(
      'div.gap',
      h('div', use),
      alike.map(row),
      h(
        'div.stack',
        others.length > 0 &&
          more('Other kinds of run', 'only what they share can be compared', () =>
            h('div.gap', others.map(row)),
          ),
      ),
    ),
  );
}

/* the corners of a path without its lengths: two crystals of the same lattice type agree in these */
const corners = b => b.ticks.map(t => TICK[t[1]] || t[1]).join(' ');
/* stretch the path of `b` piece by piece so that its corners fall on those of `to` */
function alongPath(b, to) {
  const [from, onto] = [b.ticks, to.ticks].map(L => L.map(t => t[0]));
  return b.x.map(x => {
    const i = Math.max(
      0,
      from.findIndex((a, k) => x >= a - 1e-9 && x <= from[k + 1] + 1e-9 && from[k + 1] > a),
    );
    const t = (x - from[i]) / (from[i + 1] - from[i]);
    return onto[i] + t * (onto[i + 1] - onto[i]);
  });
}

/* one entry per kind of curve. get(run) -> null, or [{name, x, y | ys}]; path: the k-points that go with it */
const bandsOf = d => d.results.bands_soc || d.results.bands;
const CURVES = [
  {
    name: 'Bands',
    y: 'Energy (eV)',
    path: d => {
      const b = bandsOf(d);
      const base = d.results.bands || b;
      return b && { x: b.x || base.x, ticks: b.ticks || base.ticks };
    },
    get: d => {
      const { ref } = bandWindow(d.results);
      return bandsOf(d).e.map((e, s, all) => ({
        name: all.length > 1 ? ['spin up', 'spin down'][s] : '',
        ys: e[0].map((_, n) => e.map(k => k[n] - ref)),
      }));
    },
    lim: [-8, 8],
    note: 'Zero is the top of the filled bands of each run, or its Fermi level.',
  },
  {
    name: 'Density of states',
    x: { label: 'Energy (eV)', lim: [-14, 10] },
    y: 'States per eV and cell',
    get: d =>
      d.results.dos && [
        {
          name: '',
          x: d.results.dos.e,
          y: d.results.dos.total[0].map((_, i) => d.results.dos.total.reduce((a, s) => a + s[i], 0)),
        },
      ],
    note: 'Zero is the top of the filled bands of each run, or its Fermi level.',
  },
  ...[
    ['Loss function', 'Im(−1/ε)', 'elf', 40],
    ['Absorption', 'Imaginary part of ε', 'eps2', 12],
  ].map(([name, y, key, end]) => ({
    name,
    x: { label: 'Photon energy (eV)', lim: [0, end] },
    y,
    get: d => {
      const O = d.extra.optics;
      return (
        O &&
        Object.entries(O.dirs).map(([a, D], i, all) => ({
          name: all.length > 1 ? `along ${a}` : '',
          x: O.w,
          y: D[key],
          dash: ['', '5 3', '2 3'][i],
        }))
      );
    },
  })),
  {
    name: 'Vibrations',
    y: 'Energy (meV)',
    path: d => d.extra.phonons && { x: d.extra.phonons.x, ticks: d.extra.phonons.ticks },
    get: d => {
      const f = d.extra.phonons.freq_meV;
      return [{ name: '', ys: f[0].map((_, n) => f.map(k => k[n])) }];
    },
  },
  {
    name: 'Density of vibrations',
    x: { label: 'Energy (meV)' },
    y: 'Modes per meV and cell',
    get: d => d.extra.phonons && [{ name: '', x: d.extra.phonons.dos.e_meV, y: d.extra.phonons.dos.dos }],
  },
  {
    name: 'Eliashberg function',
    x: { label: 'Energy of the vibration (meV)' },
    y: 'α²F',
    get: d => d.extra.coupling && [{ name: '', x: d.extra.coupling.curve.w, y: d.extra.coupling.curve.a2f }],
  },
];

/* {name, draw} for a kind of curve that at least two of the runs have, else null */
function overlay(curve, runs, label) {
  const own = runs.map(d => (curve.path ? curve.path(d) : null));
  const has = runs.filter((d, i) => (curve.path ? own[i] : curve.get(d)));
  if (has.length < 2) return null;
  const first = own.find(Boolean);
  const other = curve.path ? has.filter(d => corners(own[runs.indexOf(d)]) !== corners(first)) : [];
  const shown = has.filter(d => !other.includes(d));
  if (shown.length < 2) return null;
  const draw = () => {
    const series = shown.flatMap(d => {
      const i = runs.indexOf(d);
      return curve.get(d).map((s, k) => ({
        ...s,
        ...(first && { x: alongPath(own[i], first), dash: k ? '5 3' : null }),
        name: [label(d), s.name].filter(Boolean).join(', '),
        slot: i,
        width: 1.7,
      }));
    });
    return h(
      'div',
      chart({
        series,
        legend: true,
        x: first
          ? {
              label: 'Path through the Brillouin zone',
              ticks: joined(first.ticks),
              lim: [first.x[0], first.x[first.x.length - 1]],
            }
          : curve.x,
        y: { label: curve.y, lim: curve.lim, zero: !first },
        read:
          { 'Loss function': READ_OPTICS.elf, Absorption: READ_OPTICS.eps, Vibrations: READ_VIBRATIONS }[
            curve.name
          ] || (first ? READ_BANDS : 'The same quantity from each run, one colour for each.'),
        file: 'compare',
        height: 400,
        ...(first && { tipx: () => '' }),
      }),
      h(
        'p.muted.small',
        [
          curve.note,
          first &&
            shown.some(d => d.job.formula !== shown[0].job.formula) &&
            'The paths are stretched so that their corners meet.',
          other.length > 0 &&
            `Not shown, because the path through the Brillouin zone is another one: ${other.map(label).join(', ')}.`,
        ]
          .filter(Boolean)
          .join(' '),
      ),
    );
  };
  return { name: curve.name, draw };
}

/* the settings that differ, and what that means for the comparison */
function differences(runs) {
  const settings = d => {
    const { job } = d;
    const p = job.params;
    const yes = v => (v ? 'yes' : 'no');
    return {
      Material: job.formula,
      Functional: xcName(p),
      Program: program(job),
      'Cutoff (eV)': p.ecut,
      'k-points': p.kpts && p.kpts.join(' × '),
      'Smearing (eV)': p.smearing,
      'Spin-orbit coupling': yes(p.soc),
      Magnetic: yes(p.spin),
      'Hubbard U (eV)':
        Object.entries(p.U || {})
          .map(([e, u]) => `${e} ${u}`)
          .join(', ') || 'none',
    };
  };
  const all = runs.map(settings);
  const keys = Object.keys(all[0]).filter(k => new Set(all.map(s => String(s[k] ?? '–'))).size > 1);
  /* the grid follows the size of the cell: with other materials it is no difference in method */
  const method = keys.filter(k => k !== 'Material' && !(k === 'k-points' && keys.includes('Material')));
  const names = method.map(k =>
    k.replace(/ \(.*/, '').replace(/^(?!Hubbard)[A-Z](?=[a-z])/, c => c.toLowerCase()),
  );
  const listed = names.join(', ').replace(/, ([^,]*)$/, ' and $1');
  const text = keys.includes('Material')
    ? method.length
      ? `Different materials, and also another ${listed}. A difference can come from either.`
      : 'Different materials, the same method.'
    : !method.length
      ? 'The same material with the same settings.'
      : method.length === 1
        ? `Only the ${listed} ${listed === 'k-points' ? 'differ' : 'differs'}.`
        : `The ${listed} differ. A change in the result has more than one possible cause.`;
  return {
    keys,
    all,
    text,
    clean: method.length === 0 || (method.length === 1 && !keys.includes('Material')),
  };
}

page('compare', async (box, r) => {
  const ids = r.args.slice(0, MOST);
  const again = h(
    'button',
    { onclick: () => pickRuns(allRuns().find(j => j.id === ids[0])) },
    'Choose other runs',
  );
  if (ids.length < 2) {
    add(box, [head('Compare runs', 'Lay the results of several runs over each other.', again)]);
    return;
  }
  const runs = await Promise.all(ids.map(id => api('job?id=' + encodeURIComponent(id))));
  const D = differences(runs);
  /* the shortest name that tells the runs apart */
  const unique = f => new Set(runs.map(f)).size === runs.length;
  const short = [
    d => d.job.formula,
    d => xcName(d.job.params),
    d => program(d.job),
    d => d.job.step_label || d.job.name,
  ];
  const pick = short.find(unique) || (d => `${d.job.name} (${runs.indexOf(d) + 1})`);
  const label = d => pick(d);
  const same = runs.every(d => d.job.formula === runs[0].job.formula);
  const L = CURVES.map(c => overlay(c, runs, label)).filter(Boolean);
  const picture = h('div');
  const draw = name => clear(picture, L.find(c => c.name === name).draw());
  if (L.length) draw(L[0].name);

  /* numbers: every section that at least two runs have */
  const by = new Map();
  for (const d of runs)
    for (const s of d.sections || []) {
      if (!s.items.length || (s.id === 'energy' && D.keys.includes('Material'))) continue; // no common zero
      if (!by.has(s.title)) by.set(s.title, []);
      const p = d.job.params;
      const how = [xcName(p), p.ecut && `${p.ecut} eV`, p.kpts && `${p.kpts.join('×')} k`]
        .filter(Boolean)
        .join(', ');
      by.get(s.title).push({ ...s, job: d.job.id, step: label(d), by: how });
    }
  const shared = [...by].filter(([, S_]) => S_.length > 1);
  add(box, [
    head(
      same ? ['Compare runs of ', chem(runs[0].job.formula)] : 'Compare runs',
      runs.map(label).join(' · '),
      again,
    ),
    h(
      'div.card.gap.lead',
      h('div', tag(D.clean ? 'ok long' : 'warn long', D.text)),
      L.length > 1 &&
        seg(
          L.map(c => c.name),
          L[0].name,
          draw,
          'Curve',
        ),
      L.length ? picture : h('p.muted', 'These runs share no curve. Their numbers are below.'),
    ),
    h(
      'div.card.stack',
      shared.map(([title, S_]) =>
        more(title, gist(S_), () => compared(S_), !L.length && title === shared[0][0]),
      ),
      D.keys.length > 0 &&
        more('Settings that differ', D.keys.map(k => k.replace(/ \(.*/, '')).join(', '), () =>
          table(
            ['Run', ...D.keys],
            runs.map((d, i) => [link('#/run/' + d.job.id, label(d)), ...D.keys.map(k => D.all[i][k] ?? '–')]),
          ),
        ),
    ),
  ]);
});
