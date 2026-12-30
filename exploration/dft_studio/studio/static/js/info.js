/* Reference and utility pages: methods, toolbox, settings. */
import { api, later, loadLibxc } from './api.js';
import { bandChart, READ_BANDS } from './bands.js';
import { bandBending, carrierBox } from './semiconductors.js';
import { chart } from './charts.js';
import { clusterCard } from './clusters.js';
import { folderButtons, guard, into, toast } from './dialogs.js';
import { add, clear, h } from './dom.js';
import { pairBox } from './excitons.js';
import { check, field, numField, select } from './fields.js';
import { functionalFacts, functionalList } from './functionals.js';
import { upload } from './open.js';
import { getPseudos, refresh } from './picker.js';
import { head, items, link, more, table } from './pieces.js';
import { dopedBox, VMAX } from './plasmons.js';
import { page, show } from './route.js';
import { fn, S } from './state.js';
import { ang, chem, fmt } from './text.js';
import { notifies, setNotify } from './watch.js';

/* ---- methods */
page('methods', async (box, r) => {
  const F = S.boot.functionals;
  const detail = h('div.card', functionalFacts(fn(r.args[0] || 'PBE')));
  const list = functionalList(F, null, null, f => {
    clear(detail, functionalFacts(f));
    detail.scrollIntoView({ block: 'nearest', behavior: 'smooth' });
  });
  const acc = Object.entries(S.boot.accuracy);
  const cols = ['PBE', 'r2SCAN', 'TB09', 'HSE06'];
  const tested = Object.values(S.boot.tests).flatMap(t => Object.values(t));
  add(box, [
    head(
      'Methods',
      `${F.length} functionals ready to use, and ${S.boot.libxc_usable} parts from the libxc library to combine yourself. What each is for, what it is bad at, and how it was tested.`,
    ),
    h('div.grid.side', h('div.card', list), h('div.stick', detail)),
    h(
      'div.card.stack',
      { style: { marginTop: '16px' } },
      more('Gaps measured against experiment', 'calculated in this project with spin-orbit coupling', () =>
        h(
          'div.gap',
          table(
            ['Crystal', 'Measured (eV)', ...cols],
            acc
              .filter(([k]) => !k.includes('_'))
              .map(([k, a]) => [chem(k), a.expt, ...cols.map(c => (a[c] == null ? '–' : a[c]))]),
            { num: [1, 2, 3, 4, 5], d: 3 },
          ),
          h('p.muted.small', 'A negative number means the bands overlap: the functional predicts a metal.'),
        ),
      ),
      more('Programs', 'strengths and weaknesses', () =>
        h(
          'div.grid.g2',
          S.boot.engines.map(e => {
            const s = S.boot.status[e.id] || {};
            return h(
              'div',
              h(
                'div.row',
                h('h3', e.name),
                s.ok
                  ? h('span.tag.ok', s.version ? 'Installed, ' + s.version : 'Installed')
                  : h('span.tag', e.runs ? 'Not found' : 'Input files only'),
              ),
              h('p.small', ang(e.short)),
              h(
                'ul.small',
                e.best.map(t => h('li', t)),
              ),
              h('p.small.muted', 'Watch out: ', e.weak.join('. '), '.'),
              h(
                'p.small',
                e.license,
                '. ',
                e.site && h('a', { href: e.site, target: '_blank', rel: 'noopener' }, 'Website'),
              ),
            );
          }),
        ),
      ),
      more(
        'Test runs',
        `${tested.filter(t => t.ok).length} of ${tested.length} combinations of functional and program finish`,
        () => testTable(),
      ),
      more('All libxc functionals', 'search the full library', async () => {
        await loadLibxc();
        return libxcTable();
      }),
    ),
  ]);
});
function testTable() {
  const T = S.boot.tests;
  const E = ['gpaw', 'qe', 'builtin', 'abinit'];
  const cell = t =>
    !t
      ? h('span.muted', '–')
      : t.ok
        ? t.gap != null
          ? fmt(t.gap, 3)
          : h('span.tag.ok', 'runs')
        : h('span.tag.bad', { title: t.error || '' }, 'fails');
  return h(
    'div.gap',
    h(
      'p.small',
      'Each functional was run on silicon with a small grid. The number is the gap in eV on that grid, not a converged result: it shows that program and functional work together and agree. The built-in engine gives the smallest gap in the whole zone instead, which lies 0.1 to 0.2 eV below the one on this grid. A dash: not run here, because the program does not know the functional or was built without the library it needs.',
    ),
    table(
      ['Functional', 'GPAW', 'Quantum ESPRESSO', 'Built-in', 'ABINIT'],
      S.boot.functionals.filter(f => T[f.id]).map(f => [f.name, ...E.map(e => cell(T[f.id][e]))]),
      { num: [1, 2, 3, 4], scroll: true },
    ),
  );
}
function libxcTable() {
  const out = h('div');
  const draw = q => {
    const w = q.toLowerCase().split(/\s+/).filter(Boolean);
    const L = S.libxc.filter(x =>
      w.every(t => `${x.id} ${x.name || ''} ${x.kind || ''} ${x.family || ''}`.toLowerCase().includes(t)),
    );
    clear(
      out,
      h('p.muted.small', `${L.length} functionals`),
      table(
        ['Name in libxc', 'Description', 'In Studio'],
        L.slice(0, 120).map(x => [
          h('span.mono', x.id),
          x.name || '',
          x.usable
            ? `yes${x.only ? ', in the built-in engine' : ''}; silicon gap ${fmt(x.si_gap, 3)} eV`
            : `no: ${x.why}`,
        ]),
        { scroll: true },
      ),
      L.length > 120 && h('p.muted.small', 'First 120 shown. Search to narrow down.'),
    );
  };
  draw('');
  return h(
    'div.gap',
    h('input', {
      type: 'search',
      placeholder: 'For example: SCAN, van der Waals, B97',
      'aria-label': 'Search libxc',
      oninput: later(e => draw(e.target.value), 150),
    }),
    out,
  );
}

/* ---- toolbox */
page('toolbox', (box, r) => {
  const at = r.args[0];
  add(box, [
    head('Toolbox', 'Quick answers that need no DFT run.'),
    h(
      'div.card.stack',
      more('Convert units', 'energy, wavelength, momentum, dark-matter mass', unitsBox, at === 'units'),
      more(
        'Carriers and Fermi level',
        'how doping and temperature set the number of electrons and holes',
        () => carrierBox(),
        at === 'carriers',
      ),
      more(
        'Band diagram of a junction',
        'bending and depletion width',
        () => bandBending(),
        at === 'junction',
      ),
      more(
        'Bands without DFT',
        'empirical pseudopotentials for 14 semiconductors',
        modelBands,
        at === 'model',
      ),
      more('Solar-cell limit', 'best possible efficiency for a gap', solarBox, at === 'solar'),
      more(
        'Excitons and dopants',
        'binding energy and size from masses and screening, crystal or single layer',
        pairBox,
        at === 'hydrogen',
      ),
      more(
        'Plasmon of a doped semiconductor',
        'energy, width and reach for dark matter from the number of carriers',
        dopedBox,
        at === 'plasmon',
      ),
    ),
  ]);
});
/* every quantity is tied to one energy in eV, or one momentum in keV/c */
const HC = 1239.841984;
const ENERGY = [
  ['Energy (eV)', E => E, x => x],
  ['Energy (meV)', E => 1000 * E, x => x / 1000],
  ['Wavelength of light (nm)', E => HC / E, x => HC / x],
  ['Wavenumber (1/cm)', E => (1e7 * E) / HC, x => (x * HC) / 1e7],
  ['Frequency (THz)', E => E / 0.004135667696, x => x * 0.004135667696],
  ['Temperature (K)', E => E / 8.617333262e-5, x => x * 8.617333262e-5],
  ['Hartree', E => E / 27.211386246, x => x * 27.211386246],
  ['kJ/mol', E => E * 96.48533212, x => x / 96.48533212],
];
const MOMENTUM = [
  ['Momentum (keV/c)', p => p, x => x],
  ['Wave vector (1/Å)', p => p / 1.973269804, x => x * 1.973269804],
  ['Wave vector (1/bohr)', p => p / 3.728938, x => x * 3.728938],
  ['Wavelength 2π/q (Å)', p => (2 * Math.PI * 1.973269804) / p, x => (2 * Math.PI * 1.973269804) / x],
  [
    'Electron kinetic energy (eV)',
    p => (1e6 * p * p) / (2 * 510998.95),
    x => Math.sqrt(2 * 510998.95 * x) / 1e3,
  ],
];
function linked(rows, start) {
  const inputs = [];
  const set = (value, except) =>
    rows.forEach((r, i) => {
      if (i !== except) inputs[i].value = +r[1](value).toPrecision(6);
    });
  const f = rows.map((r, i) => {
    const n = numField(r[0], '', v => v > 0 && set(r[2](v), i));
    inputs.push(n.input);
    return n;
  });
  set(start, -1);
  return h('div.fields', f);
}
function unitsBox() {
  const mass = [
    ['Dark-matter mass (keV)', m => m, x => x],
    ['Largest energy it can give (eV)', m => (1e3 * m * VMAX ** 2) / 2, x => (2 * x) / VMAX ** 2 / 1e3],
    ['Largest momentum transfer (keV/c)', m => 2 * m * VMAX, x => x / (2 * VMAX)],
  ];
  return h(
    'div.gap',
    h('h3', 'Energy'),
    linked(ENERGY, 1),
    h('h3', 'Momentum'),
    linked(MOMENTUM, 2),
    h('h3', 'Dark-matter kinematics'),
    linked(mass, 1000),
    h(
      'p.muted.small',
      'Fastest halo particle on Earth: 776 km/s (escape speed 544 plus Earth 232). To excite an electron across a gap, the largest energy must exceed the gap.',
    ),
  );
}
function modelBands() {
  const out = h('div');
  const draw = m =>
    into(out, async () => {
      const e = await api('tools/epm', { material: m });
      const P = e.points;
      const cond = Object.entries(P)
        .filter(([, v]) => Array.isArray(v))
        .map(([k, v]) => [k, v.find(x => x > 0.01)]);
      const low = cond.reduce((a, b) => (b[1] < a[1] ? b : a));
      const D = P.Delta_min;
      const indirect = D && D.E < low[1];
      return h(
        'div.gap',
        bandChart({
          x: e.x,
          ticks: e.ticks,
          e: [e.e],
          lim: [-13, 9],
          lines: [{ y: 0, dash: '3 4' }],
          read: READ_BANDS,
          file: `${m}-model-bands`,
        }),
        items([
          {
            label: 'Gap of the model',
            value: indirect ? D.E : low[1],
            unit: 'eV',
            note: indirect
              ? `from Γ to ${fmt(D.k_over_X, 2)} of the way to X`
              : `from Γ to ${low[0] === 'G' ? 'Γ (direct)' : low[0]}`,
          },
          { label: 'Lattice constant used', value: e.a, unit: 'A' },
        ]),
        h(
          'p.muted.small',
          'Local form factors of Cohen and Bergstresser, Phys. Rev. 141, 789 (1966), fitted to optical data, without spin-orbit coupling. Good for shapes; tenths of an eV off in places.',
        ),
      );
    });
  draw(S.boot.epm.includes('Si') ? 'Si' : S.boot.epm[0]);
  return h('div.gap', field('Crystal', select(S.boot.epm, 'Si', draw)), out);
}
function solarBox() {
  const out = h('div');
  const draw = later(
    g =>
      into(out, async () => {
        const s = await api('tools/solar', { gap: g });
        return h(
          'div.gap',
          chart({
            series: [{ x: s.gap, y: s.efficiency.map(v => 100 * v) }],
            x: { label: 'Gap (eV)' },
            y: { label: 'Efficiency limit (%)', zero: true },
            vlines: [{ x: g, label: `${fmt(g, 3)} eV` }],
            read: 'The best a solar cell of one material can do. With a small gap most of the energy of the light turns into heat, with a large one most of the light goes through. The best place is between.',
            file: 'solar-limit',
            height: 260,
          }),
          items([
            { label: 'Efficiency limit', value: 100 * s.here.efficiency, unit: '%' },
            { label: 'Open-circuit voltage', value: s.here.Voc, unit: 'V' },
            { label: 'Short-circuit current', value: s.here.Jsc_mA_cm2, unit: 'mA/cm²' },
          ]),
          h(
            'p.muted.small',
            'Shockley and Queisser, 1961: one junction, sunlight as a black body of 5778 K, only radiative losses.',
          ),
        );
      }),
    250,
  );
  draw(1.34);
  return h(
    'div.gap',
    h(
      'div.fields',
      numField('Gap (eV)', 1.34, v => v > 0.3 && v < 4 && draw(v), { step: 0.05 }),
    ),
    out,
  );
}
/* everything that was made here: where it is, a copy of all of it, and the way back */
const SIZE = n =>
  n >= 1e9 ? `${fmt(n / 1e9, 2)} GB` : n >= 1e6 ? `${Math.round(n / 1e6)} MB` : `${Math.ceil(n / 1e3)} kB`;
const MANY = (n, one, more_ = one + 's') => (n ? `${n} ${n === 1 ? one : more_}` : '');
function workCard() {
  const what = h('p', 'Counting…');
  const out = h('div');
  const count = async () => {
    const c = await api('contents');
    const parts = [
      MANY(c.runs, 'run'),
      MANY(c.rates, 'result of the Rate Lab', 'results of the Rate Lab'),
      MANY(c.materials, 'material of yours', 'materials of yours'),
      MANY(c.own, 'entry of your own', 'entries of your own'),
    ].filter(Boolean);
    clear(what, parts.length ? `${parts.join(', ')}: ${SIZE(c.bytes)}.` : 'Nothing yet.');
  };
  if (!S.snapshot) guard(count)();
  const bringBack = async file =>
    into(
      out,
      async () => {
        const session = await upload([{ file, name: file.name }], () => {});
        const r = await api('bring_back', { session });
        await refresh();
        S.jobs = (await api('jobs')).jobs;
        await count();
        const added = [
          MANY(r.runs, 'run'),
          MANY(r.rates, 'result of the Rate Lab', 'results of the Rate Lab'),
          MANY(r.materials, 'material'),
          MANY(r.own, 'entry of your own', 'entries of your own'),
          MANY(r.clusters, 'cluster'),
        ].filter(Boolean);
        return h(
          'div.msg',
          added.length ? `Added: ${added.join(', ')}. ` : 'Everything in this backup is already here. ',
          added.length > 0 && r.kept > 0 && 'What was already here has not been changed. ',
          r.runs > 0 && link('#/runs', 'Show the runs'),
        );
      },
      `Reading ${file.name}…`,
    );
  return h(
    'div.card.gap',
    h('h2', 'Your work'),
    what,
    h(
      'p.muted',
      'Every calculation is kept until you delete it, also when you close Studio or install a newer version. The folder is ',
      h('span.mono', S.boot.work),
      '.',
    ),
    !S.snapshot &&
      h(
        'div.row',
        h('a.btn', { href: '/api/backup', download: '' }, 'Back up everything'),
        h(
          'label.btn',
          'Bring back a backup',
          h('input', {
            type: 'file',
            accept: '.zip',
            style: { display: 'none' },
            onchange: e => {
              if (e.target.files[0]) bringBack(e.target.files[0]);
              e.target.value = '';
            },
          }),
        ),
        folderButtons(S.boot.work, {}),
      ),
    out,
    h(
      'div.stack',
      more('Where it is, and what a backup holds', 'also the way to another computer', () =>
        h(
          'div.gap',
          h(
            'p',
            'Every run has a folder of its own under "jobs". Deleted runs stay in "deleted" for 30 days.',
          ),
          h(
            'p',
            'A backup is one .zip file with all runs, results of the Rate Lab, materials and entries of your own, and your clusters. Wave functions and files above 100 MB are left out: no page needs them.',
          ),
          h(
            'p',
            'To move to another computer, back up here and bring the file back there. That only adds: what is already there stays as it is. A run that was going on arrives as a stopped one.',
          ),
          h(
            'p',
            'Bring back only files that you made. Calculations of your own are programs, and they would run with your rights.',
          ),
          S.boot.app &&
            /wsl/.test(S.boot.work) &&
            h(
              'div.msg.warn',
              'On Windows, removing the Linux system of DFT Studio removes your work with it. Back it up first.',
            ),
        ),
      ),
    ),
  );
}

/* ---- settings */
page('settings', box => {
  const c = { ...S.boot.settings };
  const out = h('div');
  const status = () =>
    clear(
      out,
      h(
        'div.trust',
        S.boot.engines.map(e => {
          const s = S.boot.status[e.id] || {};
          return h(
            'div',
            h(
              'span.tag.' + (s.ok ? 'ok' : s.export ? 'info' : 'warn'),
              s.ok ? 'Ready' : s.export ? 'Inputs only' : 'Not found',
            ),
            h(
              'div',
              h('b', e.name + (s.version ? ' ' + s.version : '')),
              h('div.small.muted', s.ok ? h('span.mono', s.where) : s.why),
            ),
          );
        }),
        h(
          'div',
          h(
            'span.tag.' + (S.boot.status._mpi.ok ? 'ok' : 'warn'),
            S.boot.status._mpi.ok ? 'Ready' : 'Not found',
          ),
          h(
            'div',
            h('b', 'MPI (several cores)'),
            h(
              'div.small.muted',
              S.boot.status._mpi.ok ? h('span.mono', S.boot.status._mpi.where) : S.boot.status._mpi.why,
            ),
          ),
        ),
      ),
    );
  status();
  const text = (k, label, hint) =>
    field(
      label,
      h('input', {
        value: c[k] || '',
        spellcheck: 'false',
        placeholder: 'found automatically',
        oninput: e => (c[k] = e.target.value.trim()),
      }),
      hint,
    );
  add(box, [
    head(
      'Settings',
      'Where the programs are and how much of this computer they may use.',
      h(
        'button.primary',
        {
          onclick: guard(async () => {
            const rest = { ...c };
            delete rest.clusters; // saved in their own window
            const r = await api('settings', rest);
            Object.assign(S.boot, { settings: r.settings, status: r.status, cores: r.cores });
            status();
            toast('Saved');
          }),
        },
        'Save and check',
      ),
    ),
    h(
      'div.grid.g2',
      h('div.card.gap', h('h2', 'Programs'), out),
      h(
        'div.card.gap',
        h('h2', 'This computer'),
        h(
          'div.fields',
          numField(
            'Cores per calculation',
            c.cores || null,
            v => (c.cores = v || 0),
            { min: 0, step: 1, placeholder: String(S.boot.cores_found) },
            `Empty: all ${S.boot.cores_found} of this computer`,
          ),
          numField(
            'Calculations at the same time',
            c.max_parallel_jobs,
            v => (c.max_parallel_jobs = v || 1),
            { min: 1, step: 1 },
          ),
        ),
        field(
          'Folders with pseudopotentials',
          h('textarea', {
            rows: 3,
            value: (c.pseudo_dirs || []).join('\n'),
            spellcheck: 'false',
            oninput: e =>
              (c.pseudo_dirs = e.target.value
                .split('\n')
                .map(x => x.trim())
                .filter(Boolean)),
          }),
          'One per line. UPF or psp8 files, for Quantum ESPRESSO and ABINIT. The set of this repository is always included.',
        ),
        S.boot.pseudo_set.complete
          ? h('p.small.muted', `PseudoDojo set: ${S.boot.pseudo_set.files} files, for 72 elements.`)
          : h(
              'div.row',
              getPseudos(show),
              h('span.small.muted', '72 elements, with and without spin-orbit coupling'),
            ),
        !S.snapshot &&
          'Notification' in window &&
          check('Tell me when a run ends, also while this page is in the background', notifies(), v =>
            guard(setNotify)(v).then(on => on || show()),
          ),
      ),
    ),
    h('div', { style: { marginTop: '16px' } }, workCard()),
    !S.snapshot && h('div', { style: { marginTop: '16px' } }, clusterCard()),
    h(
      'div.card.stack',
      { style: { marginTop: '16px' } },
      more('Set program paths by hand', 'only if they are not found', () =>
        h(
          'div.fields',
          text('python_gpaw', 'Python with GPAW'),
          text('qe_bin', 'Folder with pw.x'),
          text('abinit', 'abinit program'),
          text('mpirun', 'mpirun'),
        ),
      ),
      more('Online databases', 'Materials Project needs a free key', () =>
        h(
          'div',
          h(
            'p.small',
            'Studio searches databases that follow the OPTIMADE standard. Most need no account. For the Materials Project, put your key in an environment variable before you start Studio; Studio stores only the name of the variable, never the key.',
          ),
          text('mp_api_key_env', 'Name of the variable'),
          table(
            ['Database', 'Holds', ''],
            S.boot.databases.map(d => [d.name, d.kind || '', d.note || '']),
          ),
        ),
      ),
    ),
  ]);
});
