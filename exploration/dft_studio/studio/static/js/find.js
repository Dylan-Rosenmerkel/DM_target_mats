/* Quick find: one box for materials, calculations, runs, functionals, tools and the guide. Ctrl K, Cmd K or / opens it. */
import { nameOf_ } from './ask.js';
import { calcLink } from './calculations.js';
import { setTheme } from './colors.js';
import { clear, h, icon } from './dom.js';
import { ADD } from './entries.js';
import { GLOSSARY } from './glossary.js';
import { ARTICLES } from './guide.js';
import { ICON, PAGES } from './pages.js';
import { finder, kindOf } from './picker.js';
import { crystal, runPicture } from './picture.js';
import { go } from './route.js';
import { allRuns, goal, S } from './state.js';
import { ang, formulas, sentence, sentenceCase } from './text.js';

/* other words for each question */
const ALSO = {
  scf: 'gap, band gap, ground state, total energy',
  relax: 'relax, relaxation, relaxed, geometry, optimize',
  bands: 'bands, band structure, bandstructure, dispersion, effective mass, effective masses',
  dos: 'dos, density of states',
  converge: 'convergence, converge, cutoff test',
  eos: 'eos, equation of state, bulk modulus, lattice constant',
  optics: 'optics, optical, absorption, dielectric function, loss function, loss, refractive index, elf',
  phonons: 'phonons, phonon, vibrations',
  heat: 'heat, thermal expansion, expansion, heat capacity, entropy, free energy, gibbs energy, grueneisen, grüneisen, lattice constant at room temperature, quasi-harmonic, invar, negative thermal expansion',
  conduct:
    'heat conduction, thermal conductivity, lattice thermal conductivity, kappa, phonon lifetime, phonon lifetimes, linewidth, raman width, mean free path, anharmonic, three-phonon, phono3py, thermoelectric, heat sink',
  elastic: 'elastic, elastic constants, stiffness, sound speed',
  slab: 'surface, slab, work function, electron affinity',
  interface: 'interface, band offset, heterojunction',
  defect: 'doping, doped, dopant, defect, vacancy, donor, acceptor',
  barrier:
    'barrier, barriers, hop, hops, diffusion, migration, neb, nudged elastic band, activation energy, reaction, transition state, ion conductor, battery',
  dynamics:
    'molecular dynamics, md, dynamics, motion, melting, melt, liquid, temperature, diffusion, trajectory, debye-waller, b factor, simulation',
  dfpt: 'dfpt, born charges, infrared, dielectric constant',
  tc: 'tc, superconductivity, superconductor, superconducting, eliashberg, electron-phonon, coupling',
  tddft: 'tddft, bse, exciton, excitons, excitations, casida',
  plasmon:
    'plasmon, plasmons, eels, electron energy loss, collective, surface plasmon, mie, nanoparticle, localized plasmon, plasma oscillation',
  wannier: 'wannier, wannier functions, tight binding',
  dots: 'quantum dot, dots, nanocrystal, cluster, quantum confinement, size effect, dot film, superlattice, passivation, ligands, PbS, CdSe, flake',
  ribbon: 'ribbon, nanoribbon, zigzag, armchair, edge energy, edge magnetism, hydrogen edge, graphene ribbon',
  edges:
    'edge, edges, edge states, edgetronics, surface states, surface bands, ribbon, nanoribbon, zigzag, armchair, topological edge, helical, dirac cone, conductance, landauer, arpes',
  gw: 'gw, quasiparticle, quasiparticle gap',
  magnetic:
    'magnetic, magnetism, magnetic order, antiferromagnet, ferromagnet, spin waves, magnons, exchange, curie temperature, neel temperature',
  stability:
    'stability, stable, formation energy, heat of formation, enthalpy, convex hull, phase diagram, decomposition, polymorphs',
  facets:
    'surface energy, faces, facets, wulff, crystal shape, equilibrium shape, morphology, cleavage, nanoparticle, miller, slab, work function of faces',
  adsorb:
    'adsorption, adsorb, adsorbate, molecule on surface, atom on surface, binding, chemisorption, physisorption, catalysis, hydrogen evolution, sticking, coverage, desorption, dissociation, functionalize, hydrogenated graphene, tritium',
  stm: 'stm, scanning tunnelling microscope, scanning tunneling microscope, tersoff hamann, didv, dI/dV, sts, tunnel current, surface image, topography, afm',
  migdal: 'migdal, migdal effect, nuclear recoil, shake-off, nucleon',
  transport:
    'transport, conductivity, mobility, seebeck, thermoelectric, effective mass, masses, resistivity, hall, plasma frequency, power factor',
  berry:
    'berry curvature, berry phase, spin texture, spin splitting, rashba, dresselhaus, valley, valleytronics, hall effect, anomalous hall, spin hall, spintronics, circular dichroism',
  topology: 'topology, topological, topological insulator, z2, topological class',
};
const TOOLS = [
  ['units', 'Convert units', 'energy wavelength momentum mass hartree rydberg kelvin'],
  ['carriers', 'Carriers and Fermi level', 'doping concentration temperature electrons holes'],
  ['junction', 'Band diagram of a junction', 'pn bending depletion width built-in'],
  ['model', 'Bands without DFT', 'empirical pseudopotential'],
  ['solar', 'Solar-cell limit', 'shockley queisser efficiency'],
  ['plasmon', 'Plasmon of a doped semiconductor', 'plasma frequency carriers meV infrared lo phonon coupled'],
  [
    '../neutrons',
    'Neutron scattering',
    'spectrometer inelastic diffraction dynamic structure factor s(q,w) phonon magnon spin wave powder isotope inelastic neutron ins ans bragg peak form factor scattering length',
  ],
  [
    '../synthesis',
    'Can it be made?',
    'synthesis, synthesize, make, grow, growth, recipe, precursor, starting materials, reaction, furnace, oxygen pressure, ellingham, chemical potential, nucleation, substrate, epitaxy, exfoliation, metastable, crucible, powder',
  ],
  ['hydrogen', 'Excitons and dopants', 'binding energy bohr radius hydrogen model monolayer keldysh'],
];

/* how well a text answers: 0 not at all, 100 the same */
function match(q, title, words = '') {
  const t = title.toLowerCase();
  if (t === q) return 100;
  if (t.startsWith(q)) return 80 - Math.min(20, t.length - q.length) / 2;
  if (t.split(/[^\p{L}\d]+/u).some(w => w.startsWith(q))) return 60;
  const all = `${t} ${words.toLowerCase()}`;
  if (`, ${words.toLowerCase()}`.includes(', ' + q)) return 55;
  const parts = q.split(/\s+/);
  if (parts.every(p => all.split(/[^\p{L}\d]+/u).some(w => w.startsWith(p)))) return 40;
  return q.length > 3 && all.includes(q) ? 25 : 0;
}

/* "Si bands", "phonons of GaAs": the calculation itself */
function requests(q) {
  const text = ` ${q.replace(/\s+/g, ' ')} `;
  const L = [];
  for (const g of S.boot.goals) {
    const words = [g.name.toLowerCase(), ...(ALSO[g.id] || '').split(', ')];
    const w = words.filter(x => text.toLowerCase().includes(` ${x} `)).sort((a, b) => b.length - a.length)[0];
    if (!w) continue;
    const i = text.toLowerCase().indexOf(` ${w} `);
    const rest = (text.slice(0, i) + ' ' + text.slice(i + w.length + 1))
      .replace(/\s(of|for|in|the|a|with)(?=\s)/gi, ' ')
      .trim();
    if (!rest) continue;
    const t = finder(rest);
    S.boot.materials
      .map((m, k) => [m, t(m), k])
      .filter(x => x[1] >= 3)
      .sort((a, b) => b[1] - a[1] || a[2] - b[2])
      .slice(0, 2)
      .forEach(([m, s]) =>
        L.push({
          kind: 'Calculate',
          score: 100 + 10 * s + w.length,
          title: [nameOf_(m), ': ', sentence(g.name)],
          sub: kindOf(m),
          picture: () => crystal(m.id, m.name),
          to: `new?m=${encodeURIComponent(m.id)}&goal=${g.id}`,
        }),
      );
  }
  return L;
}

/* which kind comes first among equally good answers */
const LIFT = {
  Question: 2,
  Material: 0,
  Run: -1,
  Functional: -2,
  Interaction: -2,
  Calculation: -2,
  Guide: -3,
  Word: -4,
  Tool: 0,
  Page: 0,
  Action: 0,
};

function lookUp(text) {
  const q = text.trim();
  const low = q.toLowerCase();
  const L = requests(q);
  const put = (kind, score, o) => score > 0 && L.push({ kind, score: score + LIFT[kind], ...o });
  const t = finder(q);
  for (const m of S.boot.materials) {
    const s = t(m);
    if (s)
      put('Material', [0, 28, 50, 72, 96][s] || 50, {
        title: nameOf_(m),
        sub: kindOf(m),
        picture: () => crystal(m.id, m.name),
        to: 'material/' + m.id,
      });
  }
  for (const j of allRuns())
    put(
      'Run',
      Math.max(match(low, j.name, `${j.id} ${goal(j.goal).name}`), j.formula?.toLowerCase() === low ? 58 : 0),
      {
        title: formulas(j.name),
        sub: ang(j.headline || goal(j.goal).name),
        picture: () => runPicture(j),
        to: 'run/' + j.id,
      },
    );
  for (const g of S.boot.goals)
    put('Question', match(low, g.name, `${ALSO[g.id] || ''}, ${g.q}`), {
      title: g.name,
      sub: g.q,
      to: 'new?goal=' + g.id,
    });
  for (const f of S.boot.functionals)
    put('Functional', match(low, f.name, f.id), {
      title: f.name,
      sub: f.short,
      to: 'methods/' + encodeURIComponent(f.id),
    });
  for (const m of S.boot.models)
    put('Interaction', match(low, m.name, m.plain), {
      title: m.name,
      sub: m.plain,
      to: 'rates?model=' + encodeURIComponent(m.id),
    });
  for (const [kind, a] of Object.entries(ADD))
    put('Action', match(low, 'Add your own', `new, custom, create, ${a.name}, ${a.also || ''}`), {
      title: 'Add ' + a.name[0].toLowerCase() + a.name.slice(1),
      sub: a.what,
      to: 'own/' + kind,
    });
  for (const x of S.boot.calculations)
    put('Calculation', match(low, x.name, x.what), { title: x.name, sub: x.short, to: calcLink(x).slice(2) });
  for (const a of ARTICLES)
    put(
      'Guide',
      match(low, a.title, a.group) || (low.length > 3 && a.text.toLowerCase().includes(low) ? 12 : 0),
      {
        title: a.title,
        sub: a.group,
        to: 'guide/' + a.id,
      },
    );
  for (const [w, d] of Object.entries(GLOSSARY))
    put('Word', match(low, w), { title: sentenceCase(w), sub: d, to: 'guide/words' });
  for (const [id, name, words] of TOOLS)
    put('Tool', match(low, name, words), {
      title: name,
      to: id.startsWith('../') ? id.slice(3) : 'toolbox/' + id,
    });
  for (const [id, name] of PAGES) put('Page', match(low, name), { title: name, to: id });
  if (!S.snapshot)
    put(
      'Action',
      match(low, 'Back up everything', 'backup, save, export all, move, another computer, restore, copy'),
      {
        title: 'Back up everything, or bring a backup back',
        to: 'settings',
      },
    );
  put('Action', match(low, 'Dark background', 'light theme night colours'), {
    title: 'Switch between light and dark',
    act: () => setTheme(document.documentElement.dataset.theme === 'dark' ? 'light' : 'dark'),
  });
  /* the best first, and no kind may fill the list */
  const seen = {};
  return L.sort((a, b) => b.score - a.score)
    .filter(x => (seen[x.kind] = (seen[x.kind] || 0) + 1) <= 5)
    .slice(0, 12);
}

/* before anything is typed: what was open last, and what can be typed */
function offers() {
  const recent = (S.jobs || []).slice(0, 3).map(j => ({
    kind: 'Run',
    title: formulas(j.name),
    sub: ang(j.headline || goal(j.goal).name),
    picture: () => runPicture(j),
    to: 'run/' + j.id,
  }));
  return [
    ...recent,
    ...['materials', 'new', 'guide'].map(id => ({
      kind: 'Page',
      title: PAGES.find(p => p[0] === id)[1],
      to: id,
    })),
  ];
}

export function quickFind() {
  if (document.querySelector('dialog.seek')) return;
  let L = [];
  let at = 0;
  const list = h('ul', { role: 'listbox', id: 'answers', 'aria-label': 'Answers' });
  const take = x => {
    box.close();
    if (x.act) x.act();
    else go(x.to);
  };
  const mark = move => {
    [...list.children].forEach((e, i) => e.setAttribute('aria-selected', String(i === at)));
    const e = list.children[at];
    input.setAttribute('aria-activedescendant', e?.id || '');
    if (e && move) e.scrollIntoView({ block: 'nearest' });
  };
  const draw = () => {
    const q = input.value.trim();
    L = q ? lookUp(q) : offers();
    at = 0;
    clear(
      list,
      L.map((x, i) =>
        h(
          'li',
          {
            role: 'option',
            id: 'answer' + i,
            onclick: () => take(x),
            onpointermove: () => at !== i && ((at = i), mark()),
          },
          x.picture ? x.picture() : h('div.shot.plain', icon(ICON[SIGN[x.kind]] || ICON.guide)),
          h('div', h('b', x.title), x.sub && h('small', x.sub)),
          h('span.muted.tiny', x.kind),
        ),
      ),
      !L.length &&
        h('li.none', 'Nothing has this name. Try a formula, an element, or a word such as phonons.'),
    );
    mark();
  };
  const input = h('input', {
    type: 'search',
    role: 'combobox',
    'aria-controls': 'answers',
    'aria-expanded': 'true',
    'aria-label': 'Find anything',
    placeholder: 'Find anything, or type "Si bands"',
    oninput: draw,
    onkeydown: e => {
      const d = { ArrowDown: 1, ArrowUp: -1 }[e.key];
      if (e.key === 'Enter' && L[at]) take(L[at]);
      if (e.key === 'Escape') {
        e.preventDefault(); // a search field would first empty itself
        box.close();
      }
      if (d && L.length) {
        e.preventDefault();
        at = (at + d + L.length) % L.length;
        mark(true);
      }
    },
  });
  const box = h(
    'dialog.seek',
    { 'aria-label': 'Find' },
    input,
    list,
    h(
      'p.keys',
      h('kbd', '↑'),
      h('kbd', '↓'),
      ' choose ',
      h('kbd', 'Enter'),
      ' open ',
      h('kbd', 'Esc'),
      ' close',
    ),
  );
  box.addEventListener('close', () => box.remove());
  box.addEventListener('click', e => e.target === box && box.close());
  document.body.append(box);
  draw();
  box.showModal();
  input.focus();
}
const SIGN = {
  Question: 'new',
  Functional: 'methods',
  Interaction: 'rates',
  Calculation: 'own',
  Guide: 'guide',
  Word: 'guide',
  Tool: 'toolbox',
  Page: 'home',
  Action: 'settings',
};
export const MAC = /Mac|iPhone|iPad/.test(navigator.platform);

window.addEventListener('keydown', e => {
  if (!S.boot) return;
  const typing = e.target.closest?.('input, textarea, select, [contenteditable]');
  if ((e.key.toLowerCase() === 'k' && (MAC ? e.metaKey : e.ctrlKey)) || (e.key === '/' && !typing)) {
    e.preventDefault();
    quickFind();
  }
});
