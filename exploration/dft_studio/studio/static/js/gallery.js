/* Finished calculations as live pictures on one page: what the program can find out, seen before anything is read. */
import { landingFilm } from './adsorb.js';
import { api } from './api.js';
import { materialOf } from './ask.js';
import { wayView } from './barriers.js';
import { curvedView } from './berry.js';
import { ownMap } from './calculations.js';
import { chart } from './charts.js';
import { LESS, MORE } from './colors.js';
import { couplingCurve } from './coupling.js';
import { drawGrid } from './density.js';
import { errorBox, guard } from './dialogs.js';
import { add, clear, h } from './dom.js';
import { stepPicture } from './dots.js';
import { DRAW } from './drawings.js';
import { rimPicture } from './edges.js';
import { shapePicture } from './facets.js';
import { fermiView } from './fermi.js';
import { energy, seg } from './fields.js';
import { head, items, link } from './pieces.js';
import { plasmonMap } from './plasmons.js';
import { page } from './route.js';
import { spot } from './stage.js';
import { goal, S } from './state.js';
import { reliefPicture } from './stm.js';
import { fmt, formulas } from './text.js';
import { viewer } from './viewer.js';

const TARGETS_SHOWN = [
  ['Silicon', 'pkg:data/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5'],
  ['Germanium', 'pkg:data/dmchain/Ge/darkelf_recipe_k8/Ge_darkelf_recipe_k8_lq.mrp.h5'],
  ['SrSn₂As₂', 'pkg:data/dmchain/SrSn2As2/densek_wan/SrSn2As2_densek_wan_lq.mrp.h5'],
];
const TOPICS = [
  ['dark', 'Dark matter'],
  ['materials', 'Materials'],
  ['electrons', 'Electrons'],
  ['atoms', 'Moving atoms'],
  ['quantum', 'Magnets and superconductors'],
  ['small', 'Dots, edges and layers'],
];
const still = () => matchMedia('(prefers-reduced-motion: reduce)').matches;
const ofRun = d => 'id=' + encodeURIComponent(d.job.id);

/* crystals to turn, one of each kind */
async function materialPicture() {
  const L = [
    ['por-irmof-1', 'MOF-5'],
    ['cur-CsPbI3-perovskite', 'Perovskite'],
    ['mol-naphthalene', 'Organic crystal'],
    ['por-fau-si', 'Zeolite'],
    ['prj-SrSn2As2', 'SrSn₂As₂'],
  ].filter(([id]) => materialOf(id));
  const v = viewer(null, { bare: true, height: 380 });
  const show_ = async id => {
    const { source } = materialOf(id);
    v.set(
      (await api('structure', source === 'porous' ? { id, ops: [{ op: 'conventional' }] } : { id })).view,
    );
    v.zoom = v.start = 1.2;
    v.spin = !still();
    v.loop();
  };
  await show_(L[0][0]);
  return {
    facts: [
      {
        label: 'Materials to start from',
        value: S.boot.materials.filter(m => m.source !== 'prototype').length,
      },
      { label: 'Kinds of calculation', value: S.boot.goals.length },
      { label: 'Functionals described', value: S.boot.functionals.length },
    ],
    figure: h('div.gap', v.el, seg(L, L[0][0], guard(show_), 'Material')),
  };
}

/* the smallest cross section that each target can still see */
async function reachPicture() {
  const L = await Promise.all(
    TARGETS_SHOWN.map(async ([name, source]) => ({
      name,
      d: await api('rates', {
        model: 'dark_photon',
        params: {},
        source,
        mass: 1e7,
        exposure: 1,
        events: 3,
        emin: null,
        direction: false,
        axis: [0, 0, 1],
      }),
    })),
  );
  return {
    facts: L.map(x => ({ label: `${x.name} sees masses from`, value: energy(x.d.m_min) })),
    figure: chart({
      series: L.map((x, i) => ({ name: x.name, x: x.d.masses, y: x.d.reach, slot: i })),
      x: { label: 'Mass of the dark-matter particle', log: true, name: energy },
      y: { label: 'Smallest cross section seen, σ̄ₑ (cm²)', log: true, low: true, span: 6 },
      read: 'How small a cross section a detector could still see, for each mass. Lower is better. On the left the particle is too light to give enough energy; on the right it is heavy, so there are fewer of them. A crystal with a small gap answers to lighter particles.',
      file: 'reach-of-three-targets',
      height: 340,
      tipx: energy,
    }),
  };
}

/* one vibration after the other; the wave runs through the crystal */
async function wavePicture(d) {
  const p = d.extra.phonons;
  const at = p.ticks.find(t => t[1] === 'X') || p.ticks[0];
  const i = p.x.findIndex(x => Math.abs(x - at[0]) < 1e-6);
  const v = viewer(null, { bare: true, height: 340, cells: '2' });
  const swing = async band => {
    const m = await api('tools/mode', { job: d.job.id, q: p.kpts[i], band });
    const s = await api('structure', { structure: m.structure });
    const again = !!v.data;
    v.set(s.view, again);
    if (!again) v.zoom = v.start = 1.35; // a slanted block of cells leaves much room around it
    v.animate(
      m.re.map((a, n) => a.map((x, c) => [x, m.im[n][c]])),
      m.q,
    );
  };
  const f = p.freq_meV[i];
  /* degenerate vibrations look alike: one of each */
  const each = f.map((e, b) => [b, e]).filter(([b, e]) => !b || e - f[b - 1] > 0.05);
  const first = each[each.length - 1][0];
  await swing(first);
  return h(
    'div.gap',
    v.el,
    seg(
      each.map(([b, e]) => [b, `${fmt(e, 3)} meV`]),
      first,
      guard(swing),
      'Vibration',
    ),
  );
}

/* the atom on its way, and where that is on the curve of the energy */
function hopPicture(d) {
  const x = d.extra.barrier;
  const { s, E } = x.pictures;
  const total = s[s.length - 1];
  return h(
    'div.gap',
    wayView(x.film, {
      at: s.map(v => v / total),
      height: 300,
      running: !still(),
      seconds: 4,
      loop: true,
      bare: true,
    }),
    chart({
      series: [
        { name: 'Along the path', x: x.curve.s, y: x.curve.E, slot: 0 },
        { name: 'Computed', x: s, y: E, slot: 0, points: true },
      ],
      x: { label: 'Way of the atom (Å)' },
      y: { label: 'Energy above the start (eV)' },
      read: 'The energy while the atom moves from one resting place to the next. The top is the pass: its height decides how often the atom gets across.',
      file: d.job.id + '-path',
      height: 210,
    }),
  );
}

/* where the electrons went when the atoms bonded */
async function bondPicture(d) {
  const C = await api('charges?' + ofRun(d));
  const v = viewer(d.view, { bare: true, height: 340 });
  const G = C.grids.moved;
  const most = Math.max(Math.abs(G.min), Math.abs(G.max));
  drawGrid(v, G, d, Math.min(0.2, (0.45 * Math.abs(G.min)) / most), null); // low enough to show what was lost, too
  v.zoom = v.start = 1.3;
  v.spin = !still();
  v.loop();
  return h('div', v.el, h('div.spots', spot(MORE, 'electrons gathered here'), spot(LESS, 'electrons left')));
}

function orderPicture(d) {
  const x = d.extra.magnetic;
  const best = x.meV.indexOf(Math.min(...x.meV.filter(e => e != null)));
  const v = viewer(null, { bare: true, height: 340 });
  v.set({ ...x.views[best], axis: x.axis && x.axis.settled ? x.axis.vector : null });
  v.spin = !still();
  v.loop();
  return v.el;
}

function dotPicture(d) {
  const v = viewer({ ...d.view, nocell: true }, { bare: true, height: 300 }); // the empty box around it says nothing
  v.spin = !still();
  v.loop();
  return h('div.gap', v.el, stepPicture(d.extra.dots, d.job.id));
}

/* run: whose results; facts: which of its numbers, by their labels; draw(d): the picture, or {figure, facts};
   tall: about how many pixels, where it is more than usual */
export const GALLERY = [
  {
    topic: 'electrons',
    run: 'example-MoS2-berry',
    title: 'Electron energies of a single MoS₂ layer',
    text: 'Height is the energy of an electron, the floor its momentum. Blue and orange regions drift to opposite sides in an electric field.',
    facts: ['Largest curvature of the filled states', 'Highest filled band, split by spin'],
    draw: async d => curvedView(await api('curved?' + ofRun(d)), d, true),
  },
  {
    topic: 'dark',
    to: 'rates',
    title: 'How light a dark-matter particle can each crystal see?',
    text: 'Three events in a kilogram and a year, for a dark photon as the force. The small gap of SrSn₂As₂ opens the door to much lighter particles.',
    draw: reachPicture,
  },
  {
    topic: 'materials',
    to: 'materials',
    title: 'Crystals, frameworks and molecules',
    text: 'From silicon to metal-organic frameworks. Structures can also come from a file, a formula or a database.',
    tall: 690,
    draw: materialPicture,
  },
  {
    topic: 'atoms',
    run: 'example-Si-motion',
    title: 'Silicon at room temperature',
    text: 'The atoms follow the forces of DFT. The program learns them on the way and asks DFT only when it is unsure.',
    facts: ['Temperature', 'Swing of Si', 'Steps that needed DFT'],
    draw: async d =>
      wayView(await api('motion?' + ofRun(d)), {
        height: 340,
        running: !still(),
        seconds: 12,
        loop: true,
        bare: true,
      }),
  },
  {
    topic: 'quantum',
    run: 'example-MgB2-tc',
    title: 'The Fermi surface of a superconductor',
    text: 'Magnesium diboride loses its resistance when its electrons pair up. These sheets show which electrons are there to do so. The averaged formula used here comes out too low for this crystal, which loses its resistance at 39 K.',
    facts: ['Critical temperature', 'Electron-phonon coupling'],
    draw: async d => fermiView(await api('fermi?' + ofRun(d)), d, true),
  },
  {
    topic: 'small',
    run: 'example-PbS-dot',
    title: 'A quantum dot of lead sulfide',
    text: 'Squeezed into 1.2 nanometres, the electrons need much more energy than in the crystal. The map shows which steps dark matter can cause: those below the dashed line.',
    facts: ['Gap', 'Opened by the size'],
    tall: 1000,
    draw: dotPicture,
  },
  {
    topic: 'electrons',
    run: 'example-GaN-bonds',
    title: 'How gallium and nitrogen hold together',
    text: 'The difference between the crystal and its free atoms. Nitrogen draws the electrons to its side of every bond.',
    facts: ['Band gap'],
    draw: bondPicture,
  },
  {
    topic: 'atoms',
    run: 'example-Al-barrier',
    title: 'An atom hops into a gap',
    text: 'One aluminium atom moves into the empty place next to it. The height of the pass tells how often that happens.',
    facts: ['Height of the barrier', 'Hops at 300 K'],
    tall: 850,
    draw: hopPicture,
  },
  {
    topic: 'materials',
    run: 'example-graphene-stm',
    title: 'Graphene under a microscope',
    text: 'What the tip of a tunnelling microscope traces as it scans the sheet, with every carbon atom as a small hill.',
    facts: ['Relief of the picture', 'When the tip rises by 1 Å'],
    draw: reliefPicture,
  },
  {
    topic: 'materials',
    run: 'example-NaCl-shape',
    title: 'Why grains of salt are cubes',
    text: 'Every face of a crystal costs energy, and cheap faces grow large. In table salt no other face can compete with those of the cube.',
    facts: ['Lowest surface energy', 'Largest face of the shape'],
    draw: d => shapePicture(d.extra.facets, !still()),
  },
  {
    topic: 'electrons',
    run: 'example-Si-gw',
    title: 'A band gap that agrees with experiment',
    text: 'Plain DFT makes the gap of silicon too small. The GW method corrects it; the measured gap is about 1.1 to 1.2 eV.',
    facts: ['Gap before', 'Band gap'],
    draw: d => DRAW.bands(d.results, d),
  },
  {
    topic: 'atoms',
    run: 'example-BN-dfpt',
    title: 'A wave runs through boron nitride',
    text: 'Every vibration has its own pattern and energy. Choose one.',
    facts: ['Highest frequency', 'Dynamically stable'],
    draw: wavePicture,
  },
  {
    topic: 'small',
    run: 'example-honeycomb',
    title: 'Currents that only the edge carries',
    text: 'The strong lines that cross the gap belong to the edge of the layer. Deep inside they are missing.',
    facts: ['Gap', 'A ribbon along the zigzag edge carries'],
    tall: 790,
    draw: d => rimPicture(d.extra.edges.cut),
  },
  {
    topic: 'electrons',
    run: 'example-Al-plasmon',
    title: 'All electrons of aluminium swing together',
    text: 'The strong band is the plasmon. Where it fades, the common motion falls apart into single electrons.',
    facts: ['Plasmon energy', 'Lives for'],
    draw: d =>
      plasmonMap(
        d.extra.plasmon,
        d.extra.plasmon.lines.find(a => a.map),
        d.job.id,
      ),
  },
  {
    topic: 'quantum',
    run: 'example-MnF2-magnetic',
    title: 'The order of a magnet',
    text: 'Four arrangements were compared. In the lowest one, neighbouring moments point in opposite directions.',
    facts: ['Ordering temperature', 'Measured'],
    draw: orderPicture,
  },
  {
    topic: 'quantum',
    run: 'example-Fe-bands',
    title: 'Why iron is magnetic',
    text: 'The two directions of the spin have different energies. More electrons fit below the Fermi level in one of them than in the other.',
    facts: ['Total moment', 'States at the Fermi level'],
    draw: d => DRAW.bands(d.results, d),
  },
  {
    topic: 'atoms',
    run: 'example-graphene-H',
    title: 'A hydrogen atom lands on graphene',
    text: 'It binds to one carbon atom and pulls it out of the sheet. Two of them would rather leave as a molecule.',
    facts: ['Adsorption energy', 'Against half a molecule of H2'],
    draw: d => landingFilm(d, 0, { height: 300, running: !still(), seconds: 3, loop: true, bare: true }),
  },
  {
    topic: 'quantum',
    run: 'example-MgB2-tc',
    title: 'What makes magnesium diboride superconduct',
    text: 'High where vibrations of the atoms couple strongly to the electrons.',
    facts: ['Typical phonon energy', 'Superconducting gap'],
    draw: d => couplingCurve(d.extra.coupling, d.job.id),
  },
  {
    topic: 'small',
    run: 'example-BN-sliding',
    title: 'One layer slides over another',
    text: 'The energy of every way to stack two layers of boron nitride.',
    facts: ['Between best and worst stacking'],
    tall: 760,
    draw: d => ownMap(d.extra.own.maps[0], d.job.id),
  },
];

/* asks for a run once, however many pictures it has */
const jobs_ = {};
const runOf = id =>
  (jobs_[id] =
    jobs_[id] ||
    (async () => {
      const d = await api('job?id=' + encodeURIComponent(id));
      d.view = (await api('structure', { structure: d.job.structure })).view;
      return d;
    })());
const factOf = (d, label) => {
  const i = d.sections.flatMap(s => s.items || []).find(x => x.label === label);
  if (!i) throw new Error(`${d.job.id} has no number called "${label}"`);
  return i;
};

function galleryCard(g, wake) {
  const job = g.run && S.boot.examples.find(j => j.id === g.run);
  const place = h('div.picture_', { 'aria-busy': 'true' }, h('p.muted.small', 'Loading…'));
  const facts = h('div.numbers');
  const href = g.run ? '#/run/' + g.run : '#/' + g.to;
  const card = h(
    'article.exhibit',
    { 'data-topic': g.topic },
    h('h2', link(href, g.title)),
    h('p', g.text),
    place,
    facts,
    h(
      'p.small',
      job && h('span.muted', formulas(job.formula), ` · ${goal(job.goal).name} · `),
      link(href, g.run ? 'Open the whole result' : g.to === 'rates' ? 'Open the Rate Lab' : 'All materials'),
    ),
  );
  wake(card, async () => {
    try {
      const d = g.run ? await runOf(g.run) : null;
      const out = await g.draw(d);
      if (!card.isConnected) return;
      const L = g.facts ? g.facts.map(t => factOf(d, t)) : out.facts;
      clear(place, out.figure || out);
      clear(facts, items(L.map(i => ({ ...i, note: null }))));
    } catch (e) {
      clear(place, errorBox(e));
    }
    place.removeAttribute('aria-busy');
  });
  return card;
}

page('gallery', async box => {
  /* a picture is made when it comes near the window */
  const waiting = new Map();
  const near = new IntersectionObserver(
    L => {
      for (const e of L)
        if (e.isIntersecting && waiting.has(e.target)) {
          const make = waiting.get(e.target);
          waiting.delete(e.target);
          near.unobserve(e.target);
          make();
        }
    },
    { rootMargin: '500px' },
  );
  S.cleanup.push(() => near.disconnect());
  const wake = (card, make) => {
    waiting.set(card, make);
    near.observe(card);
  };
  const there = GALLERY.filter(g => !g.run || S.boot.examples.some(j => j.id === g.run));
  const cards = there.map(g => galleryCard(g, wake));
  const topics = TOPICS.filter(([id]) => there.some(g => g.topic === id));
  /* columns that end at about the same height, in reading order */
  const wall = h('div.gallery');
  let topic = '';
  let columns = 0;
  const place = () => {
    const tall = Array(columns).fill(0);
    const L = tall.map(() => h('div'));
    there.forEach((g, i) => {
      if (topic && g.topic !== topic) return;
      const k = tall.indexOf(Math.min(...tall));
      tall[k] += g.tall || 620;
      L[k].append(cards[i]);
    });
    clear(wall, L);
  };
  const wide_ = new ResizeObserver(() => {
    const n = wall.clientWidth > 820 ? 2 : 1;
    if (n !== columns) {
      columns = n;
      place();
    }
  });
  wide_.observe(wall);
  S.cleanup.push(() => wide_.disconnect());
  add(box, [
    head('Gallery', 'Finished calculations, live. Drag a picture to turn it, then scroll to zoom.'),
    h(
      'div.topics',
      seg([['', 'All'], ...topics], '', t => ((topic = t), place()), 'Topic'),
    ),
    wall,
  ]);
});
