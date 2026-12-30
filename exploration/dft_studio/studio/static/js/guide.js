/* The guide: short articles from basic to advanced, and the page of all words. */
import { add, h } from './dom.js';
import { byKeys, listHead, LISTS, listSearch, relist, reveal, ROOM } from './frame.js';
import { GLOSSARY } from './glossary.js';
import { link, table } from './pieces.js';
import { page } from './route.js';
import { sentenceCase, words } from './text.js';

/* Tiny markup for the articles: '## heading', '- item', '1. item', '$ equation', '> remark', '| table |', **bold**, *name on a page*, `code`, [text](address) */
function inline(t) {
  const out = [];
  let last = 0;
  for (const m of t.matchAll(/\*\*(.+?)\*\*|`(.+?)`|\[(.+?)\]\((.+?)\)|\*(\S.*?)\*/g)) {
    out.push(t.slice(last, m.index));
    if (m[1]) out.push(h('b', m[1]));
    else if (m[2]) out.push(h('code', m[2]));
    else if (m[5]) out.push(h('em', m[5]));
    else
      out.push(
        m[4].startsWith('#')
          ? link(m[4], m[3])
          : h('a', { href: m[4], target: '_blank', rel: 'noopener' }, m[3]),
      );
    last = m.index + m[0].length;
  }
  out.push(t.slice(last));
  return out;
}
export function article(text) {
  const out = [];
  let list = null;
  let rows = null;
  let code = null; // between two lines of three backticks
  const lines = text.trim().split('\n');
  for (const [n, raw] of lines.entries()) {
    const t = raw.trim();
    if (t === '```') {
      if (code) out.push(h('pre.code', code.join('\n')));
      code = code ? null : [];
      continue;
    }
    if (code) {
      code.push(raw);
      continue;
    }
    if (t.startsWith('|')) {
      rows = rows || [];
      if (!/^\|[-| ]*--[-| ]*$/.test(t))
        rows.push(
          t
            .slice(1, -1)
            .split('|')
            .map(c => inline(c.trim())),
        );
      if (!(lines[n + 1] || '').trim().startsWith('|')) {
        out.push(table(rows[0], rows.slice(1)));
        rows = null;
      }
      continue;
    }
    const li = t.match(/^(?:-|\d+\.) (.*)/);
    if (!li) list = null;
    if (!t) continue;
    if (li) {
      const kind = t[0] === '-' ? 'ul' : 'ol';
      if (!list || list.nodeName.toLowerCase() !== kind) out.push((list = h(kind)));
      list.append(h('li', inline(li[1])));
    } else if (t.startsWith('## ')) out.push(h('h2', t.slice(3)));
    else if (t.startsWith('$ ')) out.push(h('div.eq', t.slice(2)));
    else if (t.startsWith('> ')) out.push(h('div.msg', inline(t.slice(2))));
    else out.push(h('p', inline(t)));
  }
  return out;
}

export const ARTICLES = [
  {
    id: 'start',
    group: 'First steps',
    title: 'Your first calculation',
    text: `
You choose a **material** and a **question**. Studio suggests everything else and says why.

1. **Material.** Press **New calculation** and type a formula or a name, for example silicon.
2. **Question.** Press what you want to know, for example "Band structure". The questions come in groups; the search looks through all of them.
3. **Settings.** Everything is filled in, and the time it will take stands next to **Start**. Nothing has to be changed. If you want to, **Change** opens the functional, the program, the options or the grid, each with the reason for the suggestion.
4. Press **Start**. The page of the run shows the progress, then the result. You can go elsewhere in the meantime: every run waits for you under **Runs**.
5. Open **Checks** on the page of the run. It says whether the numbers can be trusted, what needs a second look, and offers to repeat the run with the remedy.

The three steps stay visible at the top. Press one of them to go back and change your mind; what you chose after it is kept where it still fits.

**Help on this page**, in the menu, says in a few lines what one can do on the page that is open and what comes next. The key **?** opens it too. If a run fails, its page says why in plain words, and a button does what usually helps.

Pages start short. Every line with a **+** opens to more. A finished run has a list of contents: the answer first, then everything else that was found.

Silicon takes a minute or two. After that try a whole set such as "Characterise everything", in the group "Several at once".

## Pictures in 3D

**Drag** turns a picture, **scrolling** zooms towards the pointer, **shift and drag** moves it. The two buttons in its corner lead back to the first view and fill the screen.

- **Crystals**: click an atom for its place, a second one for the distance, a third for the angle. *Polyhedra* shows how the atoms around each metal atom share corners, edges and faces.
- **Bands in 3D**, on the page of a ground state, a density of states or a run of the built-in engine: the energy above a plane of momenta, and the valleys where the first electrons and holes collect.
- **Elastic constants**: how stiff the crystal is, and how fast sound runs, in every direction.
- **Bonds and charges**, on the page of a ground state: where electrons gathered when the atoms bonded, electron pairs, and the space that belongs to each atom; as a surface or as a cut that you can move through the cell.

Click a body to read its value there.

## What to do with a new material

1. **Check the structure.** Is it a measured one? Are all atoms there? Studio warns about atoms that sit too close.
2. **Convergence test.** Once per material. It tells you the cutoff and k-points you need.
3. **Relax**, if the structure was computed, guessed or strained.
4. **Everything else**, starting from the relaxed structure.

## Several materials, several runs

- **Add materials**, next to the settings of a new calculation, asks the same question of many crystals at once. They all use one functional and one program; the grids follow each cell. The result is one table that you can sort by any column.
- **Compare**, on the page of a finished run, lays the curves of up to eight runs over each other: tick the runs you want. It says which settings differ, and shows the gap of each against the measured one. If more than one setting differs, you cannot tell which caused the change.
- **The page of a material** collects what all your finished runs on it found: every property with its value, its method and the measured value. A strained cell, a single layer or a surface made from it is another crystal, so its numbers stay out.
- **Star** the runs you want to find again, and write a note on their page. A deleted run stays in a bin for 30 days: *Undo* brings it back at once, and until then its folder lies under *deleted* in the work folder.

> Studio works on your own computer. Nothing is sent anywhere, except when you search the online databases.
`,
  },
  {
    id: 'dft',
    group: 'First steps',
    title: 'What DFT does',
    text: `
The electrons in a crystal repel each other, so all of them move together. Solving that exactly is impossible beyond a few electrons. Density-functional theory rests on a proof (Hohenberg and Kohn, 1964) that the **density** alone, a function of three coordinates, already fixes the ground-state energy.

Kohn and Sham turned this into a practical method. Replace the real electrons by independent ones that have the same density, moving in an effective potential:

$ [ −ħ²∇²/2m + V_nuclei + V_Hartree[n] + V_xc[n] ] ψᵢ = εᵢ ψᵢ,     n = Σ |ψᵢ|²

- **V_nuclei**: attraction to the nuclei. In practice a pseudopotential that also stands for the inner electrons.
- **V_Hartree**: repulsion from the average electron cloud.
- **V_xc**: everything else. This is the one term nobody knows exactly, and the **functional** is the approximation used for it.

The potential depends on the density and the density on the potential, so the computer goes around in a loop until both agree. That is the falling curve you see on the run page.

## What the numbers mean

- **Total energy**: differences are meaningful, the absolute value is not. Compare only runs with the same functional, cutoff and pseudopotentials.
- **Forces, stresses, lattice constants, vibrations**: derived from the energy. Usually good to a few percent.
- **Band energies εᵢ**: those of the independent stand-in electrons. Shapes and masses are good. The gap is systematically too small with simple functionals. See [Band gaps](#/guide/gaps).
- **Temperature**: zero. Nuclei are at rest. Real crystals at 300 K have slightly larger cells and smaller gaps.
`,
  },
  {
    id: 'settings',
    group: 'First steps',
    title: 'Cutoff, k-points, smearing',
    text: `
There are two kinds of error. The **functional** gives an error you must live with. The **numerical settings** give errors you can make as small as you like, for a price. Make the second kind clearly smaller than the first.

## Cutoff

The states are sums of plane waves up to a kinetic energy, the cutoff. Doubling it makes the calculation about three times slower. The element with the hardest pseudopotential decides: oxygen, nitrogen, fluorine and the 3d metals need more than silicon.

Studio suggests a cutoff for each compound, from a table of what the pseudopotential of each element needs. In Quantum ESPRESSO and the built-in engine silicon and aluminium get 550 eV, lead sulfide 920, copper 1,150. SCAN changes quickly from point to point and keeps at least 1,090 eV: in silicon its forces are off by 1.6 meV/Å at 680 eV, those of PBE by less than 0.1 at 550.

The forces on the cell converge last: copper misses 17 GPa at a cutoff where its energy is right to 0.1 eV. When a cell is relaxed, Studio therefore measures the missing stress once with a much higher cutoff and adds it.

Too low a cutoff does not only shift energies. For cubic boron nitride with 680 eV we found the top of the valence band in the wrong place, 16 meV away from Γ; with 1220 eV it sat at Γ as it should.

## k-points

The density is an average over all electron momenta. Small cells need many points because their momentum space is large; a cell with 100 atoms may need only one. Time grows in proportion to the number of points.

- **Insulators** settle quickly.
- **Metals** and materials with tiny gaps need two to four times as many.
- **Optical spectra** need the most: each point contributes a sharp peak, and too few points give a comb.

You set them on the page of a new calculation, line **Grid**: points along each direction, cutoff, and the grids that only some calculations have (momenta, supercell). **Finer** and **Coarser** change all three directions together, so that the points stay equally dense.

Studio gives the grid the symmetry of the crystal wherever that costs nothing. A grid that breaks it is worse twice over: more points must be computed, and directions that are alike come out different. White tin takes 15 s on 9 × 9 × 9 points and is wrong by 5 meV per atom; 9 × 9 × 7 points take 31 s and are wrong by 9.

## Smearing

Blurs the step between filled and empty states. For insulators keep it at 0.01 eV. For metals the number depends on the program, because there are two ways to blur. GPAW fills states with the Fermi function, and 0.1 eV is usual. Quantum ESPRESSO and the built-in engine use *cold smearing*, a bell whose shape hardly changes the energy. At the same number it blurs 2.6 times less, so Studio gives these programs 0.27 eV. If the smearing is as large as the gap, the crystal looks like a metal.

## How to be sure

Run the [convergence test](#/new?goal=converge) and take the first value after which the energy changes by less than 1 meV per atom **and** the quantity you care about has stopped moving. A gap usually settles earlier than a stress, so test what you will quote.
`,
  },
  {
    id: 'functionals',
    group: 'Choosing methods',
    title: 'Which functional',
    text: `
Functionals form a ladder. Each step uses more information about the density, costs more and usually gets more right.

- **LDA**: only the local density. Binds too strongly: cells 1 to 3 % too small.
- **GGA** (PBE, PBEsol): also its slope. The workhorses. PBE for general use, PBEsol when lattice constants matter.
- **Meta-GGA** (r2SCAN, TB09): also the kinetic energy density. r2SCAN improves most properties at two to four times the cost. TB09 is made for gaps only and has no energy.
- **Hybrid** (HSE06, PBE0): mixes in exact exchange. Good gaps and defect levels, at 20 to 200 times the cost.
- **Van der Waals** (D3, MBD, vdW-DF, rVV10): add the weak attraction between layers and molecules, which all functionals above miss.
- **Hubbard U**: a correction for crowded d and f shells, as in NiO.

## In short

- Structure and vibrations of a solid: **PBEsol**, or **r2SCAN** if you can afford it.
- Layered crystals, molecular crystals, MOFs: **PBE+D3** or **rev-vdW-DF2**. **r2SCAN+rVV10** also improves the strong bonds inside the layers, at a few times the cost (built-in engine, VASP).
- Gap of a semiconductor: **TB09** for a quick answer, **HSE06** for a better founded one.
- Comparison with the literature: whatever the literature used, usually **PBE**.
- Transition-metal oxides: **PBE+U** or **HSE06**.

The full list with references, costs and what each one is bad at is on the [Methods](#/methods) page. The expert option gives you all functionals of the libxc library, and you can [make your own](#/own/functional).

> Do not pick the functional that gives the answer you hoped for. Decide first, then compute. If the choice matters, use the "Gap ladder" set and quote the spread.
`,
  },
  {
    id: 'engines',
    group: 'Choosing methods',
    title: 'Which program',
    text: `
All plane-wave programs solve the same equations. With the same functional and good settings they agree: for silicon with PBE on the same grid, GPAW, Quantum ESPRESSO and ABINIT gave gaps of 0.688, 0.682 and 0.683 eV here. Choose by features and convenience.

- **GPAW**: easiest. Its datasets cover almost every element, so there is nothing to look for. Best for optics, TDDFT, excitons and TB09. The files for Li, Be and Ga leave out a shell that matters, which made GaN 1.4 % too large; Studio makes better ones at the start of a run.
- **Quantum ESPRESSO**: fast and parallel. Best for large cells, and for vibrations and superconductivity with spin-orbit coupling. You need one pseudopotential file per element.
- **Built-in engine**: Studio's own. Nothing to install, and one short run gives gap, bands, density of states and masses, another the optical properties. For crystals with up to about ten atoms, with or without spin-orbit coupling, and for magnets. [How it works](#/guide/builtin).
- **ABINIT**: a good independent check with the same pseudopotential files as Quantum ESPRESSO.
- **VASP**: needs a licence. Studio writes the input files; you run them on your cluster and open the results here.

## Pseudopotentials

They must match the functional (a PBE file for PBE and its relatives) and contain the electrons that matter. For Ga, In, Sn, Pb and similar elements the d shell should be included if it lies less than about 25 eV below the gap. For spin-orbit coupling in Quantum ESPRESSO and the built-in engine they must be **fully relativistic**. 

The button in [Settings](#/settings) fetches the PseudoDojo set for 72 elements, with both kinds of files. You can also add a folder with your own there.
`,
  },
  {
    id: 'builtin',
    group: 'Choosing methods',
    title: 'The built-in engine',
    text: `
A band structure needs the electron states at hundreds of momenta, a density of states at thousands. The usual programs solve a large problem again for each of them. But the states change smoothly from one momentum to the next, so most of that work repeats itself.

The built-in engine uses this:

1. It finds the ground state like every plane-wave program: same equations, same pseudopotential files.
2. It solves the crystal exactly at one momentum, then at the one where the answer is still worst, and so on.
3. After about ten, these exact states can be mixed to give the states everywhere else. A problem with thousands of unknowns has become one with about a hundred.

The error is not guessed. The engine puts each approximate state back into the full equations and measures what is left over. It adds momenta until less than about 0.5 meV remains, and the result page shows the number.

## What that gives you

- Gap, bands, density of states, masses and, for metals, the Fermi surface from **one** run.
- The gap is the smallest in the whole zone. A path along the usual lines can miss it.
- **Squeeze and stretch**: under *Band structure*, choose a direction. The result page gets a slider that shows how bands and gap follow. The crystal is solved at five sizes; between them the small problem is interpolated. One more full calculation, between two of the five, tells you how large the error is.

## Same numbers as Quantum ESPRESSO

Both programs were given the same files and settings, with PBE (MgO with PBEsol). The largest differences:

| Crystal | Total energy (meV) | Filled bands (meV) |
|---|---|---|
| Si | 0.0004 | 0.002 |
| GaAs | 0.0007 | 0.001 |
| NaCl | 0.0002 | 0.004 |
| MgO | 0.0001 | 0.002 |
| Al | 0.0007 | 0.001 |
| Cu | 0.0002 | 0.002 |
| GaN | 0.0001 | 0.001 |

Forces agree within 0.00003 eV/Å.

With spin-orbit coupling the largest differences are:

| Crystal | Total energy per atom (meV) | Bands (meV) |
|---|---|---|
| Si | 0.0001 | 0.05 |
| GaAs | 0.0004 | 0.06 |
| InP | 0.0003 | 0.06 |
| PbTe | 0.0002 | 0.05 |
| Bi₂Te₃ | 0.0001 | 0.06 |
| Sn | 0.001 | 0.05 |

In aluminium the empty bands far above the Fermi level differ more: at 20 eV, pw.x left out one of three equal states. Solving the full problem directly shows all three.

## Cells, stiffness and vibrations

The stress is the slope of the energy when the cell is strained. The engine computes it for every functional it has, with or without spin-orbit coupling. It is what relaxes the cell and what gives elastic constants. Vibrations come from the forces in a larger cell in which one atom at a time has moved.

| Crystal and result | Built-in engine | Quantum ESPRESSO |
|---|---|---|
| Silicon, bulk modulus (GPa) | 97.04 | 97.06 |
| Silicon, shear modulus (GPa) | 63.5 | 63.7 |
| Silicon, highest vibration (meV) | 63.90 | 63.90 |
| MgO, highest vibration (meV) | 70.30 | 70.30 |
| Silicon, relaxed cell a (Å) | 5.4688 | 5.4688 |
| TiO₂ (rutile), relaxed cell a, c (Å) | 4.638, 2.963 | 4.637, 2.963 |

With the same cutoff for the density, too, the stress of AlP agrees within 0.0004 GPa.

A cell with a low cutoff gains plane waves when it grows. The engine adds the pressure that comes from these waves, and the result page shows how much it was.

## Atoms that move

The engine also drives the calculations in which atoms travel: [thermal expansion](#/guide/heat), [heat conduction](#/guide/conduct), [barriers](#/guide/hops) and [motion](#/guide/motion). They follow the same steps as with GPAW, so the numbers can be compared directly. Aluminium with PBE for the hop and PBEsol for the heat:

| Result | Built-in engine | GPAW |
|---|---|---|
| Hop of an atom into a vacancy (eV) | 0.573 | 0.583 |
| Lattice constant at 300 K (Å) | 4.054 | 4.050 |
| Thermal expansion at 300 K (ppm/K) | 21.8 | 21.5 |
| Bulk modulus at 300 K (GPa) | 74.7 | 75.2 |
| Heat capacity at 300 K (J/(K mol)) | 24.10 | 24.09 |
| Speed of sound along an edge, compression (m/s) | 5,380 | 5,730 |
| Silicon instead of aluminium: heat conduction at 300 K, 26 × 26 × 26 momenta (W/(m K)) | 123.1 | 124.2 |

The hop took 18 minutes on four cores, with GPAW 100 minutes on two. The heat took 8 minutes on four cores, with GPAW 5 on three. The engine gains most where one arrangement follows from the last, as in barriers and motion.

## Surfaces, junctions and defects

[Surfaces and interfaces](#/guide/interfaces), [defects](#/guide/doping), [crystal shapes](#/guide/facets), [atoms on surfaces](#/guide/adsorb) and [microscope pictures](#/guide/stm) work the same way as with the other programs. All results here with PBE:

| Result | Built-in engine | Compared with |
|---|---|---|
| Silicon (111) covered with hydrogen: ionisation energy (eV) | 4.76 | 4.78, Quantum ESPRESSO |
| The same surface: electron affinity (eV) | 4.05 | 4.07, Quantum ESPRESSO |
| Aluminium (111), 7 layers: work function (eV) | 4.17 | 4.16, GPAW |
| AlAs on GaAs: step of the filled bands (eV) | 0.486 | 0.492, GPAW |
| AlAs on GaAs: step of the empty bands (eV) | 0.454 | 0.440, GPAW |
| Phosphorus in a silicon cell of 8 atoms: level above the filled bands (eV) | 0.612 | 0.606, GPAW |
| Silicon, energy of the surfaces (111), (100), (110) (J/m²) | 1.583, 2.129, 1.737 | 1.580, 2.120, 1.734, GPAW |
| Graphene under a microscope at −1 V, coarse settings: height of the relief (pm) | 42 | 45, GPAW; 44, Quantum ESPRESSO |
| A hydrogen atom on graphene, cell of 8 C: adsorption energy (eV) | −0.722 | −0.722, Quantum ESPRESSO |

When the two faces of a slab differ, a layer of dipoles in the empty space takes up the step between them, so that each face sees its own vacuum. With the same files and settings the total energy of the silicon slab agrees with Quantum ESPRESSO within 0.04 meV.

**Time**: for silicon, aluminium and other light elements the engine is about as fast as the other programs. For elements with a filled d shell, such as gallium, its pseudopotentials need twice the cutoff of GPAW: the junction of AlAs and GaAs took 34 minutes on one core, with GPAW 3. Take GPAW there.

## How charge moves

[Conductivity and mobility](#/guide/transport) needs the speed of the electrons at thousands of momenta. For the engine that is a natural question, because its small problem gives energies and speeds at any momentum. With PBE:

| Result | Built-in engine | GPAW |
|---|---|---|
| Silicon, masses of an electron in one valley | 0.193, 0.958 | 0.193, 0.945 |
| Silicon, 10¹⁸ electrons per cm³ at 300 K: Seebeck coefficient (µV/K) | −507 | −506 |
| GaAs with spin-orbit coupling, mass of the electron | 0.028 | 0.028 |
| GaAs, 10¹⁸ holes per cm³ at 300 K: Seebeck coefficient (µV/K) | 430 | 431 |
| Aluminium, plasma energy (eV) | 12.48 | 12.48 |
| Copper, plasma energy (eV) | 8.89 | 8.99 |

These masses of GaAs are less than half of the measured 0.067, because PBE makes its gap far too small. That is the functional, not the program. With HSE06, which only the built-in engine can use for this question, silicon gets a gap of 1.18 eV and the masses 0.190 and 0.895.

## Light

The strength of a transition follows from how the Hamiltonian changes with momentum, which the reduced basis gives without further effort. The static dielectric constant in the random-phase approximation, with the same files, cutoffs and few momenta (so these are tests, not predictions):

| Crystal | Built-in engine | Quantum ESPRESSO |
|---|---|---|
| Silicon | 22.03 | 22.03 |
| AlP | 10.78 | 10.80 |
| h-BN, in the layer | 4.484 | 4.487 |
| h-BN, across the layers | 2.547 | 2.547 |
| SiC (wurtzite), across c | 8.16 | 8.18 |
| AlAs | 14.27 | 14.43 |

For AlAs the two differ by 1 %, although both programs find the same energies and the same strengths of the transitions to six digits. The rest must come from the step in which Quantum ESPRESSO solves for the response; why is not known.

For a spectrum the engine sums over a fine mesh of its own, 29 × 29 × 29 momenta for silicon, and spreads each transition over the energies that it takes between neighbouring momenta. Compared with a mesh twice as fine, the loss function is then right to 1 % and the absorption to 3 %; without the spread it would be 4 and 10 %.

The static constant of silicon with PBE is 12.1. Bands above the highest energy of the spectrum are left out, which makes the constant about 1 % too small: with four times as many bands that of MgO rises from 2.99 to 3.02. The free electrons of a metal are counted by an integral over the Fermi surface: the plasma energy of aluminium is 12.5 eV, as in GPAW.

## A passing charge

Light carries almost no momentum. A particle of dark matter or a fast electron does, and what the crystal takes from it is the loss function at that momentum. Switch on **Loss function at every momentum** under **Options** of the calculation *Optical properties*. The engine then moves electrons from every filled state to every empty one whose momentum differs by the right amount, and lets the other electrons answer, in the plain theory (RPA) and with exchange and correlation between the moving electrons (ALDA). The [Rate Lab](#/rates) takes the table as it is.

Silicon, on the same 4 × 4 × 4 momenta as GPAW. The numbers are integrals of the loss function divided by the energy, averaged over directions, in the RPA:

| Momentum | Built-in engine | GPAW |
|---|---|---|
| 0 | 1.498 | 1.498 |
| up to 1 per Å | 1.195 | 1.195 |
| 1 to 2 per Å | 0.828 | 0.827 |
| 2 to 3 per Å | 0.450 | 0.450 |
| 3 to 4 per Å | 0.191 | 0.191 |
| 4 to 5 per Å | 0.052 | 0.051 |
| 5 to 6 per Å | 0.0096 | 0.0086 |

Above 4 per Å the smooth waves of the pseudopotentials show: they lack the ripples of the true ones close to the nuclei, and the loss function comes out too high, by 30 % at 6 to 7 per Å. With the ALDA the programs differ by up to 1.3 % below 3 per Å and by 3 % at 3 to 4.

Zinc sulphide, whose 3d shell moves along, agrees within 1.6 % up to 4 per Å. In aluminium the plasmon at 0.3 per Å lies at 15.9 eV, in GPAW at 15.8 eV.

A real run of silicon takes 8 × 8 × 8 momenta. The averages then differ from those of 12 × 12 × 12 by less than 1 % of the highest peak. On four cores the whole table took 1 minute for silicon, 3.5 for hexagonal BN, 4.5 for AlAs and 5.5 for aluminium. GaAs with spin-orbit coupling needs about half an hour.

It is fast because the electrons answer a field in few ways. For every momentum the engine first finds the 70 to 140 patterns of charge that answer most strongly, and lets the electrons screen each other within those. Each single wave still gives its own answer in full. Against a run with all waves that changes the loss function of silicon by 0.1 % up to 6 per Å and by 3 % at 7 to 8, the rim of the table. In MgO it is 0.3 % everywhere, in AlAs less than 1 %.

## Functionals

LDA, the gradient functionals, meta-GGAs such as r2SCAN and TPSS, the van der Waals functionals, a Hubbard U on d and f shells, and hybrids such as HSE06 and PBE0, with or without spin-orbit coupling. Everything beyond LDA, PBE, PBEsol, revPBE, RPBE and PBE0 comes from the libraries libxc, libvdwxc and dftd3, which the app contains.

For silicon the energies of this engine and Quantum ESPRESSO agree within 0.001 meV per atom with PBE0 and within 0.02 meV with TPSS. With a Hubbard U on the 3d shell they agree for GaAs, copper and TiO2 within 0.001 meV per atom, and the bands within 0.1 meV. With vdW-DF2 they differ by 0.1 meV and with rVV10 by 0.25 meV, because the programs compute the van der Waals term with different tables.

GPAW treats the inner electrons differently, so a comparison with it tests the pseudopotentials as well. For Si, C, GaAs, MgO and LiF:

- **Gradient functionals**: the change of the gap from PBE agrees within 0.09 eV, mostly within 0.05 eV.
- **Van der Waals functionals**: within 0.1 eV, in GaAs within 0.17 eV.
- **Meta-GGAs**: it differs by up to 0.25 eV, because the files were made with PBE and leave out the kinetic energy of the inner electrons. This holds for Quantum ESPRESSO too. Use GPAW for final gaps. Lattice constants with r2SCAN and TPSS agree within 0.2 %.
- **Hybrids**: with HSE06 the gaps of Si, C and MgO agree within 0.07 eV. That of GaAs comes out 0.18 eV smaller. This holds for Quantum ESPRESSO too, which finds the same gap from the same files.
- **TB09** is left out. It looks at the density close to the nucleus, which pseudopotentials smooth away: the gap of MgO came out 1.2 eV larger than in GPAW.

## Hybrids

A hybrid replaces a part of the exchange by the exact one: every filled state meets every other one at every pair of momenta. That is why it costs so much, and why Studio suggests a coarser grid of k-points here.

- The engine averages the interaction over the cell of each k-point. The gap then settles faster with the grid: for silicon with HSE06 it is 1.327 eV on 4 × 4 × 4 and 1.314 eV on 6 × 6 × 6 k-points.
- The bands between these momenta come from the full exact exchange, not from an interpolation of energies. Every run compares it with the exact values on the grid and shows the error, which is usually below 0.5 meV.
- On one core, bands and density of states took 71 seconds for silicon with PBE0 on 4 × 4 × 4 k-points, and 50 seconds for MgO with HSE06 on 3 × 3 × 3.
- HSE06 is not quite the same in all programs. Quantum ESPRESSO takes the exchange of PBE from its formula, this engine and GPAW take it from the exchange hole on which HSE06 is built. For silicon that shifts the total energy by 44 meV per atom.
- B3LYP exists in two versions, which differ in the correlation of the electron gas. Studio uses that of the Gaussian program everywhere.

## How fast it is

Ground state, bands along a path and a mesh through the whole zone, on one core:

| Crystal | Momenta | Built-in engine | Quantum ESPRESSO |
|---|---|---|---|
| Si | 1,060 | 17 s | 620 s |
| GaAs | 970 | 65 s | 810 s |
| MgO | 2,170 | 20 s | 390 s |
| Al | 2,300 | 15 s | 300 s |

The times of Quantum ESPRESSO follow from its ground state and 100 of these momenta. The ground state alone, with forces, takes the two programs about equally long on one core. On several cores the engine divides the momenta among processes of their own. On four cores, with the same files, cutoffs, momenta and accuracy, and including the start of the programs:

| Crystal | Atoms in the cell | Built-in engine | Quantum ESPRESSO |
|---|---|---|---|
| Si | 2 | 1.8 s | 3.9 s |
| MgO | 2 | 1.8 s | 4.3 s |
| Al | 1 | 2.3 s | 2.8 s |
| GaAs | 2 | 7.2 s | 9.6 s |
| GaN | 4 | 11 s | 13 s |
| AlAs, one atom moved | 16 | 71 s | 139 s |

The total energies agree to 0.001 meV per atom.

The states of a crystal with an inversion centre are real functions, which halves the arithmetic. Without a centre that still holds at some momenta, such as zero, where a state and its mirror image in time are the same. The engine then computes with cosines and sines instead of plane waves. This matters most in large cells with few momenta: one displacement in a vibration run of AlAs took 50 instead of 111 seconds, with the same energy to a millionth of an eV.

When atoms move or a cell changes in small steps, the engine learns from the last eight arrangements. It predicts the electron density and the states of the next one, and it knows from the earlier cycles how the electrons answer to a change. In motion at 600 K, one solution of the electrons per step is then enough where five or six were needed. At equal accuracy a step takes 1.3 instead of 3.2 seconds for 8 atoms of silicon, and 1.5 instead of 4.4 seconds for 8 atoms of MgO. Relaxations, elastic constants and energies against the volume gain a quarter to a half. Vibrations gain little, because each displacement starts afresh from the crystal at rest.

While atoms are still on their way to rest, the engine computes their forces only as exactly as the next step needs them, to about 5 percent. Once they have arrived, it computes everything in full. In ten relaxations of silicon, aluminium, MgO, TiO₂, water and three surfaces this saved between a tenth and a third of the time. The atoms came to rest within 0.002 Å of the same places.

A very large cell or a molecule has only one or two momenta. The engine then divides the work on each of them among the cores. One ground state with forces:

| Cell | Cores | Built-in engine | Quantum ESPRESSO |
|---|---|---|---|
| 64 atoms of silicon | 1 | 37 s | 41 s |
| 64 atoms of silicon | 4 | 16 s | 13 s |
| 128 atoms of silicon | 4 | 100 s | 102 s |
| 54 atoms of MgO | 1 | 71 s | 71 s |
| 54 atoms of MgO | 4 | 30 s | 26 s |
| Benzene | 4 | 11 s | 8 s |

The total energies agree to 0.01 meV per atom. If memory gets short, the engine keeps less and computes it again when it is needed, which costs a few per cent of the time.

## Magnets

With the switch *Magnetic* on, electrons with spin up and with spin down have densities, potentials and bands of their own. Where the moments alternate and a shift or an inversion exchanges them, the bands of both directions are the same, and the engine computes them once. The same input in Quantum ESPRESSO, with the same files, cutoffs and momenta (moments: the size of all in the cell together, in Bohr magnetons; coarse grids, for comparison only):

| Material | Energy per atom, difference | Moments, built-in engine | Moments, Quantum ESPRESSO |
|---|---|---|---|
| Iron, two atoms, one displaced | −0.03 meV | 4.56 | 4.56 |
| Nickel | −0.04 meV | 0.65 | 0.65 |
| Chromium, antiferromagnet | −0.02 meV | 1.19 | 1.19 |
| MnO, antiferromagnet | −0.02 meV | 9.05 | 9.05 |
| NiO, antiferromagnet | −0.02 meV | 2.84 | 2.84 |
| NiO with U = 5 eV | −0.02 meV | 3.40 | 3.40 |
| Oxygen molecule | −0.01 meV | 2.05 | 2.05 |
| Oxygen molecule, PBE0 | −0.01 meV | 2.09 | 2.09 |

The page shows the moment of every atom. No program can say sharply where one atom ends and the next begins: the engine shares out the electrons in the ratio of free atoms (Hirshfeld), GPAW counts those in a sphere around the nucleus. The moments of single atoms therefore differ by some hundredths to a tenth of a Bohr magneton between programs, that of the whole cell does not.

**Iron needs care.** With PBE its moment grows quickly with the volume just where the crystal is at rest. The energy curve bends there, so the bulk modulus depends on the volumes that you choose. The pseudopotential file matters as well. At a lattice constant of 2.866 Å the curvature of the energy gives 98 GPa with the PseudoDojo file and 168 GPa with GPAW; half a cubic Ångström further out GPAW too falls to 108 GPa. The page of an energy-volume run shows how the moments change along the curve.

## What it cannot do

- Moments that point in any direction, and spin-orbit coupling in a magnet. All moments lie along one line, up or down.
- Optics, transport, Berry curvature and topology of a magnet.
- No excitons. Use GPAW for these.
- It uses the cores of one computer only. The other programs can also run on several computers of a cluster at once.
`,
  },
  {
    id: 'gaps',
    group: 'Choosing methods',
    title: 'Band gaps',
    text: `
With LDA and PBE the gap comes out 30 to 100 % too small. Germanium and InSb even turn into metals. This is not a mistake in your settings and more k-points will not fix it.

The reason: the exact potential jumps by a constant when one electron is added, and simple functionals have no such jump.

## What helps

- **TB09** (modified Becke-Johnson): a potential fitted to gaps. Costs little more than PBE. Typical error 0.1 to 0.2 eV. It has no energy, so it cannot relax structures, and it often fails to settle when the cell contains empty space, as for a single layer.
- **HSE06**: a quarter of exact exchange at short distance. Typical error 0.2 to 0.3 eV. Works for energies, structures and defects too.
- **GLLB-SC**: estimates the jump explicitly. Quick, uneven quality.
- **GW**: computes the energy it takes to add or remove one electron, instead of fitting it. Typical error 0.1 to 0.3 eV, no parameter. A hundred times the cost of PBE, so for small cells. It needs its own test of k-points, cutoff and empty bands; Studio extrapolates the last two.
- **Scissor**: keep the PBE bands and shift the empty ones up to the measured gap. Fine for optical spectra and rates.

## Before comparing with experiment

- Include **spin-orbit coupling** for anything heavier than about Se. It lowers the gap of GaAs by 0.1 eV and that of PbTe by 0.65 eV.
- Use the **measured lattice constant**. An error of 1 % in the cell edge moves the gap by 0.05 eV in silicon and by about 0.25 eV in GaAs.
- Compare with the gap at **low temperature**. At 300 K gaps are 0.05 to 0.1 eV smaller.
- An optical gap is smaller than the fundamental gap by the exciton binding energy: millielectronvolts in GaAs, 0.5 eV and more in organic crystals.
- A gap on a coarse k-point grid can miss the true band edges. Use the band structure.
`,
  },
  {
    id: 'heavy',
    group: 'Choosing methods',
    title: 'Heavy, magnetic and correlated materials',
    text: `
## Spin-orbit coupling

Near a heavy nucleus electrons move at a sizeable fraction of the speed of light. Their spin then couples to their motion and bands split: by 0.04 eV in silicon, 0.3 eV in germanium, 0.8 eV in tellurides and more than 1 eV in lead compounds. In [lead telluride](#/sheet/example-pbte) it takes the gap from 0.74 eV to 0.10 eV. Turn it on for everything with Sb, Te, Hg, Tl, Pb or Bi. It can even swap the order of the bands and make a [topological insulator](#/guide/topology).

You can compute without it, with it, or both. In GPAW and the built-in engine one run of the band structure shows both. In Quantum ESPRESSO they are two runs, and **Both, to compare** under Method starts them together. For heavy elements it also changes lattice constants and vibrations, which Quantum ESPRESSO and the built-in engine include, and superconductivity, which only Quantum ESPRESSO includes here.

GPAW adds the coupling after the self-consistent run; Studio uses its regular (ZORA) form. We compared this with fully relativistic Quantum ESPRESSO for nine compounds: the gaps agree to about 0.05 eV. The default form in GPAW is off by up to 0.5 eV for lead.

## Magnetism

Tick "magnetic" for Fe, Co, Ni, Mn, Cr and rare earths, and for anything with an odd number of electrons per cell. The calculation starts from moments that all point the same way. Many materials prefer another pattern: the goal [Magnetic order](#/guide/magnets) compares several. Moments can vanish while atoms move, and they do not come back by themselves, because every step continues from the electrons of the last one. Where all have vanished at the end, Studio starts once more with moments and goes on from there if the energy is lower.

Molecules such as O2, NO and radicals have unpaired electrons. Studio knows their number for the molecules it ships, and assumes one for any other molecule with an odd number of electrons.

## Crowded d and f shells

In NiO, CoO or many rare-earth compounds simple functionals smear the electrons over too many orbitals and predict a metal. A Hubbard U of a few eV pushes them back onto their atoms. U depends on the compound and the program; take it from a paper that did the same or see how the result changes over a range.
`,
  },
  {
    id: 'structures',
    group: 'Materials',
    title: 'Structures and where to get them',
    text: `
A result can never be better than the structure it started from.

- **Library**: common semiconductors, insulators, metals, layered and organic crystals, zeolites and MOFs with measured structures.
- **Online databases**: the button on the [Materials](#/materials) page searches many databases at once through the OPTIMADE standard. Computed databases hold relaxed structures, whose cell carries the error of their functional.
- **Your own**: paste or drop a CIF, POSCAR, XYZ or Quantum ESPRESSO file.

## Only the formula is known

Choose *Add a material* and type the formula. Studio looks through every structure type it knows with the same ratio of elements, puts in your elements where the most similar ones sat, and scales the cell to the room the atoms need. **Relax and compare** then ranks them by energy.

We tested this by hiding known compounds from it, 304 in all: the true structure type came first for 84 % and was among the first three for 96 %.

- The lowest energy wins **among the types that were tried**. A type nobody has listed cannot be found this way.
- Differences below about 20 meV per atom are smaller than the error of the functional.
- Lowest among the candidates does not mean stable: the compound may still fall apart into others. The calculation *Stability* tests that for the winner.

If you know the space group and the positions from a paper, enter those instead. The other data, such as the gap, are optional: Studio works them out or asks.

## Relax or not?

- Measured structure and you want electronic properties: **do not relax the cell**. Positions may be relaxed.
- Computed or guessed structure, strain, defects, surfaces: **relax**.
- Phonons and elastic constants: **always** relax with the same functional first. Leftover stress gives false unstable modes.

## Which cell?

The primitive cell is the smallest and fastest. The conventional cell is the familiar cube. Studio computes in the primitive cell unless you build a surface, an interface or a defect.

Rhombohedral crystals such as Bi₂Se₃ have a primitive cell of three long vectors that almost point the same way. Studio hands Quantum ESPRESSO shorter vectors of the same lattice, which is three to four times faster, and turns the results back. The input files show the short vectors, everything on the pages the usual ones.

## Almost symmetric

Databases and relaxations often return a crystal that misses its real symmetry by a hundredth of an ångström. A run then takes longer, levels that belong together split, and a crystal with a centre can look polar. Studio points this out and offers the symmetric crystal: every atom moves to the average of its equivalents. Decline if the small difference is what you want to study, as in a ferroelectric.

## Organic crystals and MOFs

- Use a functional with van der Waals attraction. Without it molecular crystals fall apart: the cell can grow by 20 %.
- Measured structures often have hydrogen atoms too close to carbon, because X-rays see the shifted electron cloud. Relax at least the positions.
- MOF files may contain solvent or disordered atoms that must be removed. Studio warns about atoms that overlap.
- The bands are narrow and few k-points are enough, but the cells are large. The run-time estimate tells you what to expect.
`,
  },
  {
    id: 'interfaces',
    group: 'Materials',
    title: 'Surfaces and interfaces',
    text: `
## Surfaces

A slab of material with empty space on both sides gives a common zero of energy: the vacuum. The **ionisation potential** is the distance from the vacuum down to the filled bands, the **electron affinity** the distance to the empty ones. Cut bonds create states in the gap; the option to cap them with hydrogen removes these states.

Comparing two materials by their distance to vacuum (Anderson's rule) is quick and often wrong by several tenths of an eV, because a real contact has its own dipole.

## Interfaces

The [Interfaces](#/interfaces) page looks for a common cell of two crystals, builds the stack and computes the **band offset** from the electric potential across the junction.

- **Straddling (type I)**: both edges of one material lie inside the gap of the other. Electrons and holes collect in the same place. Good for light emitters.
- **Staggered (type II)**: electrons go one way, holes the other. Good for separating charges.
- **Broken (type III)**: the filled band of one overlaps the empty band of the other.

## What to watch

- **Strain**: the smaller of the two lattices is stretched. Below 1 % it hardly matters, above 4 % the offset belongs to a strained film.
- **Thickness**: both sides must be thick enough to look like bulk in the middle. The page of the result says how flat the potential is there.
- **Polar surfaces**: (001) and (111) contacts between compounds carry net charge. The non-polar (110) surface avoids this.
- **Gaps**: PBE gaps are too small, so quote the valence offset and add measured gaps for the conduction side.
`,
  },
  {
    id: 'doping',
    group: 'Materials',
    title: 'Defects and doping',
    text: `
A phosphorus atom in silicon has one electron more than it needs. That electron is held so weakly that room temperature sets it free: phosphorus is a shallow donor. Boron has one too few and takes an electron from the filled bands: a shallow acceptor. Other impurities bind electrons deep in the gap and act as traps.

The [Defects](#/defects) page places one impurity in a supercell and computes it in several **charge states**. The energy of each depends on where the Fermi level sits:

$ E_f(q) = E_defect(q) − E_host − Σ nᵢ μᵢ + q (E_v + E_F) + E_correction

Where two lines cross, the defect changes its charge. That crossing is its level.

## How far to trust it

- **Size**: compare two supercells. For shallow donors the electron cloud is tens of ångström wide and never fits; the level then comes out a few hundredths of an eV off. In a 64-atom cell we find 0.065 eV for Si:P (measured 0.045 eV).
- **Deep levels** need a hybrid functional, because PBE puts the band edges in the wrong place.
- **Formation energy** depends on how the crystal was grown (the chemical potentials μ). The levels do not.

The number of free carriers at a given temperature follows from the level depths, the masses and the doping: see the calculator at the bottom of the Defects page.
`,
  },
  {
    id: 'bonds',
    group: 'Properties',
    title: 'Bonds and charges',
    text: `
Any ground state from GPAW, Quantum ESPRESSO or the built-in engine shows this under **Bonds and charges**. No extra calculation is needed.

## Where electrons went

The picture is the density of the crystal minus that of the same atoms standing side by side without bonding. Electrons gather in the blue places and leave the orange ones. Blue between two atoms is a covalent bond. Blue around one atom and orange around its neighbour means that one took electrons from the other.

## What is the charge of an atom?

There is no single answer, because electrons of a crystal do not carry the name of an atom. Studio gives two common ones:

- **Bader**: space is cut along the valleys of the density, so each atom gets a body of its own. *The space of one atom* shows it.
- **Hirshfeld**: every point is shared among the atoms in the ratio of their free densities. These charges are several times smaller.

| | Bader | Hirshfeld |
| --- | --- | --- |
| Mg in MgO | +1.71 | +0.34 |
| Li in LiF | +0.90 | +0.18 |
| Ga in GaN | +1.58 | +0.36 |
| Mo in MoS2 | +1.18 | +0.22 |
| Si in silicon | 0 | 0 |

(PBE. GPAW and Quantum ESPRESSO agree within 0.02 in both columns.)

Neither is the oxidation number: magnesium in MgO counts as +2, and no way of dividing electrons gives exactly that. Compare charges of one kind only. A trend between two materials says more than a single number.

## What kind of bond?

*Electron pairs* draws the electron localisation function. It asks how strongly an electron keeps others of the same spin away. **1** is a perfect pair, **0.5** the even electron gas of a simple metal, and near **0** there is hardly an electron to share. *Along a bond* reads it where two atoms meet:

| Where the atoms meet | What it means | Example |
| --- | --- | --- |
| above 0.7 | covalent: a shared pair | Si 0.95 |
| 0.2 to 0.7, one atom charged | polar covalent | GaAs 0.57 |
| below 0.2, atoms charged | ionic | MgO 0.06 |
| 0.2 to 0.7 in a metal | metallic | Al 0.6, Cu 0.2 |

The limits are a convention, and real bonds pass smoothly from one kind into the next.

## Settings that matter

- Charges settle quickly: the *quick* settings are good to about 0.02 electrons.
- They depend little on the functional, but a gap that is wrongly closed changes them.
- The inner shells are frozen or left out. Studio adds those of free atoms when it looks for the borders, as is usual.
`,
  },
  {
    id: 'optics',
    group: 'Properties',
    title: 'Light, loss and excitations',
    text: `
The dielectric function ε(q, ω) says how the electrons rearrange when a field of wavelength 2π/q and frequency ω acts on them. Its imaginary part is absorption of light. The **loss function** Im(−1/ε) is the energy lost by a passing charge; its big peak is the plasmon, where all outer electrons swing together.

## Levels of theory

- **RPA**: electrons react to the average field only. Good for loss functions, plasmons and scattering rates.
- **TDDFT with the local kernel (ALDA)**: adds exchange and correlation between the moving electrons. Improves loss at larger momentum. For crystals it does not create excitons.
- **Long-range kernels (LR, bootstrap)**: add the term −α/q² that ALDA lacks. They repair the first absorption peak of semiconductors at almost no cost.
- **Bethe-Salpeter equation (BSE)**: treats the bound electron-hole pair explicitly. The best answer for excitons in insulators and organic crystals, and by far the slowest.

## Which program

- **Built-in engine**: light in the RPA, with every functional it has, hybrids and spin-orbit coupling included. It sums over a much finer mesh of momenta than the ground state needs, so spectra come out smooth. Quickest for crystals with a few atoms. [How well it agrees with others](#/guide/builtin).
- **GPAW**: everything else: TB09, long-range kernels, excitons, molecules.

**Local fields**: light polarises the bonds more than the space between them, and this uneven answer weakens the whole. It has to be described with waves fine enough: at 50 eV the constant of silicon came out 3 % too large, at 100 eV it had settled. Studio takes 100 eV for this calculation. Runs from before 25 December 2026 took 50 eV.

## Excitons

An electron that light has lifted across the gap leaves a hole behind, and the two attract each other. If they hold on, the pair has less energy than the gap, and light is absorbed below it. The difference is the **binding energy**: 0.015 eV in silicon, 0.5 eV in a single layer of MoS2, 1.5 to 2 eV in LiF.

There are two ways to it:

- **Tools, Excitons and dopants**: from the masses of electron and hole and the dielectric constant, in a second. Right when the pair is much larger than the distance between atoms: silicon, GaAs, single layers.
- **Excitations with the kernel BSE**: solves for the pairs in the real crystal. It lists every pair with its energy, size, the bands it is made of, and whether light can make it (**bright**) or not (**dark**). Needed for small, strongly bound pairs: LiF, NaCl, organic crystals.

The k-points are a box for the pair. A strongly bound pair is small and fits into 6 × 6 × 6 points; one of GaAs is 100 Å wide and does not fit into anything you can afford. Studio compares both sizes and warns. Set the measured gap as the target gap: the pairs move with it.

## Molecules and organic crystals

For a single molecule TDDFT gives a list of **excited states** with their strengths. A bright state shows up in the absorption spectrum, a dark one does not. Local functionals put charge-transfer states too low, sometimes by more than 1 eV; states with large overlap between hole and electron are good to 0.2 to 0.4 eV.

In an organic crystal the molecules couple weakly, so the molecular states survive, shift by some tenths of an eV and split. Because the molecules are lined up, absorption and dark-matter scattering depend on direction. Aromatic crystals such as anthracene and stilbene have been proposed as detectors for this reason: [Blanco, Collar, Kahn and Lillard, 2019](https://arxiv.org/abs/1912.02822) and [Blanco, Kahn, Lillard and McDermott, 2021](https://arxiv.org/abs/2103.08601).

## Practical points

- Use a dense k-point grid. Repeat with a denser one and compare.
- The **f-sum rule** counts the electrons that respond. Studio reports how many percent it finds; well below 100 % means too few empty bands or too low a maximum energy.
- **Broadening** rounds every feature and puts a tail inside the gap. Do not read numbers in the first few tenths of an eV above threshold without reducing it.
`,
  },
  {
    id: 'plasmons',
    group: 'Properties',
    title: 'Plasmons',
    text: `
Push all outer electrons of a crystal to one side and they leave bare nuclei behind. The charge pulls them back, they overshoot, and the whole cloud swings. This is a **plasmon**. In most solids it needs 10 to 30 eV, far more than the gap, because every outer electron takes part:

$ E² = 4π n e² ħ² / m

n is the number of electrons per volume. Four per atom in silicon give 16.6 eV; measured are 16.7 eV.

## Is the peak a plasmon?

Not every peak of the loss function is one. A swing of its own needs no push, and that is possible where the dielectric function passes **through zero**. Studio looks for the zero next to each peak. A peak without one means that electrons are lifted one by one.

## At growing momentum

- The energy rises: E(q) = E(0) + A ħ²q²/m, with A near 0.4 in simple metals. In graphite or MoS2 it depends on the direction.
- At some momentum, 2 to 4 keV in most solids, a single electron can take the same energy and momentum. The swing then **breaks up** into single electrons. On the page the points turn grey.

The question "Plasmons" computes this along the two shortest directions that differ. It needs a dense k-point grid: the momenta are the steps of that grid.

## Other shapes

The same electrons swing more slowly where fields can leak out:

| Shape | Condition | Free electrons | Aluminium |
|---|---|---|---|
| Inside the crystal | ε = 0 | E | 15 eV |
| Flat surface | ε = −1 | E/√2 | 10.3 eV |
| Small sphere | ε = −2 | E/√3 | 8.7 eV (theory) |

These follow from the dielectric function of the crystal. The surroundings change them: enter the dielectric constant of glass or water on the page and see. A **single layer** has no plasmon energy of its own at long wavelength; in a metallic layer the energy grows with the square root of the momentum.

## Doped semiconductors

A few added carriers swing too, at some tens of meV: E² = 4π n e² ħ² / (m ε∞). The Toolbox has a calculator. In polar crystals such as GaAs this swing mixes with the vibration of the ions.

## Dark matter

To excite a plasmon a particle has to hand over energy E and momentum q together, and it can only do so if its speed is at least E/q. The fastest dark matter of the halo moves at 0.0026 c. For 16 eV it must hand over more than 6 keV of momentum, and there the plasmon has long broken up. So halo dark matter does **not** make plasmons in ordinary solids at rest; it sees the single electrons, which the loss function at large momentum describes. Two exceptions:

- Particles that move faster, for example those that the Sun has scattered.
- Doped semiconductors, whose carriers are slower than the halo.

When a nucleus is hit, the kick can also shake a plasmon loose: this is part of the Migdal effect in the Rate Lab.

## Limits

- RPA and ALDA miss the broadening by collisions between electrons. Computed lines are often narrower than measured ones.
- Steps of a coarse k-point grid look like structure. Repeat with a denser grid.
- The surface here is a sharp edge of the bulk. Real surfaces shift the energy by some tenths of an eV at larger momentum.
`,
  },
  {
    id: 'edges',
    group: 'Properties',
    title: 'Edges, surfaces and ribbons',
    text: `
A crystal has to end somewhere, and there the rules change. An atom at the rim misses neighbours, so electrons can live there that have no place inside. Some of these **edge states** carry current along the rim. Making use of them is called edgetronics.

The question "Edges and surfaces" computes the crystal once and then cuts it as you like: along any plane, or along any line for a single layer. Changing the cut takes seconds.

## What you see

- **The picture**: states on the outermost row by energy and momentum. Between the dashed lines the inside has no states. What crosses there lives only at the rim. This is what photoemission (ARPES) shows of a surface.
- **Bands of a ribbon**: every state of a strip, marked where it sits on one of the two rims.
- **How much current**: an ideal ribbon conducts in steps. Every band that crosses the Fermi level adds e²/h, or 2e²/h when both spins share it.
- **Reach inwards**: a state at the rim fades over some distance. Two rims closer together than a few times this length feel each other.

## Which cut

The same layer behaves differently along different edges. In graphene and other honeycombs:

| Edge | Shape | Graphene |
|---|---|---|
| Zigzag | every edge atom belongs to the same half of the lattice | a flat band at the Fermi level, on the edge only |
| Armchair | pairs from both halves | no edge states; every third width has almost no gap |

A surface is named by its Miller indices. If the planes of atoms are not evenly spaced, the crystal can open at more than one place: under **Another cut** you choose between which atoms. Crystals made of layers open between the layers.

## Protected or not

Ordinary edge states depend on what is attached to the edge: hydrogen can remove them. In a **topological insulator** they cannot be removed. There the states of a rim run from the filled to the empty bands and cross the gap an **odd** number of times, and electrons of opposite spin run in opposite directions. As long as nothing is magnetic, an electron that hits a defect cannot turn round.

Studio counts the crossings and says yes, no or not decided. This needs spin-orbit coupling, so Quantum ESPRESSO, and a gap. The question "Topological class" gives the same answer from the inside of the crystal; the two should agree.

## What is left out

- Atoms at the rim stay where they are inside, and nothing is attached to them. Real edges relax and bind hydrogen or oxygen. A real ribbon, below, includes that.
- A flat band at the Fermi level tends to become magnetic, as at zigzag edges of graphene. The cut does not know about this; a real ribbon does.
- The conductance is the best case: no defects, no vibrations, ideal contacts.

## A real ribbon

The question "Ribbon of a layer" (page Interfaces, **A ribbon**) computes the strip itself. You choose the edge and the number of rows; Studio puts hydrogen on the cut bonds, lets the atoms move, and tells three things:

- **The price of an edge**: the energy of the ribbon less that of the same amount of endless layer and hydrogen gas, for each Å of edge. The edge with the lower price is the one that grows or tears more easily.
- **Whether the edges are magnetic**: a flat band full of electrons at one energy can save energy by lining up their spins. Studio tries both edges pointing the same way, opposite ways, and no moments at all, and keeps the lowest. In zigzag graphene the flat band covers a third of all momenta with one electron each, so an edge of a wide ribbon holds up to 1/3 μB for every 2.46 Å; a narrow one holds less.
- **The gap of this width**: narrow ribbons have wider gaps, and edges that move or turn magnetic change them.

| Ribbon of graphene | Edges | What to expect with PBE |
|---|---|---|
| Zigzag, 8 rows | magnetic, opposite to each other | a gap of a few tenths of an eV that would be zero without the moments |
| Armchair | not magnetic | gaps in three families: with 3p or 3p+1 rows wide, with 3p+2 rows small |

Compare several widths before you draw a conclusion: the two edges of a narrow ribbon feel each other. If they end in different elements, charge can flow from one to the other, and the gap keeps shrinking as the ribbon grows.

Moments along an edge keep their order only over a short stretch at room temperature, because a single line of them has too few neighbours to hold it.

## How it works

The bands are turned into a model of atomic orbitals with Wannier functions. Half a crystal is then built up from its layers by doubling them again and again until the end of the stack is out of reach ([López Sancho et al., 1985](https://doi.org/10.1088/0305-4608/15/4/009)). The page says how well the model repeats the DFT bands; if the error is above 50 meV, take a denser grid for the orbitals.
`,
  },
  {
    id: 'dots',
    group: 'Properties',
    title: 'Quantum dots and films of them',
    text: `
A quantum dot is a crystal so small that an electron feels its ends. It is squeezed in all three directions and answers with a wider gap: the smaller the dot, the bluer the light it takes up and gives off. The same crystal covers a range of colours, chosen by size alone.

You build one on the page Interfaces, **Quantum dots**: choose the crystal, set the width, and place the dot alone or in a film. Everything else has a suggestion.

## What you see

- **How far the size opens the gap**: the gap of the dot against that of the crystal it was cut from, both with the same settings. The errors of a functional are much alike in the two, so the difference is worth more than either number.
- **How it is shared**: electrons are pushed up, holes down. The two calculations are lined up through the electrostatic potential at the atoms inside.
- **Which states sit on the surface**: every level, with the part of it that lives on the outer atoms. A level inside the dot moves with its size. A level on the surface is a **trap**: it depends on what the surface is closed with.
- **Light**: what a single dot absorbs. A dot can be dark at its gap, when the step across it does not couple to light.
- **Bands of a film**: electrons that stay on their dot have flat bands. Where dots touch, electrons hop to the neighbour and the band gets a width.

$ width = 8 t  (square film),  9 t  (hexagonal film)

Here t is the energy with which an electron hops from one dot to the next, if a single level of each dot makes the band. The film conducts like a crystal of artificial atoms when this width is larger than the disorder between dots and the cost of putting a second electron on a dot (tenths of an eV for the smallest). Otherwise electrons move by single hops.

## Closing the surface

Every atom at the surface has lost neighbours. Left alone, the cut bonds make levels in the middle of the gap.

| Crystal | What Studio puts there | Why |
|---|---|---|
| Si, Ge, C | hydrogen on every cut bond | each bond holds two electrons, one from each side |
| CdSe, InP | hydrogen on the anions, chlorine on the metal atoms | as many as it takes to make the charges add up |
| PbS, PbSe | chlorine or hydrogen only where lead and sulfur are not in balance | atoms of rock salt hold whole charges, so an even dot closes itself |

You can choose another element, or nothing. The page warns when the electrons do not add up: the levels in the gap are then an effect of the counting. In the laboratory long molecules cover the surface. Hydrogen or a halogen stands for the atom with which they hold on.

An odd number of electrons leaves one without a partner, and flakes of graphene can have several although their number is even: then the dot is magnetic, and Studio treats both spin directions.

**Heavy elements such as lead:** keep **Spin-orbit coupling** switched on. It lowers the gap of an 0.8 nm PbS dot by 0.7 eV. Levels, light, steps at finite momentum and the bands of a film are then all computed with it.

## Which size

| Atoms | On four cores | Levels with |
|---|---|---|
| 26 (Si₁₀H₁₆, 0.7 nm) | a few minutes | plane waves |
| 65 (Si₂₉H₃₆, 1.1 nm) | about a quarter of an hour | plane waves |
| 130 to 400 (1.5 to 2.6 nm) | hours | atomic orbitals |

**Atomic orbitals** need a fraction of the time. In silicon dots of about 30 atoms they put the gap 0.2 eV too high, in smaller ones more: high levels reach far into the empty space, where no orbital is. The atoms are moved with orbitals in every case; the levels then come from plane waves for up to 130 atoms. Hybrids and meta-GGAs work with plane waves only and take much longer.

## What dark matter does to a dot

Turn on **Steps at finite momentum** under **Options** before you start the run of a single dot. The run then works out how readily every filled level gives an electron to every empty one when a particle hands over the momentum q:

$ W(q, E) = (4π² e² / (q² V)) Σ |<f| exp(iqr) |i>|² δ(E − ΔE) / ε(q)²

V is the volume of the dot and ΔE the step from level i to level f. The result page shows this as a map, with the border of what dark matter can reach, and the **Rate Lab** takes the run like any crystal. Three things to know:

- The other electrons weaken the push. This is the factor ε(q), a model with the dielectric constant of the crystal. A small dot screens less than that, so the rates come out too low rather than too high.
- The levels end at some energy. Above it one oscillator stands for the dot, and the Rate Lab says how much of a rate rests on it. More empty levels move the border up.
- Rates are per kilogram of dots. Ligands and empty space of a real film add weight, not events at low energy.

Checked with Si₁₀H₁₆ against bulk silicon at the same cross section: the same rate per kilogram at 10 MeV within 6 %, and a seventh of it at 2 MeV, where the wider gap of the dot closes the door. Those numbers are for a heavy mediator, and plane waves and atomic orbitals then agree within 15 % from 5 MeV up.

## Wider dots

A silicon dot of 4 nm has about 1,700 atoms, too many for a calculation of this kind on a workstation. One small dot leads there all the same: open **Wider dots** on its result page.

An electron locked up in a ball has a momentum that the width sets, and nothing else:

$ k = 2π / (d + 2 s)

Here d is the width of the dot, and s the distance by which electrons reach past the outer atoms. What this momentum costs is read from the bands of the crystal, averaged over 26 directions around both band edges. The run computes them along with everything else. One number is missing, s, and the gap of the computed dot gives it. For a flake of a layered crystal the ball is a disc, and 2π becomes 4.81.

It is a model, so here is how it does. Silicon dots, each computed, and then predicted from the one with 29 atoms:

| Dot | Width | Computed | Predicted |
|---|---|---|---|
| Si₂₉H₃₆ | 1.04 nm | 3.77 eV | start |
| Si₃₅H₃₆ | 1.10 nm | 3.75 eV | 3.56 eV |
| Si₅₉H₆₀ | 1.31 nm | 3.13 eV | 3.05 eV |
| Si₈₇H₇₆ | 1.49 nm | 2.75 eV | 2.71 eV |

All with PBE, atomic orbitals and the atoms where the cut left them; the gap of the crystal is then 0.65 eV. Small dots differ from the smooth curve by up to 0.2 eV because their shape changes with every shell of atoms. At 3 nm it no longer matters which of the four one starts from: they give 1.48 to 1.50 eV.

- Start from a dot of 30 atoms or more, and from two different ones if the result matters.
- The model knows levels inside the dot only. Traps on the surface do not follow it.
- Some dots do not behave like a box at all. In bare lead sulfide dots of 0.7 and 1.2 nm the gap opens by 2.19 and 1.25 eV, where the box asks for 3.6 and 3.3 eV. Studio then leaves the curve out and says so.
- It follows the lowest valley of the bands. Where another one lies little higher, as in GaAs, a small dot can prefer that one, and the curve is then too high.

## What is left out

- **The attraction between an electron and the hole it leaves.** It pulls the first line of absorption below the gap, the more so the smaller the dot: by tenths of an eV in dots of a few nanometres, and by more in the smallest.
- **The gap itself is too small with PBE.** HSE06 is better and takes many times longer.
- **Long molecules on the surface, a mixture of sizes, solvents.** One dot, repeated without disorder.
`,
  },
  {
    id: 'berry',
    group: 'Properties',
    title: 'Curvature, spin and Hall effects',
    text: `
Push an electron with an electric field and it moves along the field. In some crystals it also drifts **sideways**, without any magnet nearby. What pushes it is the **Berry curvature** of its band.

## Where it comes from

The state of an electron changes shape as its momentum changes. Take it around a small loop of momenta and back: it may return slightly turned, like an arrow carried around on a globe. The turn per area of the loop is the curvature Ω. In a field E the electron then has a second velocity

$ v = (e/ħ) E × Ω

1 Å² gives about 15 m/s in a field of 1 V per micrometre.

Large curvature needs a filled and an empty band close to each other: it grows roughly as one over the gap squared.

## When there is none

| Crystal | Curvature |
|---|---|
| looks the same through a point (inversion), not magnetic | zero everywhere: silicon, copper, bulk MoS₂ |
| no inversion, not magnetic | opposite at k and −k: adds up to zero, but each valley has its own: a single layer of MoS₂, GaAs, tellurium |
| magnetic | need not add up to zero: a Hall current without a magnetic field |

Studio says so on the page if symmetry forbids it.

## What you see

- **The bands in 3D**, coloured by curvature: electrons of orange and blue regions drift to opposite sides.
- **Spin**: with spin-orbit coupling and without inversion every band splits into two with opposite spins. The arrows show where they point. In the middle of a single layer they stand up or down; at a surface they lie flat and circle around the centre. That is the **Rashba effect**, and its strength is given in eV Å.
- **Light that turns**: in a layer, light of one sense can lift electrons in one valley only. The table lists it for the corners of the zone.
- **Spin Hall conductivity**: a field sends opposite spins to opposite sides. Spin flows across, charge does not. Heavy metals such as platinum are used for this.

## What to choose

- **Spin-orbit coupling on**.
- The curvature is only as good as the gap. PBE gaps are too small, so curvature comes out too large.

## Which program

| | Built-in engine | Quantum ESPRESSO | GPAW |
|---|---|---|---|
| Spin | yes | yes | no |
| Hybrid functionals | yes | no | yes |
| Between the exact momenta | the exact matrix of the crystal, expanded around the nearest one | Wannier functions | Wannier functions |
| What to refine | distance of the exact momenta | grid for the orbitals | grid for the orbitals |

For a single layer of MoS₂ the built-in engine agrees with the change of the exact states around a small loop to 0.5 %. Wannier functions on a 6 × 6 grid give 4 to 11 % more.

The spin Hall conductivity needs all empty bands. The built-in engine takes them all into account; Wannier functions stop after a few. In the gap of an insulator large contributions cancel, and what remains is mostly the error of stopping: MoS₂ goes from −5 to 0.2 (ħ/e) S/cm between 28 bands and all of them.

The sign is the usual one: positive for platinum.

## What is left out

- Magnetic crystals are not set up yet, so the Hall effect of a ferromagnet is missing here.
- Real Hall currents also have a part from electrons that scatter at impurities. Only the part of the perfect crystal is computed.
`,
  },
  {
    id: 'phonons',
    group: 'Properties',
    title: 'Vibrations',
    text: `
Push one atom slightly and all others feel a force. From these forces follow the vibration energies at every wavelength: the phonon bands. The three lowest branches start at zero and are sound; the others are optical.

## Two ways to compute them

- **Displaced atoms** ("Phonons"): moves atoms in a supercell and reads the forces. Works with every functional that has forces.
- **Perturbation theory** ("DFPT"): computes the response directly in the small cell. Also gives the reaction to an electric field: Born charges, infrared strengths and the static dielectric constant. Quantum ESPRESSO, LDA and GGA only.

In a polar crystal such as GaAs or BN the longitudinal vibration carries an electric field and lies higher than the transverse one. Only DFPT gives you this splitting here. It matters for dark photons, which couple to exactly that mode.

## Reading the result

- **Negative (imaginary) energies**: pushing the atoms lowers the energy, so the structure wants to change. Real for many perovskites at zero temperature; often a sign of poor convergence or an unrelaxed cell.
- Tiny negative values next to Γ are numerical noise of the acoustic branches.
- The **slope** at Γ is the sound speed. Compare it with the one from the elastic constants: two independent routes to the same number.

## How large the supercell must be

The push of one atom must have died out where the repeated cell begins again. Highest frequencies come out right even in a small cell, sound does not. Silicon with PBEsol:

| Repeats | Atoms | Slow sound (m/s) | Highest energy (meV) |
| 2 × 2 × 2 | 16 | 3100 | 63 |
| 3 × 3 × 3 | 54 | 5300 | 63 |
| 4 × 4 × 4 | 128 | 4800 | 63 |
| 5 × 5 × 5 | 250 | 5700 | 63 |
| No limit | | about 6000 | 63 |
| Measured | | 5840 | 64 |

The sound does not approach its final value steadily: it overshoots, falls back and only then settles. Two sizes that happen to agree prove little.

Studio therefore repeats the cell until every atom is 7.5, 10 or 13 Å away from its copies, for *Quick look*, *Standard* and *Tight*. The same holds for the momentum grid of perturbation theory. Trust a *Quick look* for the optical vibrations, not for sound or heat at low temperature.

You can watch each vibration in 3D on the run page.
`,
  },
  {
    id: 'heat',
    group: 'Properties',
    title: 'Heat and expansion',
    text: `
A normal calculation describes a crystal whose atoms lie still. Real atoms swing, even at absolute zero, and the warmer it is the further. **Most crystals make this easier for themselves by growing**: with more room the springs between the atoms get softer. The goal *Heat and expansion* works out how far.

## How it works

1. The energy of the resting crystal at seven sizes.
2. The vibrations at three of them, each like a run of *Phonons*. Every vibration gets slower or faster with the size.
3. At every temperature the free energy decides, the energy of rest plus that of the vibrations:

$ F(V, T) = E(V) + sum over all vibrations of [ħω/2 + kT ln(1 − exp(−ħω/kT))] + F_electrons(V, T)

The last term counts in metals only: heat lifts electrons over the Fermi level. It comes from the density of states at each size.

The crystal takes the size with the lowest F. On the result page a slider for the temperature moves the valley of F, and the crystal with it.

## What you get

- **Lattice constants at any temperature**, the ones to compare with a measurement at room temperature.
- **Thermal expansion**, for an uneven crystal along every axis. It can be negative: some vibrations pull the crystal together. *Which vibrations do it* shows them on the phonon bands.
- **Heat capacity, entropy, free energy**: they decide which of two forms wins when it gets warm, and feed [Can it be made?](#/synthesis)
- **Stiffness at temperature.**

## How far to trust it

Aluminium at *Quick look* with PBEsol, five minutes on three cores:

| | Computed | Measured |
| Free energy from 300 to 600 K (meV per atom) | −118.6 | −119.0 |
| Free energy from 300 to 900 K (meV per atom) | −281.5 | −283.2 |
| Entropy at 298 K (J/(K mol)) | 28.2 | 28.3 |

Without the electrons the free energy at 900 K would be off by 6 instead of 2 meV per atom.

- Each vibration is treated as a perfect spring whose strength depends on the size only. That holds up to about two thirds of the melting point, less for crystals with soft or wandering atoms. *Atoms in motion* makes no such assumption.
- The functional sets the size at rest, and that error stays: PBE starts about 1 % too large, PBEsol is the usual choice here.
- Low temperatures and soft layers need a large supercell. The slow, long waves count most there.
- A cell with several free shapes follows the lowest energy at each size, not the lowest free energy. For strongly uneven crystals the split between the axes is therefore less certain than their sum.
`,
  },
  {
    id: 'conduct',
    group: 'Properties',
    title: 'Heat conduction',
    text: `
In an insulator heat travels as vibrations. If the bonds were perfect springs, a vibration would run through a perfect crystal for ever and heat would flow without any resistance. Real bonds are not perfect: they push back harder than they pull. So vibrations feel each other. **Two merge into one, or one splits into two**, and each collision can turn the flow around.

The goal *Heat conduction* computes how often that happens.

## How it works

1. **Vibrations**, as in *Phonons*: one atom is pushed at a time.
2. **Shaken crystals**: all atoms are moved at once by 0.03 Å in random directions, and DFT reads the forces. What springs cannot explain of them comes from three atoms acting together. Symmetry leaves few unknown numbers, 120 in silicon, so eight crystals are enough there.
3. **Collisions**: from these numbers follows how often each vibration collides, and from that the flow of heat, the sum over all vibrations:

$ κ = 1/V · sum of (heat capacity) × (speed)² × (lifetime)

The last formula treats every collision as a full stop. Many are not: they pass the heat on in the same direction. The page shows both the simple sum and the exact answer. In diamond the difference is large, in most crystals a few per cent.

## What you get

- **Heat conduction at every temperature** and along every direction, with an error.
- **Films and grains**: a slider for the size. Vibrations that travel farther than the grain is wide are stopped at its border. This is how thermoelectric materials are made worse conductors on purpose.
- **Lifetimes of all vibrations**, warm and near absolute zero. In a cold dark-matter detector this is how fast a fresh vibration breaks up into sound.
- **Widths of the lines** that Raman and neutron instruments see.

## How far to trust it

- **Mesh**: the longest waves carry a good part of the heat and fall through any mesh. Studio sums finer and finer meshes and adds the rest from the trend. The error on the page contains this.
- **Forces**: each half of the shaken crystals must give the same answer. If not, shake more.
- **Not included**: collisions of four vibrations (they matter in hot crystals and in some very good conductors), defects, and grain borders except in the slider. All of them make real crystals worse, so a good calculation usually lies above the measurement.
- **Metals**: electrons carry most of the heat there. The page shows the part of the vibrations.
- **Glassy crystals**: when vibrations collide before they reach the next atom, heat also hops from atom to atom. That part is missing, and the page warns.

Relax the crystal first, or take a measured structure: a cell that is too large has softer bonds and conducts less.
`,
  },
  {
    id: 'motion',
    group: 'Properties',
    title: 'Atoms in motion',
    text: `
Phonons describe small swings around fixed places. When it gets hot, atoms swing so far that the springs between them are no longer straight lines, some start to wander, and in the end the crystal melts. Molecular dynamics makes no assumption about any of this: it follows every atom, step by step, along the force that DFT computes for it.

## What you get

- **A film** of the atoms.
- **How far they swing**: the B factor that X-ray and neutron diffraction measure.
- **Diffusion**: in a solid the distance from the start levels off, in a liquid or an ion conductor it keeps growing. The slope gives the diffusion coefficient.
- **Distances between neighbours**: sharp peaks in a crystal, waves in a liquid.
- **Vibrations at this temperature**, from the speeds of the atoms.
- **Phonon bands at rest**, from the learned forces: an estimate that comes free with every run, with sound, heat capacity and the swing at any temperature. "Phonons" confirms them with DFT.

Silicon as an example: 4 ps of 54 atoms at 300 K needed DFT for 22 of 2250 steps, and the learned forces were off by 2 %. The highest vibration came out at 62 meV (measured 64), the heat capacity at 19.9 J/(K mol) (measured 19.8).

## Why it does not take weeks

A step lasts one or two femtoseconds, so a few picoseconds take thousands of them. Most arrangements along the way resemble each other. Studio therefore learns the forces while the run goes on:

1. Each atom is described by its neighbours, their distances and the angles between them. The description does not change when the crystal is turned.
2. DFT computes the first arrangements, and the energy of every atom is fitted as a smooth function of its description.
3. When an atom meets surroundings that the known ones cannot explain, the run stops, asks DFT and learns the answer.
4. At the end DFT computes five arrangements that the learned forces were never compared with. **The error found there stands on the result page.**

Typically 1 to 3 % of the steps need DFT. You can switch the learning off, and DFT does every step.

## Choosing the options

- **Length**: 2 ps show swings and vibrations. Diffusion needs 10 ps and more, and a temperature at which something happens within that time.
- **Cell**: waves longer than the cell are missing, so atoms swing a little too little. A liquid needs 60 atoms and more.
- **Time step**: leave it empty. Light atoms move fast and get a short step.
- **Heat bath**: keeps the average temperature. Without it the total energy must stay constant, which tests the time step.

## How far to trust it

- The atoms are classical particles. Real ones also swing at absolute zero. Below about half the Debye temperature (silicon: 320 K, lead: 50 K) the computed swing is too small, for hydrogen even at room temperature. The result page therefore also gives the swing **with zero-point motion**, from the vibrations of the same forces. Compare that one with diffraction.
- A few picoseconds share the heat unevenly among the slow waves. The swing of a short run is good to about 15 %.
- A crystal without a surface or a gap in it can be heated far above its melting point before it gives way. A run does not tell the melting temperature.
- The cell keeps the size you give it. Relax it first, or use the measured one for the temperature in question.
`,
  },
  {
    id: 'wannier',
    group: 'Properties',
    title: 'Wannier functions',
    text: `
The electron states of a crystal are waves that fill the whole volume. The same filled bands can also be written as orbitals that sit on one bond or atom each: Wannier functions. They answer the chemist's question of which bonds the bands are made of.

In silicon, the four filled bands become four identical orbitals, one in the middle of each bond. In GaAs their centres shift towards arsenic: the bond is partly ionic.

## What they are good for

- **Very fine band structures** and densities of states at almost no cost: the orbitals define a small matrix that is known at every k.
- **A tight-binding model** you can download and use elsewhere (transport, topology, electron-phonon coupling).
- **Polarisation** from the centres of the orbitals.

## Choosing the options

- **Filled bands only**: works automatically for insulators.
- **Filled and lowest empty bands**: needed for conduction and gaps. The empty bands are tangled with higher ones, so the program picks the best subspace inside an energy window. Everything inside the *frozen* window is kept exactly.
- **Starting orbitals**: usually found automatically. If the spread stays large, name them yourself, for example Si:sp3.

A good set has small, similar spreads, centres on bonds or atoms, and bands that lie on top of the directly computed ones. The run page shows all three.
`,
  },
  {
    id: 'topology',
    group: 'Properties',
    title: 'Topological insulators',
    text: `
In some insulators the filled bands are knotted: they cannot be deformed into the levels of separate atoms without closing the gap. The knot has to come undone at every surface, so the surface conducts. It is protected as long as the material is not magnetic.

Whether a band structure is knotted is a yes or no question. The answer is a set of numbers, 0 or 1, called the **Z2 invariants**: one for a layer, four for a crystal, written like 1;(000).

- **Strong**, 1;(…): every surface conducts. Bi2Se3, strained α-Sn and HgTe.
- **Weak**, 0;(001) and similar: only the side faces of a stack of layers.
- **Ordinary**, 0;(000).

## How Studio finds them

- **With a centre of inversion**: every state at eight special momenta is even or odd. Multiplying the signs of the filled ones gives the answer.
- **Without one**: it follows the centres of the Wannier functions while the momentum moves across the Brillouin zone and counts how often they change partners. Where the bands are inverted in a small part of the zone only, as in Bi2Se3, they change partners within a short distance. Studio takes smaller steps there until it can follow every centre.

Studio takes the first route when it can. You can ask for both, as a check.

## Which program

- **GPAW** adds the spin-orbit coupling to a finished ground state. It needs an even number of k-points in every direction.
- **The built-in engine** has the coupling in the ground state as well, takes every functional it knows, HSE06 included, and works with any grid.

The two treat heavy atoms differently, so they check each other.

## How far to trust it

The mathematics is exact, the band structure is not. PBE makes gaps too small and can report a knot that is not there. **Look at how far the levels are from swapping back**: Studio shows this number. If it is below a few tenths of an eV, repeat with HSE06 or TB09, or check the order with GW. GW has a trap here: inverted bands swap their character so close to the edge that its k-points jump over it, and the result drifts with the grid. Compare two grids, and do not extrapolate the drift. Strain of 1 % can decide it too.
`,
  },
  {
    id: 'magnets',
    group: 'Properties',
    title: 'Magnetic order',
    text: `
An atom with an unfilled d or f shell is a small magnet. In a crystal these moments point in the same direction (**ferromagnet**, iron), alternate and cancel (**antiferromagnet**, MnO), or alternate without cancelling (**ferrimagnet**, magnetite). Which one wins is decided by a few thousandths of an eV per atom, so it has to be computed, and with care.

## What Studio does

It writes down the simplest arrangements of the moments, layer by layer: \`[1 1 1] ↑↓\` means that the layers perpendicular to the direction [1 1 1] alternate. Every arrangement is computed, and next to it the ferromagnet **in the same cell with the same k-points**. Only that difference counts. Between two cells even the same ferromagnet can differ by more than the answer: in KMnF3 by 113 meV with a small cutoff, where the arrangements lie 11 meV apart.

## From energies to a temperature

The energies are translated into couplings J between neighbouring moments.

$ E = E₀ − Σ J e₁·e₂,     J > 0: parallel, J < 0: antiparallel

- **Ordering temperature**: two estimates from the same couplings. Mean field ignores that neighbours fluctuate together and lies too high. The spherical model includes it and is usually closer.
- **Spin waves** (magnons): ripples in the order. Neutron scattering measures them directly, which makes them the best test of the couplings. [Neutrons](#/neutrons) shows what it would see.
- **Preferred axis**: spin-orbit coupling and the field of the other moments pin the moments to an axis or a plane. It costs micro-eV, a thousand times less than the order itself.

## How far to trust it

- Couplings depend on **U**, roughly as 1/U in insulators. Without a U they come out too large.
- One arrangement more than there are couplings shows whether the model fits. The page gives the misfit.
- In metals the moments change their size when they turn. Read the couplings as a guide only.
- Only moments along one line are tried. Triangular and spiral orders need another program.

## How close it gets

Six runs with the quick settings. The arrangement is the measured one in every case. Studio's advice to use a U for MnTe was added after the first run, which had none; the other five ran as suggested.

| Crystal | Computed, K | Measured, K | Also |
|---|---|---|---|
| Fe | 1140 to 1610 | 1043 | easy axis [0 0 1], as measured; moments change by 27 % |
| MnO | 82 to 190 | 118 | moments in the plane across [1 1 1], as measured |
| KMnF3 | 100 to 150 | 88 | |
| MnF2 | 75 to 100 | 67 | smallest magnon 1.26 meV, measured [1.1 meV](https://arxiv.org/abs/cond-mat/0606814) |
| MnTe | 210 to 570 | 307 | with U; 390 to 950 without |
| EuO | 130 to 160 | 69 | computed gap 0.04 eV instead of 1.1 eV |

EuO shows the usual way to fail: when the gap is too small, the couplings are too large. The page warns about it.

## Magnets as dark-matter detectors

A particle that couples to the spin of the electron can create a single magnon. The threshold is the energy of the magnon, a few meV, far below any band gap: [Trickle, Zhang and Zurek (2020)](https://arxiv.org/abs/1905.13744).
`,
  },
  {
    id: 'neutrons',
    group: 'Properties',
    title: 'Neutron scattering',
    text: `
A slow neutron has the wavelength of the distance between atoms and the energy of a vibration. It sees where the atoms are **and** how they move, and as a small magnet it sees moments too. A finished run of *Phonons*, *DFPT*, *Atoms in motion* or *Magnetic order* holds what such an experiment measures: press **Neutrons** on its page, or open [Neutrons](#/neutrons).

## Three experiments

- **Single crystal**: energy against momentum along a path. The usual path of the band structure is moved to a Bragg peak where waves are bright; type h k l points for any other path.
- **Powder**: the average over all orientations, on a map of momentum and energy.
- **Diffraction**: the peaks of the crystal at each angle, and for a magnet those of its moments.

Click into a map for the spectrum at that place, which is what one scan of a spectrometer gives.

## Why some lines are missing

A vibration is seen only as far as its atoms move **along** the momentum handed over, and as far as the nuclei of the cell do not cancel each other. The same wave can be bright near one Bragg peak and dark near the next, so the map shows where to look before beam time.

$ I(Q, E) = Σ_waves |Σ_atoms (b / √M) e^(−W) (Q·e) e^(iQ·r)|² (n + 1) / (2 E / ħ²)

b is the scattering length of the nucleus, M its mass, e its swing in the wave, W the blur by heat, n the number of quanta that the temperature provides.

Spin waves turn the moments sideways, and only what lies across the momentum counts. They fade with the momentum, where vibrations grow. That is how experiments tell the two apart.

## Make it look like your instrument

Under **Spectrometer**:

- **Energy of the neutrons**: parts that no detector can reach turn grey, and slow outgoing neutrons count less (the factor k_f / k_i).
- **Energy width**: lines are drawn as wide as this.
- **Neutrons that gain energy too**: the side below zero, weaker by exp(−E / kT).
- **Nuclei one by one**: the smooth background from isotopes and nuclear spins that differ by chance, and from several vibrations at once.

Under **Isotopes** you can change what the sample is made of. Deuterium instead of hydrogen removes most of the background.

## Put your measurement next to it

Paste columns of numbers under **Compare with a measurement**, or choose a file. Energy and intensity go into the spectrum, points h k l E or Q E onto the map, angle and intensity into the pattern. Intensities are scaled and get a flat background, nothing else is fitted. **Save the numbers** gives you the map as text.

After a run of *Magnetic order*, **Diffraction** also lists the magnetic peaks of every arrangement that was computed. A peak that only one of them has decides between them. In MnF2 that is 1 0 0: the nuclei cancel there, the moments add up.

## How close it gets: spin waves of MnF2

| Place in the zone | Computed, meV | Measured, meV |
|---|---|---|
| Γ, the smallest energy | 1.26 | 1.06 |
| X | 8.2 | 6.2 |
| Z | 7.4 | 6.7 |

Measured: the couplings that [Okazaki and coworkers](https://scilit.com/publications/a49230a36e6b07f74b2ba88e32c11863) fitted to neutron data at 4.2 K in 1964, put into the same formula. PBE+U makes the strong coupling a third too large. It also gives the weak coupling along the short axis the wrong sign, which is why X lies above Z here and below it in the experiment.

## How far to trust it

- Energies are those of the run. Check them as you would for [vibrations](#/guide/phonons) or [magnets](#/guide/magnets); intensities are usually better than energies.
- The line at zero energy, from atoms at rest, is not drawn.
- Lines have the width of the instrument alone. The lifetime of waves is not included, nor the resolution in momentum, absorption, or scattering twice.
- A polar crystal needs a DFPT run for its highest long waves.
- Spin waves are those of low temperatures. Close to the ordering temperature real ones are lower and wider.
- Moments are treated as pure spins at the position of the atom. In rare earths the orbit adds to them.

The scattering lengths are the tables of Rauch and Waschkowski with later measurements, the magnetic form factors those of Brown in the *International Tables for Crystallography*.
`,
  },
  {
    id: 'metals',
    group: 'Properties',
    title: 'Metals and the Fermi surface',
    text: `
In a metal at least one band is filled only in part. The momenta where it crosses the Fermi level form a surface, the **Fermi surface**. Electrons deep below it have no free states nearby and stay put. Those at the surface carry the current, screen charges and pair up in a superconductor.

## Where to find it

Run a **density of states** for a metal, or a **superconductivity** calculation. Open *Fermi surface* on the page of the run. No extra calculation is needed.

## Reading it

- **Electrons**: the surface encloses filled states. **Holes**: it encloses empty ones. **Open**: it runs through the whole space of momenta. Copper has the famous case, a ball with necks.
- **Flat, parallel parts** let one vibration connect many electrons at once. They favour charge and spin density waves.
- **Cylinders** mean motion within layers only, as for two of the four sheets of MgB2.
- **Plasma frequency**: the weight of the free carriers, from their speeds. Copper 9.1 eV, aluminium 12.2 eV; other calculations give [8.8 and 12.5 eV](https://arxiv.org/abs/1906.06942).

## How far to trust it

- The shape comes from the k-point grid by interpolation. Small pockets need a dense one. The page checks that the surface encloses the right number of electrons.
- Where two bands cross, the picture can show small kinks.
- Compare with photoemission or quantum oscillations: they measure the same surface.
`,
  },
  {
    id: 'superconductors',
    group: 'Properties',
    title: 'Superconductors',
    text: `
In most superconductors the electrons are bound in pairs by vibrations: one electron pulls the atoms together, the next one is attracted by the dent. Three things decide the temperature: how strongly the electrons at the Fermi level couple to each vibration, how fast the vibrations are, and how much the electrons repel each other.

- **Eliashberg function α²F(ω)**: the strength of the coupling at each vibration energy.
- **Coupling λ**: its sum, weighted with 1/ω. Aluminium 0.4, lead 1.5.
- **Critical temperature**: from the Eliashberg equations, and from the formula of Allen and Dynes as a check.
- **Repulsion**, written μ*: not computed. 0.10 to 0.13 fits simple metals.

## Before you start

- **Relax the cell** with the same functional. Soft lattices give too much coupling.
- Use the smallest cell. The cost grows with about the fourth power of the number of atoms. One atom takes minutes, three about an hour. The superconducting framework Cu-BHT (15 atoms, under *Materials*) takes most of a day on four cores; larger ones need a cluster, for which Studio writes the files.
- For heavy elements include spin-orbit coupling. In [lead](#/sheet/example-lead) it raises λ from 1.0 to 1.7 and the critical temperature from 4 to 7 K.

## Reading the result

- The coupling must not depend on the **width of the Fermi surface**. Studio computes ten widths and then counts the electron pairs at the Fermi level again on a much denser grid, which removes most of the dependence ([Koretsune and Arita 2017](https://arxiv.org/abs/1610.09441)). What is left goes into the error.
- The **momentum grid** has the same kind of test. In MgB2 a grid of 4 × 4 × 3 is still 15 % off.
- **Imaginary vibrations** mean the crystal wants to distort. Then the critical temperature means nothing yet.
- Cuprates, iron pnictides and heavy-fermion metals pair in other ways. A computed Tc far below the measured one is the sign.
- A single λ for the whole Fermi surface is an average. MgB2, where one group of electrons couples much more strongly than the rest, comes out too low.
`,
  },
  {
    id: 'stability',
    group: 'Properties',
    title: 'Will it exist?',
    text: `
A crystal on a computer costs nothing, so the first question about a new one is whether nature would keep it. At low temperature the answer is a comparison of energies: **the material against everything else that the same atoms could form.**

## Three numbers

- **Formation energy**: the energy gained when the material is made from its elements, solid magnesium and O2 gas for MgO. Negative is good, but not enough.
- **Distance to the hull**: the same against the *cheapest mixture of anything*, other compounds included. Mg2Si must beat Mg and Si; SrTiO3 must beat SrO and TiO2.
- **The reaction**: which mixture that is.

Studio computes all of them in one run with one functional and one cutoff. Energies from different runs or databases do not mix.

## Reading the diagram

With two elements the picture shows the formation energy against the composition. The line below all dots is the **convex hull**. What lies on it is stable. A dot above it can lower its energy by turning into its two neighbours on the line. With three elements the picture is a triangle seen from above, and lines join the phases that can exist side by side.

## How far to trust it

| | Computed with PBE | Measured |
|---|---|---|
| MgO | −513, with the O2 correction −579 | −602 |
| CaO | −563, with the O2 correction −628 | −635 |
| LiF | −565 | −616 |
| NaCl | −358 | −411 |
| ZnS | −160 | −206 |
| SiC | −36 | −65 |
| GaAs | −63 | −88 |
| InSb | −18 | −34 |

Kilojoules per mole, computed in Studio at quick accuracy (SiC with 500 eV). All errors have the same sign: PBE makes compounds too weakly bound against their elements. **"Stable" is a safe answer; "unstable by 0.1 eV per atom against the elements" is not.** Between two compounds the errors largely cancel.

- **Only what Studio knows is compared.** A competitor that is not on the shelf is missing from the answer. Search the online databases for other phases of your elements and add them to your materials.
- **Unstable is not impossible.** Diamond lies above graphite, and many crystals that are made every day lie a few hundredths of an eV per atom above the hull.
- **Low energy is not everything.** The crystal must also withstand its own vibrations: compute the phonons.
- **No temperature.** Entropy moves phases by some 10 meV per atom at room temperature, more when a gas is involved. [Can it be made?](#/synthesis) adds heat and gases to a finished run.
`,
  },
  {
    id: 'synthesis',
    group: 'Properties',
    title: 'Can it be made?',
    text: `
*Will it exist?* compares crystals at rest. A furnace is hot, holds a gas, and starts from powders. [Can it be made?](#/synthesis) adds these to a finished run of *Is it stable?*, for a crystal that nobody has made as well. No new calculation is needed to begin with.

## The answer

It rests on three questions, and says which of them are still open:

- **Is something else lower?** If other phases of the same atoms lie lower, the atoms gain by turning into them.
- **Does it survive heat?** Entropy favours gases and loose structures, so most compounds fall apart when it is hot enough.
- **Does it hold its shape?** A crystal can have a low energy and still slide into another arrangement. Its vibrations tell: run *Phonons*.

"Worth trying" means that energies do not forbid it. "Unlikely" comes with the phases that win.

## What is on the page

- **Temperature and gas**: for oxides, nitrides, hydrides, fluorides and chlorides, what forms at every temperature and pressure of the gas. Thin gas pulls atoms out of the crystal. Press a place to use it for the rest of the page.
- **Ways to make it**: reactions from phases of the run, with the energy that drives them. Powders react in pairs, where two grains touch. The page follows the pair with the strongest drive, then the next, and shows what the powder holds at every stage. If something else forms first, it can use up the drive.
- **How rich in each element**: the range of chemical potentials in which it forms. The same range decides which defects and dopants a crystal takes up.
- **The first small crystals**: how high the hill is that they climb, from a run on the *Faces and shape*. A layered crystal also gets the price for pulling off one layer.
- **Something to grow it on**: common plates whose spacing fits.

## Where the numbers come from

| | |
| Solids at rest | your run, one functional for all |
| Heat in solids | a run of the vibrations if there is one, otherwise an estimate from volume and masses (Bartel et al., Nature Communications 9, 4168, 2018) |
| Elements, water, ammonia and other gases | measured free energies, 300 to 2000 K |

The free energy of a solid per atom is

$ G(T) = H + g(T) − sum over elements of c · G_element(T)

and a gas X₂ at pressure p instead of 1 bar moves each of its atoms by kT ln(p) / 2.

## How far to trust it

- **Only phases of the run are compared.** The page names pairs of elements of which it knows no compound. Add missing ones to your materials and repeat the run.
- Between compounds a few hundredths of an eV per atom are typical errors; against pure elements 0.1 to 0.2 eV, and PBE errs on the side of "falls apart". The estimate for heat adds about 0.05 eV per atom at 1000 K. The dashed lines in the picture hold all of this.
- Most crystals that were made although something else is lower lie less than 0.07 eV per atom above it (Sun et al., Science Advances 2, e1600225, 2016).
- **Energies can rule a way out. They cannot promise that it works.** How fast atoms move, what melts, and what the crucible adds is not in them.
`,
  },
  {
    id: 'facets',
    group: 'Properties',
    title: 'Faces of a crystal',
    text: `
Table salt grows as cubes, gold as rounded grains, quartz as six-sided needles. A surface costs energy, because atoms there miss neighbours, and some faces cost less than others. The question **Which faces does the crystal show?** computes these costs and builds the cheapest shape from them.

## The energy of a surface

Studio cuts a slab out of the crystal and compares it with the same number of atoms inside. What the slab costs more, divided by the area of its two sides, is the **surface energy**. Typical values: a few hundredths of a J/m² between the layers of a layered crystal, 0.1 to 1 for salts and oxides, about 0.2 for sodium, 0.8 for aluminium and more than 3 for tungsten.

Twice this value is the work it takes to split the crystal there. The face with the lowest energy is the plane along which it breaks.

## From energies to a shape

Draw a plane for every face, at a distance from the centre equal to its energy, and keep what lies inside all of them. This is **Wulff's construction**, and the body has the lowest surface energy for its volume. Cheap faces lie close to the centre and come out large. Expensive ones lie so far out that their neighbours cut them off.

The slider gives the size. Below about 2 nanometres edges and corners matter as much as faces, and the picture loses its meaning.

## Which way is the crystal cut?

The three numbers are **Miller indices** of the conventional cell: (100) lies across the first edge, (111) across the diagonal of a cube. Studio takes the planes that lie farthest apart, because they hold the most atoms and break the fewest bonds. The option *Or name the faces* takes your own list.

In a compound the same plane can be cut at several heights. Studio prefers a cut that leaves two equal sides, and among those the one that breaks the fewest bonds.

## How far to trust it

- **Real crystals grow, they do not wait.** The computed shape is the one of a small crystal at rest, in vacuum, at low temperature. A crystal grown fast shows the faces that grow slowest, and water or gas on a surface can turn the order of the faces round.
- **Some faces are charged.** (111) of rock salt has a layer of one ion on top and of the other below. It exists only when something makes up for the charge, so Studio leaves such faces out of its own choice, and says so when you ask for one.
- **Clean surfaces rebuild.** Silicon (100) pairs its outer atoms, (111) forms a pattern of 49 cells. A slab with one small cell cannot show that; the true energy is lower.
- **The functional matters for the size, less for the order.** PBE makes metal surfaces too cheap; PBEsol comes closer.
`,
  },
  {
    id: 'adsorb',
    group: 'Properties',
    title: 'Atoms and molecules on a surface',
    text: `
Rust, catalysis, gas sensors, and the tritium that a graphene target is to carry for detecting relic neutrinos have one question in common: **does it stick, where, and how firmly?** The calculation **Where does it land, and does it stick?** answers it.

## The energy that counts

Three calculations are compared:

$ E_ads = E(surface with the guest) − E(clean surface) − E(free guest)

Below zero the guest gains energy by staying. Three sizes are worth knowing:

- **A few tenths of an eV or less:** the guest is held by van der Waals forces alone (*physisorption*). It leaves far below room temperature.
- **Around 1 eV:** a real bond (*chemisorption*). It stays at room temperature.
- **Several eV:** the bond is as strong as in a molecule. Oxygen on many metals is of this kind.

Hydrogen, nitrogen, oxygen and the halogens come as pairs. An atom of them can stick firmly, and the surface may still not be able to split the gas, because breaking the pair costs even more. For these atoms Studio also gives the energy **against half a molecule**: only when that is below zero does the surface gain by taking the gas apart.

## The places

A surface offers a handful of different places: on top of an atom, on the bridge between two, in the hollow between three or more. The guest can come to rest at any of them, so the calculation starts at each one. A guest that starts exactly on a bridge may stay there only because it is pulled to both sides alike. Such a place is a pass between two better ones, and its energy tells how easily the guest wanders.

## What the run contains

1. The free guest in an empty box, with its unpaired electrons, and a pair of its atoms if that is a gas.
2. The clean surface at rest.
3. The guest at every place. In a slab the lower half stays where it is: it stands for the crystal below.

The cell repeats, and the guest with it. At a **distance between copies** of 5 Å they feel each other a little. For a single guest repeat the run with 8 or 10 Å; for a covered surface make the distance small on purpose.

## Reading the page

- **Bars:** the longer, the more firmly it holds. Click one to see that place, and press *Play* to watch the guest settle.
- **Change of the work function:** a guest that pulls electrons outwards raises it, one that pushes them into the surface lowers it. This is how a layer of caesium makes a good photocathode.
- **Leaves at about:** the temperature at which most guests are gone when the surface is heated slowly, as in a desorption experiment. It assumes that nothing but the bond holds the guest back. Single atoms of a gas, such as hydrogen or oxygen, rarely leave alone: two meet and leave as H2 or O2, which costs much less, so Studio takes the cheaper of the two ways. Where a guest has to climb a barrier to get in, as a hydrogen atom on graphene does, it has to climb the same barrier on top when it leaves, and stays to a higher temperature.

## How far to trust it

- **PBE holds atoms and small molecules on metals too firmly.** On transition metals its mean error is 0.44 eV, that of RPBE and BEEF-vdW 0.2 eV (Schmidt and Thygesen 2018). Repeat important numbers with one of these.
- **The best place can come out wrong when two are close.** Carbon monoxide sits on top of a copper atom in (111); PBE puts it into the hollow, by 0.1 eV.
- **Hydrogen is light.** Its vibrations are not in these numbers. They make the bond of a hydrogen atom weaker, by 0.1 to 0.3 eV.
- **O₂ is a bad reference.** PBE binds the two atoms of the free molecule by about 1 eV too firmly, and half of such an error goes into every energy against half a molecule.
`,
  },
  {
    id: 'stm',
    group: 'Properties',
    title: 'Pictures of a tunnelling microscope',
    text: `
A scanning tunnelling microscope holds a sharp metal tip a few Å above a surface. The two do not touch, but electrons leak across the empty space. The current is tiny, and it falls about tenfold for every Å that the tip rises. A machine that keeps the current constant while the tip moves along the surface therefore draws its shape, atom by atom.

Or so it seems. The microscope does not see atoms, it sees electrons, and only some of them. The question **What does a tunnelling microscope see?** computes this picture, so that you can tell which bumps are atoms.

## The voltage chooses the electrons

With a voltage between tip and sample only the electrons between the Fermi level and that voltage take part:

- **Negative voltage on the sample:** electrons leave the sample. The picture shows its highest filled states.
- **Positive voltage:** electrons enter the sample. The picture shows its lowest empty states.

In gallium arsenide the filled states sit on arsenic and the empty ones on gallium. The two pictures of the same place show different atoms.

## What is computed

Tersoff and Hamann showed in 1985 that for a small tip the current is proportional to a simple quantity: the density, at the place of the tip, of the electron states in the window of the voltage. Studio adds up these states one by one.

A few Å above a surface the density has dropped to a millionth of what it is in the crystal, too little for the plane waves of the calculation. From 2 Å upwards Studio therefore solves the equation of an electron in the empty space itself, for each wave along the surface.

## Reading the page

- **Constant current** is how most microscopes work: colour and relief show the height of the tip. **Constant height** and the map of **one energy** are under *More*.
- **Click a spot** to put the tip there. The curve dI/dV counts the states of every energy that reach the tip at this spot. In a gap there are none.
- **Raise the tip**, and the fine details go first. This is general: short waves along a surface fade faster than long ones.

## Which surface?

A single layer can be looked at as it is. Other crystals must be cut first: *Interfaces*, *One surface*, then *See it with a microscope*. Hydrogen on the lower side alone keeps the cut bonds there from mixing into the picture of the upper one.

## How far to trust it

- **Where the bright spots are** is reliable once the atoms have been relaxed. Many surfaces buckle or pair their atoms, and the pattern may need a larger cell than the crystal inside.
- **How high they are** depends on the tip. The computed tip is a point; a real one is blunt and shows less.
- **Voltages of semiconductors** count from the edges of the gap here. In an experiment the Fermi level lies somewhere in the gap, and the voltage bends the bands of the sample. Add these before you compare numbers.
- **The gap** is that of the functional: too small with PBE.
`,
  },
  {
    id: 'hops',
    group: 'Properties',
    title: 'How atoms move',
    text: `
Atoms in a solid sit in valleys of the energy landscape. To get to the next valley an atom must cross a pass, and the height of the lowest pass decides nearly everything: how fast a battery charges, how far a dopant spreads when a wafer is heated, how quickly radiation damage heals.

The rate follows from the height E of the pass and from how often the atom tries:

$ hops per second = attempts per second × exp(−E / kT)

Because of the exponential, small differences matter. At room temperature 0.06 eV more make the hop ten times rarer.

## What Studio does

1. It lists the hops from a place in the crystal, by symmetry, and builds a cell that is large enough.
2. Both ends are relaxed.
3. A chain of pictures is stretched between them. Every picture slides downhill, but only sideways, until the chain lies in the valley that leads over the pass. The highest picture climbs to the top. This is the climbing nudged elastic band method ([Henkelman, Uberuaga and Jónsson, 2000](https://doi.org/10.1063/1.1329672)).
4. The atom is shaken at the start and on the pass. The frequencies give the attempts per second ([Vineyard, 1957](https://doi.org/10.1016/0022-3697(57)90059-8)).
5. In a metal the energies of the start and the pass are computed once more with many more k-points. The way hardly depends on them, but the height does.

Start on the page [Hops and barriers](#/hops).

## Why it does not take days

Each step of such a search needs the forces of DFT on every picture, 60 to 100 calculations in all, and one hardly differs from the next. So the search learns while it goes on:

1. DFT answers for one picture: the energy and the force on every atom.
2. A model learns from the answer. It describes each atom by its neighbours, so an atom teaches it something about all its equals.
3. The whole chain moves with the forces of the model, which takes seconds, until an atom meets surroundings the model does not know.
4. DFT is asked about that picture, and so on.

**DFT has the last word.** The ends are at rest and the pass is found only when the forces of DFT itself are small there. At the end DFT is asked about the picture that is farthest from everything it has seen; if the model had not foreseen that energy within 0.02 eV, the search goes on. In the chart full dots are answers of DFT, open dots come from the model.

Tried on an aluminium vacancy with GPAW and 31 atoms, one of the easiest paths there are:

| | DFT alone | Learned on the way |
|---|---|---|
| Calculations of the forces | 48 | 16 |
| Barrier | 0.680 eV | 0.678 eV |
| Vibration through the pass | 3.45i THz | 3.56i THz |

Winding paths gain more, because DFT alone needs more steps there.

*Learn the forces on the way* can be switched off under **Options**. Then DFT computes every picture at every step.

## Which kind of hop

- **A gap moves**: a neighbour jumps into an empty place. This is how most metals and dense crystals mix.
- **An extra atom moves**: a small atom goes from one hole to the next. Lithium in silicon, hydrogen in metals.
- **My own start and end**: two structures with the same atoms, for example two relaxed runs or two files.
- **Turns inside out**: for molecules shaped like an umbrella, such as ammonia.

## How far to trust it

- **The cell**: atoms make way for the one that squeezes past. In a small cell its copies next door are in the way. Repeat with a longer edge before you quote a number.
- **The functional**: PBE and its relatives put the barriers of molecules 0.1 to 0.3 eV too low. In solids they are usually better.
- **The charge**: in an insulator a missing ion leaves a charge behind. Set it under *Charge of the cell*; a neutral gap can have a very different barrier.
- **Gaps must exist first**: a gap that hops quickly does not help when there are hardly any. The activation energy that diffusion experiments measure is often the sum of both, the energy to make a gap and the barrier.
- **Light atoms**: hydrogen can tunnel through the pass at low temperature. Then the true rate is higher than the one shown.
- **Only the moving atom is shaken.** The other atoms count as fixed. For vacancies in seven metals, tried with a fast model of the forces, this changed the attempts by a factor of 2.2 or less; the exponential matters far more.
`,
  },
  {
    id: 'transport',
    group: 'Properties',
    title: 'Conductivity and mobility',
    text: `
How well a crystal carries current depends on two things: **how the bands look** near the Fermi level, and **how long an electron flies before it is scattered**. The first comes straight from DFT. The second has to be estimated or measured.

$ mobility = e τ / m

- **From the bands, no assumption**: effective masses, the number of carriers at each doping, the Hall density, and the Seebeck coefficient when τ does not depend on energy. The plasma frequency of a metal.
- **With a time τ**: conductivity, mobility, power factor. Enter τ if you know it (10 fs is a usual first guess), or let Studio estimate it.

## The estimate of τ

Three things scatter electrons in a clean semiconductor, and there is a textbook formula for each. Studio adds up their rates:

- **sound waves**, from the stiffness and the shift of the band edge under strain,
- **polar vibrations** in compounds, from the two dielectric constants and the energy of the highest longitudinal vibration,
- **charged impurities**, from the doping.

Studio takes these constants from your other runs where it can. The formulas assume simple bands, so expect the right order of magnitude, not the second digit.

## How the fine mesh is made

A Seebeck coefficient needs millions of momenta. Studio solves the Hamiltonian again at each of them, in a small basis of states that are already known. Nothing is interpolated, crossings stay crossings, and spin-orbit coupling is included.

- **GPAW** keeps many states at each computed k-point and uses them nearby. The run tests itself at a neighbouring k-point and reports the error.
- **The built-in engine** uses the exact states of about ten momenta everywhere, and measures what is left over. It is the only one of the two that can do this with a hybrid functional such as HSE06.

The mesh becomes finer by itself near the edges of the gap, or near the Fermi level of a metal.

## How far to trust it

- **The gap** decides the number of thermally excited carriers. Enter the measured one on the page; the bands are shifted, not recomputed.
- **Narrow bands and magnets**: when electrons hop from atom to atom instead of flying, the whole picture fails.
- **Effective mass**: light masses follow the gap. With a gap that is half the true one, the mass of the electrons is too small as well.
`,
  },
  {
    id: 'dm',
    group: 'Properties',
    title: 'Dark-matter rates',
    text: `
Dark-matter particles lighter than a nucleus cannot knock atoms out, but they carry enough energy to lift an electron across a gap. A particle of mass m at speed v ≈ 10⁻³ c brings mv²/2, about 0.5 eV per MeV of mass. The smaller the gap, the lighter the particle that can be seen.

The rate splits into three factors: the halo, the particle physics and the crystal.

$ dR/dω = (ρ_χ σ̄_e / m_χ ρ_T μ² 8π²α) ∫ dq q³ |F(q)|² Im[−1/ε(q, ω)] η(v_min)

- **Halo**: η is the mean inverse speed of the particles that are fast enough, v_min = ω/q + q/2m.
- **Particle physics**: σ̄_e and the form factor F follow from the **Lagrangian** you choose in the [Rate Lab](#/rates).
- **Crystal**: the loss function, from a run in Studio.

This form, with screening included, holds for everything that couples to the electron density: [Knapen, Kozaczuk and Lin, 2021](https://arxiv.org/abs/2101.08275) and [Hochberg et al., 2021](https://arxiv.org/abs/2101.08263).

## Where the response comes from

- **Loss function at every momentum**: complete, with direction. The best choice. It is an option of two calculations: *Optical properties* with the built-in engine, which takes minutes for crystals of a few atoms, and *Optical excitations (TDDFT, BSE)* with GPAW, which takes hours.
- **Optical loss function**: only q = 0 is computed, larger momenta follow from a model (Penn). For light mediators and masses from 10 MeV it agrees with the full response of silicon and lies 1.5 to 3.6 times too high for eight other crystals. Heavy mediators and masses close to the lightest one are less certain, see the table in the Rate Lab.
- **Estimate**: from the gap and the density alone. For a first look.

## Reading the plots

- The **reach** shows the smallest cross section that would give the chosen number of events, without background.
- **Pairs per event**: an event with energy ω frees one electron-hole pair at the gap and one more for each additional three gaps or so. Skipper-CCDs count single pairs; the one-pair bin has the highest background.
- **Close to the lightest visible mass** the rate comes from the fastest particles and the first eV above the gap. It is then very sensitive to the gap, the broadening and the escape speed.

## Dark matter that couples to nuclei

A light particle that strikes a nucleus moves it too little to be seen. But the nucleus carries a charge. When it jumps, its field jumps with it, and now and then an electron of the crystal does not follow and is shaken across the gap: the **Migdal effect**. One nucleus in a few hundred to a few thousand does this at a recoil of 100 eV, and detectors that count single electrons see it.

The goal [Migdal effect](#/new?goal=migdal) computes how often, for every element of a crystal. The chance grows in proportion to the recoil energy and falls with the fourth power of the energy ω that the electrons take:

$ dP/dω = v² S(ω) / 3π ω⁴

v is the speed of the nucleus, and S(ω) measures how strongly its field, screened by the other electrons, connects filled and empty states.

- **Why not from the loss function?** The formula in general use ([Knapen, Kozaczuk and Lin 2021](https://arxiv.org/abs/2011.09496)) does that. It adds up the waves that make up the field one by one, as if they did not know of each other. Near the nucleus they largely cancel. Studio keeps them together. For events with two or more electrons it finds a quarter of the published value in silicon, half in diamond and two thirds in germanium. Every page shows both.
- **Status of this result**: two independent programs agree on it for silicon and diamond. It has not been through peer review, so check it before you build a limit on it.
- **Trust the numbers for two or more electrons most.** Right above the gap a finite grid catches few transitions, and the total for single electrons is uncertain by 10 to 30 %. The page of a run says by how much.
`,
  },
  {
    id: 'elsewhere',
    group: 'Help',
    title: 'Clusters and results from elsewhere',
    text: `
A large calculation belongs on a cluster, and many results already exist. Both can end up on the same pages as your own runs.

## Let Studio run it on a cluster

- In [Settings](#/settings), choose **Add a cluster**: its address, the queue it uses, and the lines you type there before gpaw or pw.x can be started. **Test the connection** says what it finds.
- From then on every calculation has the choice **Run on**, above the Start button.
- Studio copies the inputs, submits the job, and looks every minute or so how it goes. The page of the run shows the same curves as for a run on this computer. At the end it brings the results back and clears the large working files on the cluster.
- You can close Studio in the meantime. The job goes on, and Studio catches up when it is started again.
- **Stop** also takes the job out of the queue.

Studio uses the ssh of your computer and never sees a password, so the login has to work without a question. Two ways:

- A key: \`ssh-copy-id name@login.example.edu\` once, and \`ssh-add\` after you start your computer.
- For clusters that ask for a code each time, let ssh share one open connection. Put this into \`~/.ssh/config\`, log in once in a terminal, and Studio uses that connection for the rest of the day:

\`\`\`
Host mycluster
  HostName login.example.edu
  User name
  ControlMaster auto
  ControlPath ~/.ssh/shared-%C
  ControlPersist 12h
\`\`\`

The cluster needs GPAW or Quantum ESPRESSO of its own. Studio itself does not have to be there.

## Do it by hand

- Set up the calculation here and choose **Save as draft**, or take any run you have.
- **Export**, on the page of the run, then "Whole run", gives one folder with all inputs and the script \`run.sh\`.
- Copy the folder to the cluster. Add the lines your cluster needs to \`run.sh\` (account, partition, modules) and submit it from inside the folder.
- The script ends by packing the outputs into \`results.tgz\`, also when a step fails. If the cluster cut the job off before that, pack the folder yourself: a .zip or .tgz of it works too.
- Bring that file back and choose **Open results** on the [Runs](#/runs) page. The results appear in the run they came from.

For VASP, add the POTCAR, run it, and open \`vasprun.xml\` on the page of the run. If the settings were changed on the way, the page says so.

## Open calculations that Studio did not write

**Open results** also reads the outputs of other people's calculations:

- **Quantum ESPRESSO**: the text output of pw.x, or data-file-schema.xml from the .save folder. The XML file has all band energies in full precision; the text output leaves them out when there are more than 100 k-points.
- **VASP**: vasprun.xml. With LOPTICS it carries the dielectric function, which the [Rate Lab](#/rates) can use.
- **GPAW**: .gpw files.
- **Other programs** (FHI-aims, CASTEP, NWChem, ORCA, Gaussian and more): energies, forces and structures.

Add files that belong together in one go. A ground state and its band path become one run; a series of calculations becomes a group with one property sheet.

## Your work is kept, and can move

Every run stays until you delete it, with its inputs, its outputs, your stars and notes. Closing Studio or installing a newer version changes nothing. A deleted run can be brought back for 30 days. The Rate Lab keeps its last 200 results under "Earlier results".

- **Back up everything**, in [Settings](#/settings), puts all of it into one .zip file: runs, results of the Rate Lab, materials and entries of your own, and your clusters.
- **Bring back a backup** adds what is in such a file, on this computer or another one. It never changes what is already there.
- What is left out: wave functions and files above 100 MB, which no page needs, and the DFT programs themselves.

## What to keep in mind

- What a file does not say is shown as unknown. Studio does not guess k-points, cutoffs or functionals.
- The **Checks** of a run work for these results too. That is a quick way to look over an old calculation.
- Total energies of different programs or pseudopotentials cannot be compared. Gaps, lattice constants and energy differences can.
- "Repeat with changes" takes the structure and the known settings and runs them here.
`,
  },
  {
    id: 'own',
    group: 'Help',
    title: 'Add your own',
    text: `
Functionals, dark-matter interactions, Hamiltonians and calculations can be added on the page [Add your own](#/own). Nothing in the code of Studio changes, nothing has to be restarted, and each entry is one file that you can give to somebody else.

## A functional

There are three ways, from easy to free.

- **Share of exact exchange**: HSE06 and PBE0 mix in 25 %. Another share moves the gap. A common choice is one over the electronic dielectric constant; another is the share that gives the measured gap of a related crystal. Works with GPAW and Quantum ESPRESSO.
- **Library parts**: a sum of parts of libxc, each with a weight.
- **Formula**: the exchange itself. You write the enhancement factor F(s), and Studio works out the potential. While you type, it draws your curve next to those of PBE and PBEsol and checks the exact limits: 1 for a uniform electron gas, and at most 1.804 so that the Lieb-Oxford bound cannot break.

Typing in the formula of PBE gives the energy and potential of PBE to 12 digits, with and without spin. Entering HSE06 with 25 % gives the same total energy as the built-in HSE06, in both programs.

> A functional that gives one gap right is not a better functional. Compare lattice constants and gaps of a few known crystals before you use it for something unknown.

## An interaction of dark matter

Write the potential V(q) that dark matter feels when it hands over the momentum q. A force between two charges g1 and g2, carried by a particle of mass M, is

\`\`\`
g1*g2/(q^2 + M^2)
\`\`\`

in natural units, where everything is a power of eV. Studio finds the names in your formula, asks for a value and a unit for each, and refuses formulas whose units do not come out as 1/eV². The rest follows in the [Rate Lab](#/rates): cross section, spectrum, rate and reach, for every material with a loss function.

- An electric dipole d: \`d*e/q\`
- A form factor with the scale L: \`g/(q^2 + M^2)*(q/L)^2\`
- For absorption the formula is the strength compared with light, a pure number that may depend on the energy w.

**What cannot be added this way**: forces on spins and currents, such as a magnetic dipole or an axial vector. The loss function says how the *density* of the electrons answers. A rate for a spin force from it would look fine and be wrong, so Studio refuses.

## A Hamiltonian

Orbitals and the energies between them, from nothing or on top of the bands of a finished run, with sliders and a picture that follows them. It has [a page of its own](#/guide/hamiltonian).

## A calculation

One Python file with a name, a few options and a function. [Own calculations](#/own/calculation) has ready ones that you can use, open and change. There are two kinds.

**On a finished run.** The function gets everything an earlier run found: its bands, density of states, vibrations, loss function, electron density or Hamiltonian. No new DFT is needed, so most of these take seconds.

\`\`\`
"""Hardest vibration

The highest energy a vibration has, and its temperature.
"""

NEEDS = 'phonons'
OPTIONS = {}


def run(earlier, options, progress):
    vibrations = earlier.phonons()
    vibrations.run_mesh([11, 11, 11])
    top = vibrations.mesh.frequencies.max() * 4.13567
    return {'numbers': [['Highest vibration', top, 'meV'], ['As a temperature', top / 0.0861733, 'K']]}
\`\`\`

**NEEDS** says what the finished run must have; the page then offers only runs that have it. The page of every finished run lists the calculations that fit it under "What next".

**With DFT.** The function gets a crystal and a way to compute it, as often as it likes.

\`\`\`
"""Work of stretching

The energy that a stretch of 1 % costs.
"""

OPTIONS = {'strain': {'name': 'Strain (%)', 'value': 1.0}}


def run(atoms, attach, options, progress):
    attach(atoms)
    before = atoms.get_potential_energy()
    atoms.set_cell(atoms.cell * (1 + options['strain'] / 100), scale_atoms=True)
    attach(atoms)
    return {'numbers': [['Energy', atoms.get_potential_energy() - before, 'eV']]}
\`\`\`

- **attach(atoms)** gives a crystal a GPAW calculator with the functional, cutoff, k-points, spin and Hubbard U of the page. So your calculation works with every functional from the start.
- The options become fields on the page of a new calculation, under "Your own".
- With a fifth argument, \`earlier\`, it starts from a finished run and does DFT as well: the example "How a vibration moves the gap" pushes the atoms along a vibration.
- With several cores every process runs the same function. That is fine as long as you only use GPAW and ASE; write files in one process only.

What you return becomes the page of the run: numbers, curves, colour maps, volumes in three dimensions, crystal structures, films of moving atoms, tables and notes. All of it can be downloaded, and a structure can go straight into the next calculation.

**Other programs.** \`from own_tools import program, number\` and then \`out = program(['my_program', 'input.txt'])\` starts any program on your computer, stops with its last lines if it fails, and gives back what it wrote. \`number(out, 'Total energy')\` reads the number after these words. The example "Your own input for Quantum ESPRESSO" shows the whole way, from the crystal of a run to a page with results. That is how anything Studio does not know can still have a place in it.

The run keeps a copy of the file. You can change or delete your calculation later and still see what an old run did.

## Copy, share, delete

Everything lies in the folder \`own\` next to your runs; the page shows where. Copy a file into the same folder on another computer and it appears there. **Read a calculation before you add it**: it runs as a program with your rights.
`,
  },
  {
    id: 'hamiltonian',
    group: 'Help',
    title: 'Own Hamiltonians',
    text: `
A Hamiltonian is a table of energies: one for an electron that stays in an orbital, one for every step to another orbital. From this table follow the bands, the gap, the edges and the topology. On the page [Own Hamiltonians](#/own/hamiltonian) you write the table yourself, or you add your own terms to the one of a finished run. Moving a slider redraws the bands.

## Start from nothing

A chain with one orbital per cell, and the energy t for a step to the next cell, has the band

$ E(k) = 2 t cos(k a)

In Studio that is:

\`\`\`
"""A chain

One orbital per cell.
"""

from hamiltonian import Hamiltonian

OPTIONS = {'hop': {'name': 'To the next cell (eV)', 'value': -1.0, 'range': [-3, 0]}}


def build(options):
    h = Hamiltonian([[3.0]], [('s', 0.0)])
    h.hop(options['hop'], 's', 's', (1,))
    return h
\`\`\`

- The first text gives the name and one or two sentences.
- **OPTIONS** become the sliders. Without a \`range\` an option is a plain field.
- **Hamiltonian(cell, orbitals)**: one, two or three vectors in Å make a chain, a layer or a crystal. Each orbital has a name and a place, as fractions of the vectors.
- **hop(t, a, b, cell)**: the energy between orbital a and orbital b that many cells away. The way back is added for you, so the table is always Hermitian.
- Half of the bands are filled unless you say \`filled=\`. A band holds two electrons; with \`spin=True\` every orbital comes twice, up and down, and a band holds one.

## Change the bands of a run

Finished runs of "Wannier functions", "Edges and surfaces" and "Curvature, spin and Hall effects" hold such a table, made by DFT. A file with **change** instead of **build** receives it:

\`\`\`
"""A sheet of charge

Lowers the orbitals of the upper half of a layer.
"""

OPTIONS = {'step': {'name': 'Step (eV)', 'value': 0.2, 'range': [0, 1]}}


def change(h, options):
    h.potential(lambda place: -options['step'] if place[2] > 0 else 0)
\`\`\`

The page then draws the bands before and after, on one scale of energies. Zero is the top of the filled bands of the run.

> The electrons of the run do not answer to your change. In a crystal they move, and shield part of it. That is fine for a small field and wrong for a large one. Compare with a calculation that contains the change, where there is one.

## What you can write

- **Energies**: \`onsite(energy, orbital)\`, \`hop(t, a, b, cell)\`, and \`pairs(function, reach)\` for every pair of orbitals up to a distance: the function gets the vector between them and their names.
- **From a formula in k**: \`momentum(function)\` takes any Hermitian matrix that depends on (kx, ky, kz), as papers write it. It must repeat with the lattice, so write sin(kx a)/a where a formula for small momenta has kx.
- **Outside influence**: \`zeeman((x, y, z), orbital)\` for a magnetic field or a magnetic atom, \`potential(function)\` for a voltage or a defect, \`strain(change)\`, \`flux(p, q)\` for a strong magnetic field through a layer.
- **Shape**: \`supercell(2, 2)\`, \`cut(axis, cells)\` for a strip or a slab with ends.
- **Pairs of electrons**: \`superconductor(pairing, level)\`. The bands are then energies of excitations.
- **Repulsion**: \`density()\` gives how full every orbital is. Work out new energies from it and repeat until nothing changes; "Electrons that repel each other" shows how.
- **Numbers**: \`gap()\`, \`chern()\`, \`z2()\`, \`centre()\`, \`bands(k)\`, \`states(k)\`.
- \`note(text)\` puts a sentence on the page.

An orbital is found by part of its name: 'Mo' means all orbitals of molybdenum, 'pz' all pz orbitals.

## Calculate everything

The button keeps a run, with the file inside, and works out what every finished run of this kind shows: bands, states per energy, the topological number, the states at the edges, curvature, Hall and spin Hall conductivity. A chain is also cut into a piece with two ends.

**Vary an option** goes through a range of values. One option gives a curve of the gap, coloured by phase; two give a map. A phase can only change where the gap closes.

## Your own results

A function **results** in the same file adds numbers, curves and tables to the page of the run. This one works out the mass of an electron from how the lowest band bends:

\`\`\`
"""A square lattice

With the mass of its electrons.
"""

import numpy as np
from hamiltonian import Hamiltonian

OPTIONS = {'hop': {'name': 'Between neighbours (eV)', 'value': -1.0, 'range': [-3, -0.1]}}
A = 4.0


def build(options):
    h = Hamiltonian([[A, 0], [0, A]], [('s', (0, 0))])
    return h.pairs(lambda d, a, b: options['hop'], reach=A + 0.1)


def results(h, options):
    k = np.linspace(0, 0.5, 51)
    e = h.bands([[x, 0, 0] for x in k])[:, 0]
    step = 2 * np.pi * k[1] / A
    bend = 2 * (e[1] - e[0]) / step**2
    return {
        'numbers': [['Effective mass at the bottom', 7.62 / bend, 'm_e']],
        'curves': [{'title': 'Lowest band', 'x': 2 * np.pi * k / A, 'y': e, 'xlabel': 'k (1/A)', 'ylabel': 'Energy (eV)'}],
    }
\`\`\`

The form of the results is the same as for [your own calculations](#/guide/own).

## Can I trust it?

A model answers for the terms that are in it. Three checks help:

- **Known limits**: set your new term to zero and see that the old bands come back.
- **Symmetry**: a model that should be the same with time reversed has pairs of bands at Γ. If Studio gives a Chern number where you expect a Z2 number, a term breaks that symmetry.
- **Size**: energies of a fit or of a paper belong to the orbitals they were made for. Do not mix two sources.
`,
  },
  {
    id: 'trouble',
    group: 'Help',
    title: 'When something goes wrong',
    text: `
Studio translates the common error messages and says what to try. The original text is always one click below.

## The loop does not settle

- **Zigzag**: charge sloshes back and forth. Take smaller steps: a button on the page of the failed run does it, and so does the switch under *Method*, *Expert settings*. For a metal, more smearing helps too.
- **Flat at a high value**: a magnetic state is undecided, or the structure is unreasonable. Look at it in 3D.
- **Never starts to fall**: too few empty bands, or a wrong pseudopotential.

## It ends at once

- *Not enough memory*: fewer cores, a lower cutoff or the primitive cell.
- *No pseudopotential*: get the PseudoDojo set with one click in [Settings](#/settings), or use GPAW.
- *Atoms too close*: a structure file with disorder or in the wrong unit.

## The result looks odd

- **A metal that should have a gap**: check the functional ([Band gaps](#/guide/gaps)), the smearing and, for oxides, magnetism and U.
- **Unstable vibrations**: relax with the same settings first; then try a larger supercell.
- **A jagged spectrum**: more k-points.
- **Different numbers from a paper**: compare functional, spin-orbit coupling, lattice constant and pseudopotential, in this order.
`,
  },
];

page('guide', (box, r) => {
  const id = r.args[0] || 'start';
  const a = ARTICLES.find(x => x.id === id) || ARTICLES[0];
  const next = ARTICLES[ARTICLES.indexOf(a) + 1];
  add(box, [
    h('p.crumb.narrow', link('#/guide', 'Guide')),
    h(
      'article.article',
      id === 'words'
        ? [
            h('h1', 'Words explained'),
            Object.entries(GLOSSARY).map(([k, t]) => [h('h3', sentenceCase(k)), h('p', t)]),
          ]
        : [
            h('h1', a.title),
            article(a.text),
            next && h('p.next_', 'Next: ', link('#/guide/' + next.id, next.title)),
          ],
    ),
  ]);
});

LISTS.guide = root => {
  let now = null;
  let text = '';
  const body = byKeys(h('div.entries'));
  const draw = () => {
    const fits = a => words(text).every(w => `${a.title} ${a.text}`.toLowerCase().includes(w));
    const L = ARTICLES.filter(fits);
    const one = (id, title) =>
      h(
        'a.entry',
        { href: '#/guide/' + id, 'aria-current': id === now ? 'page' : null },
        h('span.what', title),
      );
    relist(
      body,
      [...new Set(L.map(a => a.group))].map(g => [
        h('h3', g),
        L.filter(a => a.group === g).map(a => one(a.id, a.title)),
      ]),
      !text && [h('h3', 'Look up'), one('words', 'Words explained')],
      !L.length && h('p.muted.small', 'No article says that.'),
    );
  };
  add(root, [
    listHead(
      'Guide',
      listSearch('Search the guide', '', v => {
        text = v;
        draw();
      }),
    ),
    body,
  ]);
  return {
    mark(r) {
      now = r.args[0] || (ROOM.matches ? 'start' : null);
      draw();
      reveal(root);
    },
  };
};
