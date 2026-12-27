/* An atom or a molecule on a surface: the page that puts it there, and the picture of where it came to rest. */
import { api, later } from './api.js';
import { wayView } from './barriers.js';
import { guard, into, save, toast } from './dialogs.js';
import { clear, h } from './dom.js';
import { check, field, numField, seg, select } from './fields.js';
import { kindOf, pickDialog } from './picker.js';
import { items } from './pieces.js';
import { cellOf, compute, millerField, nameOf } from './places.js';
import { go } from './route.js';
import { S } from './state.js';
import { ATOMS, fmt, sentence } from './text.js';
import { viewer } from './viewer.js';

const FROM_ABOVE = [
  [0.35, 1, 0.42],
  [0, 0, 1],
];
/* 'C (graphite)': several crystals share one formula */
const hostName = m => {
  const kind = kindOf(m);
  return kind && kind.length < 24 && !/type|space group/.test(kind)
    ? `${m.name} (${sentence(kind)})`
    : m.name;
};
const evText = (x, n = 2) => `${x < 0 ? '−' : ''}${Math.abs(x).toFixed(n)} eV`;

/* the guest stands out: a single atom in orange, a molecule in the colours of its elements, on a pale surface */
function stress(v, guest) {
  if (guest.length === 1) v.mark = new Set(guest);
  else v.guest = new Set(guest);
}

/* ---- the page of a finished run */
/* one bar for each place, as long as the guest holds there; a click shows it in the picture */
function placeBars(L, chosen, on) {
  const most = Math.max(...L.map(p => Math.abs(p.energy)), 0.01);
  const rows = L.map((p, i) =>
    h(
      'button.hold',
      {
        type: 'button',
        'aria-pressed': String(i === chosen),
        onclick: () => {
          rows.forEach((r, j) => r.setAttribute('aria-pressed', String(i === j)));
          on(i);
        },
      },
      h('span', p.name),
      h(
        'span.track',
        h('i', {
          style: {
            width: `${(100 * Math.abs(p.energy)) / most}%`,
            background: p.energy < 0 ? 'var(--s1)' : 'var(--ink3)',
          },
        }),
      ),
      h('b', evText(p.energy)),
    ),
  );
  return h('div.holds', { role: 'group', 'aria-label': 'Place where the guest starts' }, rows);
}

/* the guest on its way to where it rests, from place n */
export async function landingFilm(d, n, more = {}) {
  const film = await api(`landed?id=${encodeURIComponent(d.job.id)}&n=${n}`);
  return wayView(film, {
    first: 1,
    seconds: 2,
    look: FROM_ABOVE,
    each: v => {
      stress(v, film.movers);
      v.zoom = v.start = 1.45;
    },
    say: f =>
      f > 0.995 ? 'At rest' : f < 0.005 ? 'Where it was put' : 'On its way, drawn as a straight line',
    ...more,
  });
}

export function adsorbView(d) {
  const x = d.extra.adsorb;
  if (!x) return null;
  const L = x.places.filter(p => 'energy' in p);
  const best = L.indexOf(x.places[x.best]);
  const picture = h('div');
  const words = h('p', { 'aria-live': 'polite' });
  const show_ = n => {
    const p = L[n];
    const moved = p.slid > 0.45;
    clear(
      words,
      h('b', p.name),
      moved
        ? `: not held here. It slides ${fmt(p.slid, 2)} Å away and ends ${p.ends === 'between the places' ? 'between the places' : `at “${sentence(p.ends)}”`}.`
        : `: ${p.what}. `,
      !moved &&
        `The nearest atom is ${p.bond[1]}, ${p.bond[2].toFixed(2)} Å away, and ${p.lifted} of the surface moves by ${p.lifts.toFixed(2)} Å.`,
    );
    into(picture, () => landingFilm(d, n));
  };
  show_(best);
  return h(
    'div.grid.view',
    picture,
    h(
      'div.gap',
      placeBars(L, best, show_),
      words,
      h(
        'p.muted.small',
        'The longer the bar, the more firmly it holds. Click a place to see it, and press Play to watch the guest settle.',
      ),
    ),
  );
}

/* ---- the page that sets one up */
const OTHER_ATOM = 'other atom';
const OTHER_MOLECULE = 'other molecule';

/* a new page starts with these; what was chosen before is kept in S.mem.landing */
const START = { layer: true, thickness: 8, guest: 'atom:H', pose: '', turn: 0, apart: 5 };
/* another crystal has other faces and other places */
const NO_FACE = { hkl: null, cut: 0, chosen: null, hold: null };
const isAtom = guest => guest.startsWith('atom:');

/* q: what is asked for. A crystal in layers can offer one layer or a cut face; anything else is cut, unless it is flat already */
class Landing {
  constructor(id) {
    const old = S.mem.landing;
    const same = old && (!id || old.id === id);
    this.q = S.mem.landing = same
      ? old
      : { ...START, ...old, id: id || old?.id || 'cur-C-graphite', ...NO_FACE };
    /* a structure taken from a run has no entry in the library: its formula stands in for a name */
    this.host = S.boot.materials.find(x => x.id === this.q.id) || { id: this.q.id, name: '' };
    this.heading = h('h2');
    this.form = h('div.panel.gap');
    this.cutting = h('div');
    this.out = h('div');
    this.build = later(() => into(this.out, () => this.ask()), 300);
    this.el = h('div', this.form, h('div', { style: { marginTop: '28px' } }, this.out));
    this.drawForm();
  }
  /* a choice that changes the structure but not the form */
  set(change) {
    Object.assign(this.q, change);
    this.build();
  }
  /* another guest or another surface has other places and other poses */
  fresh(change) {
    Object.assign(this.q, { chosen: null }, change);
    this.drawForm();
  }
  guestName() {
    const { guest } = this.q;
    const known = S.boot.guests.find(g => g[0] === guest);
    if (known) return known[1];
    return isAtom(guest) ? guest.slice(5) : nameOf(guest);
  }

  /* ---- the form */
  drawForm() {
    const { q } = this;
    const pose = h('div');
    clear(
      this.form,
      h(
        'div.row.between',
        this.heading,
        h(
          'button',
          { onclick: () => pickDialog('Surface of which crystal?', x => go('interfaces?land=' + x.id)) },
          'Change the crystal',
        ),
      ),
      this.cutting,
      h(
        'div.fields',
        this.guestFields(),
        numField(
          'Distance between copies (Å)',
          q.apart,
          v => v > 1 && this.set({ apart: v }),
          { min: 2, step: 1 },
          'The cell repeats, and the guest with it. Short distances describe a crowded surface, long ones a single guest.',
        ),
      ),
      pose,
    );
    guard(async () => clear(pose, await this.poseFields()))().then(this.build);
  }
  guestFields() {
    const { guest } = this.q;
    const known = S.boot.guests;
    const listed = known.some(g => g[0] === guest);
    const choose = v => {
      if (v === OTHER_MOLECULE)
        pickDialog('Which molecule?', x => this.fresh({ guest: x.id, pose: '' }), { filter: 'molecule' });
      else this.fresh({ guest: v === OTHER_ATOM ? 'atom:C' : v, pose: '' });
    };
    const element = e => {
      const t = e.target.value.trim();
      this.fresh({ guest: `atom:${t[0] ? t[0].toUpperCase() + t.slice(1).toLowerCase() : ''}` });
    };
    return [
      field(
        'What lands on it',
        select(
          [
            ...known,
            ...(listed ? [] : [[guest, this.guestName()]]),
            [OTHER_ATOM, 'Another atom…'],
            [OTHER_MOLECULE, 'Another molecule…'],
          ],
          guest,
          choose,
        ),
      ),
      isAtom(guest) &&
        !listed &&
        field('Element', h('input', { value: guest.slice(5), maxLength: 2, onchange: element })),
    ];
  }
  /* how a molecule meets the surface; an atom has no poses */
  async poseFields() {
    const { q } = this;
    const poses = isAtom(q.guest) ? [] : (await api('tools/poses', { guest: q.guest })).poses;
    if (!poses.length) return null;
    if (!poses.some(p => p[0] === q.pose)) [[q.pose]] = poses;
    return h(
      'div.fields',
      field(
        'How it meets the surface',
        select(poses, q.pose, pose => this.set({ pose })),
      ),
      numField('Turned by (°)', q.turn, v => this.set({ turn: v ?? 0 }), { step: 15 }),
    );
  }
  surfaceFields(layered, cut, cuts) {
    const { q } = this;
    const kinds = [
      [true, 'One layer'],
      [false, 'A cut face'],
    ];
    return [
      layered &&
        field(
          'It lands on',
          seg(kinds, q.layer, layer => this.fresh({ layer }), 'It lands on'),
        ),
      cut &&
        h(
          'div.fields',
          millerField('Face', q.hkl, hkl => this.set({ hkl, cut: 0, chosen: null })),
          numField('Thickness (Å)', q.thickness, v => v > 3 && this.set({ thickness: v }), {
            min: 4,
            step: 1,
          }),
          cuts.length > 1 &&
            field(
              'Where to cut',
              select(
                cuts.map((x, i) => [String(i), x]),
                String(Math.min(q.cut, cuts.length - 1)),
                k => this.set({ cut: +k, chosen: null }),
              ),
            ),
        ),
    ];
  }

  /* ---- the answer */
  async ask() {
    const { q, host } = this;
    const crystal = await cellOf(q.id);
    const { structure } = crystal;
    host.name = host.name || crystal.info.formula;
    this.heading.textContent = hostName(host);
    const { layer, ...request } = q;
    const layered = crystal.character === 'layered';
    const cut = !crystal.info.flat && !(layer && layered);
    if (cut && !q.hkl) q.hkl = request.hkl = (await api('tools/face', { structure })).hkl;
    const d = await api('tools/adsorb', { ...request, layer: layer && layered, structure });
    clear(this.cutting, this.surfaceFields(layered, cut, d.extra.cuts || []));
    return this.result(d, cut, crystal.info.flat);
  }
  result(d, cut, flat) {
    const { q, host } = this;
    const { held, repeat } = d.extra.adsorb;
    const picture = new LandingPicture(d);
    const face = cut ? `, (${q.hkl.join('')}) face` : '';
    const layer = !cut && !flat ? ', one layer' : '';
    // 'Water, H2O' in the menu, H2O in a title
    const name = `${this.guestName().split(', ').pop()} on ${hostName(host)}${layer}${face}`;
    const download = guard(async () => {
      const { text } = await api('tools/export', { structure: d.structure, format: 'cif' });
      save('surface.cif', text);
    });
    return h(
      'div.grid.view',
      h('div', picture.el, h('p.muted.small', 'Point at a place in the list to see the guest there.')),
      h(
        'div.gap',
        h('h2', name),
        this.placesList(d, picture),
        items(
          [
            { label: 'Size', value: ATOMS(d.info.natoms) },
            { label: 'Room for each guest', value: repeat.join(' × '), note: 'cells of the surface' },
            held.length > 0 &&
              !flat && {
                label: 'Held still',
                value: ATOMS(held.length),
                note: 'the lower half, which stands for the crystal below',
              },
          ].filter(Boolean),
        ),
        /* a structure that came flat: a layer of its own, or a slab that stands for a crystal? */
        flat &&
          picture.thickness > 3.5 &&
          check(
            'Hold the lower half still',
            held.length > 0,
            hold => this.set({ hold }),
            `For a slab that stands for a thick crystal${held.length ? `: ${ATOMS(held.length)} stay where they are` : ''}. Leave it off for a layer.`,
          ),
        h(
          'div.row',
          h(
            'button.primary',
            { onclick: () => compute('adsorb', d, name, d.extra, host.gap_exp) },
            'Find out where it sticks',
          ),
          h('button', { onclick: download }, 'Download CIF'),
        ),
      ),
    );
  }
  /* the places from which it starts, each with a tick */
  placesList(d, picture) {
    const taken = new Set(d.extra.adsorb.places.map(p => p.name));
    const turn = p => {
      const chosen = d.places.map(y => y.name).filter(n => (n === p.name) !== taken.has(n));
      if (chosen.length) this.set({ chosen });
      else toast('At least one place is needed.');
    };
    return h(
      'div',
      h('p.muted.small', 'Places it starts from. Those that the crystal repeats are listed once.'),
      h(
        'div.places',
        d.places.map(p =>
          h(
            'div',
            { onmouseenter: () => picture.stand(p), onfocusin: () => picture.stand(p) },
            check(p.name, taken.has(p.name), () => turn(p), p.what),
          ),
        ),
      ),
    );
  }
}
/* the surface with its guest, which can be shown at every place where it may start */
class LandingPicture {
  constructor({ view, structure, extra }) {
    const { bare, places } = extra.adsorb;
    this.owner = view.owner;
    this.bare = bare; // the number of atoms of the surface: the guest comes after them
    this.home = places[0].positions;
    const guest = view.owner.map(a => a >= bare);
    /* the guest still has to find its place: no bonds to the surface yet */
    const bonds = view.bonds.filter(b => guest[b[0]] === guest[b[1]]);
    this.v = viewer({ ...view, bonds }, { height: 400, piece: true });
    this.el = this.v.el;
    this.v.look(...FROM_ABOVE);
    this.v.zoom = this.v.start = 1.45; // a flat piece leaves room above and below
    stress(
      this.v,
      [...guest.keys()].filter(i => guest[i]),
    );
    const heights = structure.atoms.slice(0, bare).map(p => p[3] * structure.cell[2][2]);
    this.thickness = Math.max(...heights) - Math.min(...heights);
  }
  stand(p) {
    this.v.off = this.owner.map(a => {
      const i = a - this.bare;
      return i < 0 ? [0, 0, 0] : p.positions[i].map((y, c) => y - this.home[i][c]);
    });
    this.v.draw();
  }
}
export const landingBuilder = id => new Landing(id).el;
