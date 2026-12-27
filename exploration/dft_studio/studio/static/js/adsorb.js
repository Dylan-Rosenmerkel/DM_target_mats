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
    into(picture, async () => {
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
      });
    });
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

export function landingBuilder(id) {
  const old = S.mem.landing;
  const q = (S.mem.landing =
    old && (!id || old.id === id)
      ? old
      : {
          layer: true,
          thickness: 8,
          guest: 'atom:H',
          pose: '',
          turn: 0,
          apart: 5,
          ...old,
          /* another crystal has other faces and other places */
          id: id || (old && old.id) || 'cur-C-graphite',
          hkl: null,
          cut: 0,
          chosen: null,
          hold: null,
        });
  /* a structure taken from a run has no entry in the library: its formula stands in for a name */
  const m = S.boot.materials.find(x => x.id === q.id) || { id: q.id, name: '' };
  const heading = h('h2');
  const top = h('div.panel.gap');
  const cutting = h('div');
  const out = h('div');
  const known = S.boot.guests;
  const guestName = () =>
    q.guest.startsWith('atom:')
      ? (known.find(g => g[0] === q.guest) || [0, q.guest.slice(5)])[1]
      : (known.find(g => g[0] === q.guest) || [0, nameOf(q.guest)])[1];
  /* another guest or another surface has other places and other poses */
  const fresh = more => {
    Object.assign(q, { chosen: null }, more);
    draw();
  };
  const build = later(
    () =>
      into(out, async () => {
        const host = await cellOf(q.id);
        m.name = m.name || host.info.formula;
        heading.textContent = hostName(m);
        const { layer, ...request } = q;
        const flat = host.info.flat;
        const cut = !flat && !(layer && host.character === 'layered');
        if (cut && !q.hkl) q.hkl = request.hkl = (await api('tools/face', { structure: host.structure })).hkl;
        const d = await api('tools/adsorb', {
          ...request,
          layer: layer && host.character === 'layered',
          structure: host.structure,
        });
        clear(cutting, surfaceFields(host, cut, d.extra.cuts || []));
        return result(d, cut, host);
      }),
    300,
  );
  const surfaceFields = (host, cut, cuts) => [
    host.character === 'layered' &&
      field(
        'It lands on',
        seg(
          [
            [true, 'One layer'],
            [false, 'A cut face'],
          ],
          q.layer,
          v => fresh({ layer: v }),
          'It lands on',
        ),
      ),
    cut &&
      h(
        'div.fields',
        millerField('Face', q.hkl, v => {
          Object.assign(q, { hkl: v, cut: 0, chosen: null });
          build();
        }),
        numField(
          'Thickness (Å)',
          q.thickness,
          v => {
            if (v > 3) {
              q.thickness = v;
              build();
            }
          },
          { min: 4, step: 1 },
        ),
        cuts.length > 1 &&
          field(
            'Where to cut',
            select(
              cuts.map((x, i) => [String(i), x]),
              String(Math.min(q.cut, cuts.length - 1)),
              k => {
                Object.assign(q, { cut: +k, chosen: null });
                build();
              },
            ),
          ),
      ),
  ];

  function result(d, cut, host) {
    const x = d.extra.adsorb;
    const taken = new Set(x.places.map(p => p.name));
    const { view } = d;
    const guest = view.owner.map(a => a >= x.bare);
    /* the guest still has to find its place: no bonds to the surface yet */
    const v = viewer(
      { ...view, bonds: view.bonds.filter(b => guest[b[0]] === guest[b[1]]) },
      { height: 400, piece: true },
    );
    v.look(...FROM_ABOVE);
    v.zoom = v.start = 1.45; // a flat piece leaves room above and below
    stress(
      v,
      view.owner.map((a, i) => i).filter(i => guest[i]),
    );
    const home = x.places[0].positions;
    const height = d.structure.atoms.slice(0, x.bare).map(p => p[3] * d.structure.cell[2][2]);
    const thick = Math.max(...height) - Math.min(...height);
    const stand = p => {
      v.off = view.owner.map(a =>
        a < x.bare ? [0, 0, 0] : p.positions[a - x.bare].map((y, c) => y - home[a - x.bare][c]),
      );
      v.draw();
    };
    const choose = p => {
      const now = d.places.filter(y => (y === p ? !taken.has(y.name) : taken.has(y.name))).map(y => y.name);
      if (!now.length) return toast('At least one place is needed.');
      q.chosen = now;
      build();
    };
    const plane = cut ? `, (${q.hkl.join('')}) face` : '';
    const layer = !cut && !host.info.flat ? ', one layer' : '';
    // 'Water, H2O' in the menu, H2O in a title
    const name = `${guestName().split(', ').pop()} on ${hostName(m)}${layer}${plane}`;
    return h(
      'div.grid.view',
      h('div', v.el, h('p.muted.small', 'Point at a place in the list to see the guest there.')),
      h(
        'div.gap',
        h('h2', name),
        h(
          'div',
          h('p.muted.small', 'Places it starts from. Those that the crystal repeats are listed once.'),
          h(
            'div.places',
            d.places.map(p =>
              h(
                'div',
                { onmouseenter: () => stand(p), onfocusin: () => stand(p) },
                check(p.name, taken.has(p.name), () => choose(p), p.what),
              ),
            ),
          ),
        ),
        items(
          [
            { label: 'Size', value: ATOMS(d.info.natoms) },
            {
              label: 'Room for each guest',
              value: x.repeat.join(' × '),
              note: 'cells of the surface',
            },
            x.held.length > 0 &&
              !host.info.flat && {
                label: 'Held still',
                value: ATOMS(x.held.length),
                note: 'the lower half, which stands for the crystal below',
              },
          ].filter(Boolean),
        ),
        /* a structure that came flat: a layer of its own, or a slab that stands for a crystal? */
        host.info.flat &&
          thick > 3.5 &&
          check(
            'Hold the lower half still',
            x.held.length > 0,
            v => {
              q.hold = v;
              build();
            },
            `For a slab that stands for a thick crystal${x.held.length ? `: ${ATOMS(x.held.length)} stay where they are` : ''}. Leave it off for a layer.`,
          ),
        h(
          'div.row',
          h(
            'button.primary',
            { onclick: () => compute('adsorb', d, name, d.extra, m.gap_exp) },
            'Find out where it sticks',
          ),
          h(
            'button',
            {
              onclick: guard(async () =>
                save(
                  'surface.cif',
                  (await api('tools/export', { structure: d.structure, format: 'cif' })).text,
                ),
              ),
            },
            'Download CIF',
          ),
        ),
      ),
    );
  }

  const guestFields = async box => {
    const poses = q.guest.startsWith('atom:') ? [] : (await api('tools/poses', { guest: q.guest })).poses;
    if (poses.length && !poses.some(p => p[0] === q.pose)) [[q.pose]] = poses;
    clear(
      box,
      poses.length > 0 &&
        h(
          'div.fields',
          field(
            'How it meets the surface',
            select(poses, q.pose, v => {
              q.pose = v;
              build();
            }),
          ),
          numField(
            'Turned by (°)',
            q.turn,
            v => {
              q.turn = v ?? 0;
              build();
            },
            { step: 15 },
          ),
        ),
    );
  };

  function draw() {
    const atom = q.guest.startsWith('atom:');
    const listed = known.some(g => g[0] === q.guest);
    const more_ = h('div');
    clear(
      top,
      h(
        'div.row.between',
        heading,
        h(
          'button',
          { onclick: () => pickDialog('Surface of which crystal?', x => go('interfaces?land=' + x.id)) },
          'Change the crystal',
        ),
      ),
      cutting,
      h(
        'div.fields',
        field(
          'What lands on it',
          select(
            [
              ...known,
              ...(listed ? [] : [[q.guest, guestName()]]),
              [OTHER_ATOM, 'Another atom…'],
              [OTHER_MOLECULE, 'Another molecule…'],
            ],
            q.guest,
            v => {
              if (v === OTHER_MOLECULE)
                pickDialog('Which molecule?', x => fresh({ guest: x.id, pose: '' }), { filter: 'molecule' });
              else fresh({ guest: v === OTHER_ATOM ? 'atom:C' : v, pose: '' });
            },
          ),
        ),
        atom &&
          !listed &&
          field(
            'Element',
            h('input', {
              value: q.guest.slice(5),
              maxLength: 2,
              onchange: e => {
                const t = e.target.value.trim();
                fresh({ guest: `atom:${t[0] ? t[0].toUpperCase() + t.slice(1).toLowerCase() : ''}` });
              },
            }),
          ),
        numField(
          'Distance between copies (Å)',
          q.apart,
          v => {
            if (v > 1) {
              q.apart = v;
              build();
            }
          },
          { min: 2, step: 1 },
          'The cell repeats, and the guest with it. Short distances describe a crowded surface, long ones a single guest.',
        ),
      ),
      more_,
    );
    guard(guestFields)(more_).then(build);
  }
  draw();
  return h('div', top, h('div', { style: { marginTop: '28px' } }, out));
}
