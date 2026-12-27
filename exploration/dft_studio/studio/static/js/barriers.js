/* Hops of atoms: the page that sets one up, and the picture of the path that a finished run shows. */
import { api, later } from './api.js';
import { chart } from './charts.js';
import { errorBox, guard, into } from './dialogs.js';
import { add, clear, h } from './dom.js';
import { field, numField, seg, select } from './fields.js';
import { pickDialog } from './picker.js';
import { head, items, link, more, table } from './pieces.js';
import { cellOf, compute } from './places.js';
import { go, page } from './route.js';
import { S } from './state.js';
import { ATOMS, fmt, sentenceCase } from './text.js';
import { viewer } from './viewer.js';

/* The crystal with a slider that leads the atoms along a way. film: {view, off, movers} from the server, with one list of displacements per picture;
   at: where each picture lies on the way, 0 to 1. say(x): the line under the slider. seconds: length of the film. loop: start again at its end.
   look: from where. each(viewer): last touches. bare: without the row of buttons in the picture. running: starts by itself. */
export function wayView(
  { view: d, off, movers },
  { at, say, height = 380, first = 0, seconds = 3, loop = false, look, each, bare = false, running = false },
) {
  const moving = new Set(movers);
  /* an atom that travels far leaves its bonds behind; in a molecule they come along */
  const crystal = !d.nocell;
  const held = b => !moving.has(b[0]) && !moving.has(b[1]);
  const v = viewer(
    crystal
      ? {
          ...d,
          bonds: d.bonds.filter(held),
          near: (d.near || []).filter(held),
          links: (d.links || []).filter(held),
        }
      : d,
    {
      height,
      bare,
      piece: !crystal,
    },
  );
  if (crystal) v.mark = moving;
  if (look) v.look(...look);
  if (each) each(v);
  if (crystal) v.zoom = v.start = 1.35; // the box of a crystal fills the picture better than a ball around it
  v.faded = crystal && moving.size > 0;
  const where = at || off.map((_, i) => i / (off.length - 1));
  const line = h('span.muted.small', { 'aria-live': 'polite' });
  const place = x => {
    let i = 0;
    while (i < where.length - 2 && where[i + 1] < x) i++;
    const f = Math.min(1, Math.max(0, (x - where[i]) / (where[i + 1] - where[i])));
    v.off = off[i].map((p, a) => p.map((y, c) => (1 - f) * y + f * off[i + 1][a][c]));
    v.draw();
    line.textContent = say ? say(x) : '';
  };
  const slide = h('input', {
    type: 'range',
    min: 0,
    max: 1,
    step: 0.005,
    value: first,
    'aria-label': 'Place on the way',
    style: { flex: 1 },
    oninput: () => {
      stop();
      place(+slide.value);
    },
  });
  let timer = null;
  const button = h('button.sm', { type: 'button', onclick: () => (timer ? stop() : play()) }, 'Play');
  const stop = () => {
    cancelAnimationFrame(timer);
    timer = null;
    button.textContent = 'Play';
  };
  const play = () => {
    const from = performance.now() - (+slide.value % 1) * 1000 * seconds;
    button.textContent = 'Stop';
    const step = now => {
      if (!v.el.isConnected) return stop();
      if (!v.seen) return (timer = requestAnimationFrame(step)); // scrolled out of the window
      const t = (now - from) / (1000 * seconds);
      const x = loop ? t % 1 : Math.min(1, t);
      slide.value = x;
      place(x);
      if (!loop && x === 1) return stop();
      timer = requestAnimationFrame(step);
    };
    timer = requestAnimationFrame(step);
  };
  place(first);
  if (running) play();
  return h('div', v.el, h('div.row', { style: { marginTop: '10px' } }, button, slide), line);
}

/* ---- the page of a finished run */
export function barrierView(d) {
  const x = d.extra.barrier;
  const total = x.pictures.s[x.pictures.s.length - 1];
  const energy = f => {
    const s = f * total;
    const next = x.curve.s.findIndex(y => y >= s);
    const i = next < 0 ? x.curve.s.length - 1 : Math.max(1, next); // rounding may put the end just beyond the curve
    const [a, b] = [i - 1, i];
    return (
      x.curve.E[a] + ((x.curve.E[b] - x.curve.E[a]) * (s - x.curve.s[a])) / (x.curve.s[b] - x.curve.s[a])
    );
  };
  const asked = x.pictures.asked && new Set(x.pictures.asked);
  const dots = (name, keep, more) => {
    const n = x.pictures.s.map((_, i) => i).filter(keep);
    return {
      name,
      x: n.map(i => x.pictures.s[i]),
      y: n.map(i => x.pictures.E[i]),
      slot: 0,
      points: true,
      ...more,
    };
  };
  const top = x.pictures.pass == null ? null : x.pictures.s[x.pictures.pass];
  const rate = (y, label, file, read) =>
    chart({
      read,
      series: [{ x: x.T, y, slot: 0 }],
      x: { label: 'Temperature (K)' },
      y: { label, log: true, lim: [Math.max(1e-12, Math.min(...y.filter(v => v > 0))), Math.max(...y)] },
      vlines: [{ x: 300, label: '300 K' }],
      file: d.job.id + file,
    });
  return h(
    'div.gap',
    chart({
      series: [
        { name: 'Along the path', x: x.curve.s, y: x.curve.E, slot: 0 },
        dots(asked ? 'DFT' : 'Computed', i => !asked || asked.has(i)),
        asked &&
          asked.size < x.pictures.s.length &&
          dots('Learned from DFT', i => !asked.has(i), { ring: true }),
      ].filter(Boolean),
      x: { label: 'Way of the atoms (Å)' },
      y: { label: 'Energy above the start (eV)' },
      vlines: top == null ? [] : [{ x: top, label: 'top of the way' }],
      read:
        'The energy while the atoms move from one resting place to the next. The top is the pass: its height decides how often the atoms get across. ' +
        (asked
          ? 'Full dots are answers of DFT. Open dots come from forces that were learned from these answers.'
          : 'Each dot is one computed arrangement.'),
      file: d.job.id + '-path',
      height: 300,
    }),
    wayView(x.film, {
      at: x.pictures.s.map(s => s / total),
      say: f => `${fmt(f * total, 3)} Å on the way, ${fmt(energy(f), 3)} eV above the start`,
      first: top == null ? 0 : top / total,
    }),
    h(
      'div.stack',
      more('Hops against temperature', x.once ? `one a second at ${fmt(x.once, 3)} K` : '', () =>
        rate(
          x.rate,
          'Hops per second',
          '-hops',
          'How often one atom gets across at each temperature. Every step on the axis is a large factor: a little warmth makes a great difference.',
        ),
      ),
      x.diffusion &&
        more('Diffusion against temperature', 'by hops of this kind', () =>
          h(
            'div',
            rate(x.diffusion, 'Diffusion coefficient (cm²/s)', '-diffusion'),
            h(
              'p.muted.small',
              d.job.extra.kind === 'vacancy'
                ? 'This is how fast the gap wanders. The atoms themselves are slower by the share of places that are empty.'
                : 'For one extra atom that finds no other in its way.',
            ),
          ),
        ),
      x.vibrations &&
        more('Vibrations of the moving atom', 'at the start and on the pass', () =>
          h(
            'div',
            table(
              ['', 'THz', '', ''],
              [
                ['At the start', ...x.vibrations.start.map(f => fmt(f, 3))],
                ['On the pass', ...x.vibrations.pass.map(f => (f < 0 ? `${fmt(-f, 3)} i` : fmt(f, 3)))],
              ],
            ),
            h('p.muted.small', 'An i marks the direction in which the energy falls: the way over the pass.'),
          ),
        ),
    ),
  );
}

/* ---- the page that sets one up */
const HOPS = {
  vacancy: ['A gap moves', 'A neighbour jumps into the empty place.'],
  interstitial: ['An extra atom moves', 'It jumps from one hole of the crystal to the next.'],
  ends: ['My own start and end', 'From this structure to another one with the same atoms.'],
  mirror: ['It turns inside out', 'Every atom goes to its mirror image, like an umbrella in the wind.'],
};
const SMALL_ATOMS = ['Li', 'H', 'Na', 'O', 'N', 'C'];

page('hops', async (box, r) => {
  const id = r.q.m || S.mem.hop?.id || 'cur-Al-fcc';
  const rec = S.boot.materials.find(m => m.id === id) || {};
  let host;
  try {
    const p = await cellOf(id);
    const molecule = p.character === 'molecule';
    host = await api('structure', {
      structure: p.structure,
      ops: molecule ? [] : [{ op: 'conventional' }],
    });
    host.molecule = molecule;
  } catch (e) {
    add(box, [head('Hops and barriers'), errorBox(e)]);
    return;
  }
  const q = S.mem.hop?.id === id ? S.mem.hop : (S.mem.hop = { id, length: 8, choice: 0, charge: 0 });
  q.kind ||= host.molecule ? 'mirror' : r.q.kind || 'vacancy';
  const { sites } = host;
  if (!sites.some(s => s.index === q.index)) q.index = sites[0].index;
  const form = h('div.panel.gap');
  const out = h('div');
  let voids = null;
  const ready = () => (q.kind === 'interstitial' ? q.pos : q.kind === 'ends' ? q.end : true);
  const build = later(() => {
    if (!ready()) return clear(out);
    return into(out, async () => {
      const d = await api('tools/hop', { ...q, structure: host.structure });
      return hopView(d, q, rec, choice => {
        q.choice = choice;
        build();
      });
    });
  }, 300);
  const change = (k, v) => {
    q[k] = v;
    q.choice = 0;
    drawForm();
    build();
  };
  const drawForm = () => {
    clear(
      form,
      h(
        'div.row.between',
        h('h2', rec.name || host.info.formula),
        h(
          'button',
          { onclick: () => pickDialog('Material', m => go('hops?m=' + m.id)) },
          'Change the material',
        ),
      ),
      seg(
        (host.molecule ? ['mirror', 'ends'] : ['vacancy', 'interstitial', 'ends']).map(k => [k, HOPS[k][0]]),
        q.kind,
        v => change('kind', v),
        'Kind of hop',
      ),
      h('p.muted.small', HOPS[q.kind][1]),
      h(
        'div.fields',
        q.kind === 'vacancy' &&
          sites.length > 1 &&
          field(
            'Which atom',
            select(
              sites.map(s => [
                s.index,
                `${s.element} (${s.count === 1 ? 'one' : `${s.count} alike`} in the cell)`,
              ]),
              q.index,
              v => change('index', +v),
            ),
          ),
        q.kind === 'interstitial' &&
          h(
            'div.f',
            h('span', 'Resting place'),
            voids
              ? select(
                  voids.map((x, i) => [i, `${i + 1}: ${x.neighbours.replace(/ A$/, ' Å')}`]),
                  q.void || 0,
                  v => {
                    q.pos = voids[+v].pos;
                    change('void', +v);
                  },
                )
              : h('span.muted.small', 'Looking for empty places…'),
          ),
        q.kind === 'interstitial' && elementField(q, SMALL_ATOMS, build),
        ['vacancy', 'interstitial'].includes(q.kind) &&
          numField(
            'Cell edge (Å)',
            q.length,
            v => {
              if (v >= 4) {
                q.length = v;
                build();
              }
            },
            { min: 5, step: 1 },
            'At least this long',
          ),
      ),
      q.kind === 'ends' && endPicker(q, build),
    );
    if (q.kind === 'interstitial' && !voids)
      guard(async () => {
        voids = (await api('tools/voids', { structure: host.structure })).sites;
        if (!voids.length) {
          add(
            clear(out),
            h('div.msg.warn', 'This crystal has no hole that is large enough for an extra atom.'),
          );
          return;
        }
        q.pos = voids[q.void || 0].pos;
        q.element ||= 'Li';
        drawForm();
        build();
      })();
  };
  add(box, [
    head(
      'Hops and barriers',
      'How high is the hill between two places of an atom, and how often does it get over?',
    ),
    form,
    h('div', { style: { marginTop: '28px' } }, out),
  ]);
  drawForm();
  build();
});

/* an element: typed, or one of a few */
function elementField(q, few, changed) {
  const take = v => {
    q.element = el.value = v;
    changed();
  };
  const el = h('input', {
    value: q.element || 'Li',
    maxlength: 2,
    size: 4,
    'aria-label': 'Element',
    style: { width: '74px' },
    oninput: () => /^[A-Z][a-z]?$/.test(el.value.trim()) && take(el.value.trim()),
  });
  return h(
    'div.f',
    h('span', 'Element'),
    h(
      'div.row',
      el,
      h(
        'div.chips',
        few.map(e => h('button.chip', { type: 'button', onclick: () => take(e) }, e)),
      ),
    ),
  );
}

/* the structure at the end of the way: a file or a finished run */
function endPicker(q, changed) {
  const name = h(
    'span.muted.small',
    q.endName || 'CIF, POSCAR, XYZ or another structure file with the same atoms',
  );
  const file = h('input', {
    type: 'file',
    hidden: true,
    onchange: guard(async () => {
      const f = file.files[0];
      if (!f) return;
      const d = await api('structure', { text: await f.text(), format: 'auto' });
      q.end = d.structure;
      name.textContent = q.endName = `${f.name}: ${d.info.formula}`;
      changed();
    }),
  });
  return h(
    'div.row',
    file,
    h('button', { type: 'button', onclick: () => file.click() }, 'Open the end'),
    name,
  );
}

function hopView(d, q, rec, choose) {
  const x = d.extra;
  const name = `${rec.name || d.info.formula}: ${x.title}`;
  const tight = d.moves.length > 0 && d.moves[Math.min(q.choice, d.moves.length - 1)].room < 0.4;
  return h(
    'div.grid.view',
    wayView(d.film, {
      say: () => 'The straight way. The calculation finds the easiest one.',
      height: 400,
    }),
    h(
      'div.gap',
      h('h2', sentenceCase(x.title)),
      d.moves.length > 1 &&
        field(
          'Hop to',
          select(
            d.moves.map((m, i) => [
              i,
              `${['the nearest place', 'the second nearest', 'the third nearest', 'the fourth nearest', 'the fifth nearest'][i]}, ${fmt(m.length, 3)} Å (${m.count} alike)`,
            ]),
            Math.min(q.choice, d.moves.length - 1),
            v => choose(+v),
          ),
        ),
      items([
        { label: 'Length of the hop', value: x.length, unit: 'Å' },
        { label: 'Cell', value: ATOMS(d.info.natoms) },
      ]),
      tight &&
        h(
          'div.msg.warn',
          'This way leads almost through another atom. A shorter hop will be easier, or a detour.',
        ),
      d.info.natoms > 100 && h('div.msg.warn', 'A cell this big takes many hours on a desktop.'),
      h(
        'div.row',
        h(
          'button.primary',
          { onclick: () => compute('barrier', d, name, x, rec.gap_exp) },
          'Calculate the barrier',
        ),
      ),
      h(
        'div.stack',
        more('What the calculation does', 'and how far to trust it', () =>
          h(
            'div',
            h(
              'p',
              'Both ends are relaxed. Then a chain of pictures of the crystal is stretched between them, and every picture slides downhill to the side until the chain lies in the valley that leads over the pass. The highest picture climbs to the top.',
            ),
            h(
              'p',
              'At the end the atom is shaken a little at the start and on the pass. That gives the number of attempts per second, and shows whether the pass is a true one.',
            ),
            link('#/guide/hops', 'More about hops'),
          ),
        ),
        !x.molecule &&
          more('Charge of the cell', x.charge ? fmt(x.charge) : 'neutral', () =>
            h(
              'div',
              h(
                'p',
                'In insulators gaps and extra ions usually carry a charge: a missing Li⁺ leaves −1, a missing O²⁻ leaves +2. The same charge at every point of the way costs no correction.',
              ),
              numField('Charge (e)', q.charge, v => {
                q.charge = Math.round(v);
                choose(q.choice);
              }),
            ),
          ),
      ),
    ),
  );
}
