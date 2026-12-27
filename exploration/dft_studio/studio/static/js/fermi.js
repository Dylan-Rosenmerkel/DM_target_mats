/* The Fermi surface of a metal inside its first Brillouin zone: one colour for each band, or the speed of the electrons. */
import { ramp, rgb } from './colors.js';
import { clear, css, h } from './dom.js';
import { seg } from './fields.js';
import { fmt } from './text.js';
import { bzView } from './viewer.js';

export const bytes = s => Uint8Array.from(atob(s), c => c.charCodeAt(0)).buffer;

/* a sheet as the server packs it (fermi_surface.packed) -> arrays for the viewer */
export function fermiSheet(q, size) {
  const short = new Int16Array(bytes(q.pos));
  const nor = Float32Array.from(new Int8Array(bytes(q.nor)), x => x / 127);
  return {
    pos: Float32Array.from(short, x => (x * size) / 32767),
    nor,
    speed: Float32Array.from(new Uint8Array(bytes(q.fast)), x => x / 255),
  };
}

/* alone: the picture without the choices */
export function fermiView(b, d, alone) {
  const sheets = b.sheets.map((q, i) => ({
    ...q,
    ...fermiSheet(q, b.size),
    slot: `--s${(i % 8) + 1}`,
    on: true,
  }));
  let mode = 'band';
  const mesh = q => {
    const m = { pos: q.pos, nor: q.nor, alpha: 1 };
    if (mode === 'band') return { ...m, color: rgb(css(q.slot)) };
    m.colors = new Float32Array(q.pos.length);
    q.speed.forEach((s, i) =>
      m.colors.set(
        ramp(0.15 + 0.85 * s).map(c => c / 255),
        3 * i,
      ),
    );
    return m;
  };
  const v = bzView(b.zone, { height: 420, meshes: sheets.map(mesh) });
  const draw = () => {
    v.meshes = sheets.filter(q => q.on).map(mesh);
    v.draw();
  };
  const name = q => `Band ${q.band + 1}` + (b.spins === 2 ? (q.spin ? ' ↓' : ' ↑') : '');
  const swatches = [];
  const list = h(
    'div.sheets',
    sheets.map(q => {
      const dot = h('i');
      swatches.push([dot, q]);
      return h(
        'button',
        {
          type: 'button',
          'aria-pressed': 'true',
          onclick: e => {
            q.on = !q.on;
            e.currentTarget.setAttribute('aria-pressed', String(q.on));
            draw();
          },
        },
        dot,
        h('span', name(q)),
        h('span.muted', q.kind),
      );
    }),
  );
  const scale = h('div');
  const legend = () => {
    for (const [dot, q] of swatches)
      dot.style.background = mode === 'band' ? `var(${q.slot})` : 'var(--ink3)';
    const stops = [0, 0.25, 0.5, 0.75, 1].map(t => `rgb(${ramp(0.15 + 0.85 * t).map(Math.round)})`);
    clear(
      scale,
      mode === 'speed' && [
        h('div.scale', { style: { background: `linear-gradient(90deg, ${stops})` } }),
        h('div.ends', h('span', '0'), h('span', `${fmt(b.fastest / 1e6, 3)} × 10⁶ m/s`)),
      ],
    );
  };
  legend();
  if (alone) return v.el;
  return h(
    'div.grid.view',
    v.el,
    h(
      'div.gap',
      seg(
        [
          ['band', 'By band'],
          ['speed', 'By speed'],
        ],
        mode,
        m => {
          mode = m;
          legend();
          draw();
        },
        'Colour',
      ),
      scale,
      list,
      h('p.muted.small', 'Drag to turn it. Press a band to hide it.'),
      h(
        'a.small',
        { href: '/api/bxsf?id=' + encodeURIComponent(d.job.id), download: '' },
        'For XCrySDen or FermiSurfer (BXSF)',
      ),
    ),
  );
}
