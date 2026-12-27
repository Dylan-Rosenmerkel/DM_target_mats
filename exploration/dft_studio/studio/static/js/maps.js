/* A colour map over two axes, with its key, the value under the mouse, and export. */
import { howToRead } from './charts.js';
import { ramp } from './colors.js';
import { guard, save } from './dialogs.js';
import { clear, h } from './dom.js';
import { csvLine, drawn, svgText } from './figure.js';
import { S } from './state.js';
import { fmt } from './text.js';
import { niceTicks } from './ticks.js';

/* a colour map as columns: every pair of the axes with its value */
const mapRows = o => [
  [o.xlabel || 'x', o.ylabel || 'y', o.zlabel || 'value'],
  ...o.x.flatMap((x, i) => o.y.map((y, j) => [x, y, o.z[i][j]])),
];

export function heat(o) {
  const H = o.height || 320;
  const m = { l: 66, r: 14, t: 10, b: 40 };
  const file = o.file || 'map';
  const numbers = o.numbers || (o.z.length > 2 && (() => mapRows(o)));
  const tools = h(
    'div.tools',
    numbers &&
      h(
        'button',
        {
          title: 'Download the numbers',
          onclick: () => save(file + '.csv', numbers().map(csvLine).join('\n'), 'text/csv'),
        },
        'CSV',
      ),
    h('button', { title: 'Download as picture', onclick: guard(() => png()) }, 'PNG'),
  );
  const box = h('div.chart.map', o.title && h('div.ct', o.title), tools);
  const wrap = h('div', { style: { position: 'relative', height: H + 'px' } });
  const canvas = h('canvas', { style: { position: 'absolute', left: m.l + 'px', top: m.t + 'px' } });
  const over = h('div', { style: { position: 'absolute', inset: 0 } });
  const tip = h('div.tip', { hidden: true });
  wrap.append(canvas, over, tip);
  box.append(wrap);
  const top = o.max || o.z.reduce((m, row) => Math.max(m, ...row), 0) || 1;
  const x0 = o.x[0];
  const x1 = o.x[o.x.length - 1];
  const y0 = o.y[0];
  const y1 = o.ymax || o.y[o.y.length - 1];
  const find = (A, v) => {
    let a = 0;
    let b = A.length - 1;
    while (b - a > 1) {
      const c = (a + b) >> 1;
      if (A[c] > v) b = c;
      else a = c;
    }
    return a;
  };
  const value = (x, y) => {
    const i = find(o.x, x);
    const j = find(o.y, y);
    const u = Math.max(0, Math.min(1, (x - o.x[i]) / (o.x[i + 1] - o.x[i] || 1)));
    const v = Math.max(0, Math.min(1, (y - o.y[j]) / (o.y[j + 1] - o.y[j] || 1)));
    const A = o.z[i];
    const B = o.z[Math.min(i + 1, o.x.length - 1)];
    const k = Math.min(j + 1, o.y.length - 1);
    return (1 - u) * ((1 - v) * A[j] + v * A[k]) + u * ((1 - v) * B[j] + v * B[k]);
  };
  const shade = (x, y) => {
    const z = value(x, y);
    return ramp(
      o.log ? Math.max(0, 1 + Math.log10(Math.max(z, 1e-9) / top) / 3) : Math.sqrt(Math.max(z, 0) / top),
    );
  };
  let w = 0;
  const hh = H - m.t - m.b;
  function draw() {
    w = Math.max(40, (wrap.clientWidth || 600) - m.l - m.r);
    if (o.equal) w = Math.min(w, (hh * (x1 - x0)) / (y1 - y0));
    canvas.width = Math.round(w);
    canvas.height = hh;
    const g = canvas.getContext('2d');
    const im = g.createImageData(canvas.width, hh);
    const color = o.paint ? o.paint() : shade;
    for (let i = 0; i < canvas.width; i++)
      for (let j = 0; j < hh; j++) {
        const c = color(x0 + (i / (canvas.width - 1)) * (x1 - x0), y0 + (1 - j / (hh - 1)) * (y1 - y0));
        const p = 4 * (j * canvas.width + i);
        im.data[p] = c[0];
        im.data[p + 1] = c[1];
        im.data[p + 2] = c[2];
        im.data[p + 3] = 255;
      }
    g.putImageData(im, 0, 0);
    const W = w + m.l + m.r;
    const s = h('svg', {
      viewBox: `0 0 ${W} ${H}`,
      height: H,
      role: 'img',
      'aria-label': o.title || 'Colour map',
      ...(o.equal && { style: { width: W + 'px' } }), // narrower than its frame: not centred in it
    });
    const T = (x, y, t, a = {}) => {
      const e = h('text', { x, y, 'font-size': 13, fill: 'var(--ink2)', 'text-anchor': 'middle', ...a });
      e.textContent = t;
      return e;
    };
    const line = (a, b, c, e) =>
      h('line', { x1: a, y1: b, x2: c, y2: e, stroke: 'var(--ink3)', 'stroke-width': 1 });
    for (const [v, t] of o.xticks || niceTicks(x0, x1, Math.max(2, Math.round(w / 84))).map(v => [v, null])) {
      const x = m.l + ((v - x0) / (x1 - x0)) * w;
      if (t != null) s.append(line(x, m.t, x, m.t + hh));
      s.append(T(x, m.t + hh + 18, t ?? fmt(v, 4)));
    }
    for (const l of o.hlines || []) {
      const y = m.t + hh - ((l.y - y0) / (y1 - y0)) * hh;
      if (y < m.t || y > m.t + hh) continue;
      const e = line(m.l, y, m.l + w, y);
      e.setAttribute('stroke-dasharray', '5 4');
      s.append(e);
    }
    if (o.over)
      o.over(
        s,
        x => m.l + ((x - x0) / (x1 - x0)) * w,
        y => m.t + hh - ((y - y0) / (y1 - y0)) * hh,
      );
    for (const v of niceTicks(y0, y1, Math.round(hh / 44)))
      s.append(T(m.l - 7, m.t + hh - ((v - y0) / (y1 - y0)) * hh + 4, fmt(v, 4), { 'text-anchor': 'end' }));
    s.append(
      T(m.l + w / 2, H - 4, o.xlabel),
      T(0, 0, o.ylabel, { transform: `translate(12 ${m.t + hh / 2}) rotate(-90)` }),
    );
    clear(over, s);
  }
  const at = e => {
    const r = wrap.getBoundingClientRect();
    return [
      Math.max(0, Math.min(1, (e.clientX - r.left - m.l) / w)),
      Math.max(0, Math.min(1, 1 - (e.clientY - r.top - m.t) / hh)),
      r,
    ];
  };
  over.addEventListener('pointermove', e => {
    const [u, v, r] = at(e);
    const x = x0 + u * (x1 - x0);
    const y = y0 + v * (y1 - y0);
    clear(
      tip,
      !o.xticks && h('div', `${o.xlabel}: ${fmt(x, 3)}`),
      h('div', `${o.ylabel}: ${fmt(y, 3)}`),
      h('b', o.tell ? o.tell(x, y) : `${o.zlabel || 'Value'}: ${fmt(value(x, y), 3)}`),
    );
    tip.hidden = false;
    tip.style.left = Math.min(r.width - 190, e.clientX - r.left + 14) + 'px';
    tip.style.top = e.clientY - r.top + 12 + 'px';
  });
  over.addEventListener('pointerleave', () => (tip.hidden = true));
  if (o.on)
    over.addEventListener('click', e => {
      const [u, v] = at(e);
      o.on(x0 + u * (x1 - x0), y0 + v * (y1 - y0));
    });
  const key = h('div');
  const usual = () => {
    const e = h(
      'div.row.tiny.muted',
      { style: { marginTop: '4px' } },
      '0',
      h('span', {
        style: {
          width: '130px',
          height: '9px',
          borderRadius: '3px',
          background: `linear-gradient(90deg, ${[0, 0.25, 0.5, 0.75, 1].map(t => `rgb(${ramp(t).map(Math.round)})`).join()})`,
        },
      }),
      h('span', fmt(top, 3)),
      o.zlabel && h('span', o.zlabel, o.log ? ', three decades' : ', square-root scale'),
    );
    const scale = o.log ? 'three decades' : 'square-root scale';
    e.ramp = ['0', [fmt(top, 3), [o.zlabel, scale].filter(Boolean).join(', ')].join(' '), ramp];
    return e;
  };
  const drawKey = () => clear(key, typeof o.key === 'function' ? o.key() : o.key || usual());
  drawKey();
  box.append(key, howToRead(o.read) || '');
  /* title, colours, axes and key on one canvas, three times as fine as on the screen */
  async function png() {
    const scale = [key, ...key.querySelectorAll('*')].find(e => e.ramp);
    const names = [...key.querySelectorAll('i.sq')].map(s => [
      getComputedStyle(s).backgroundColor,
      s.parentNode.textContent,
    ]);
    const c = h('canvas');
    const g = c.getContext('2d');
    const plain = '13px Helvetica, Arial, sans-serif';
    g.font = plain;
    const long = t => g.measureText(t).width;
    const keyWidth = scale
      ? long(scale.ramp[0]) + long(scale.ramp[1]) + 150
      : names.reduce((n, [, t]) => n + long(t) + 35, 0);
    const head = o.title ? 28 : 0;
    const size = [w + m.l + m.r, H];
    const all = [Math.max(size[0], m.l + keyWidth) + 10, head + H + (keyWidth ? 40 : 8)];
    [c.width, c.height] = all.map(v => Math.round(3 * v)); // this also forgets the font
    const color = name => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
    g.scale(3, 3);
    g.fillStyle = color('--surface');
    g.fillRect(0, 0, ...all);
    g.drawImage(canvas, m.l, head + m.t, w, hh);
    g.drawImage(await drawn(svgText(over.querySelector('svg'), size[0], true)), 0, head, ...size);
    let x = m.l;
    const word = (t, y, ink) => {
      g.fillStyle = color(ink);
      g.fillText(t, x, y);
      x += long(t) + 10;
    };
    if (o.title) {
      g.font = `600 15${plain.slice(2)}`;
      word(o.title, 19, '--ink');
      x = m.l;
    }
    g.font = plain;
    const y = head + H + 22;
    if (scale) {
      const [low, high, colour] = scale.ramp;
      word(low, y, '--ink2');
      for (let i = 0; i < 130; i++) {
        g.fillStyle = `rgb(${colour(i / 129).map(Math.round)})`;
        g.fillRect(x + i, y - 10, 1.5, 11);
      }
      x += 140;
      word(high, y, '--ink2');
    }
    for (const [ink, t] of names) {
      g.fillStyle = ink;
      g.fillRect(x, y - 10, 11, 11);
      x += 17;
      word(t, y, '--ink2');
      x += 8;
    }
    c.toBlob(b => save(file + '.png', b));
  }
  const ro = new ResizeObserver(draw);
  ro.observe(wrap);
  const redraw = () => draw();
  const recolour = () => {
    draw();
    drawKey();
  };
  window.addEventListener('themechange', recolour);
  S.cleanup.push(() => {
    ro.disconnect();
    window.removeEventListener('themechange', recolour);
  });
  box.redraw = redraw;
  return box;
}
