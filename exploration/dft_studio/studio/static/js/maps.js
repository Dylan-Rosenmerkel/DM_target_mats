/* A colour map z[ix][iy] over two axes, with its key, the value under the mouse, and export. One hue, light to dark (the reverse on a dark page).

     heat({x, y, z, xlabel, ylabel, zlabel, title, read, max, log, height, on(x, y)})

   Other colours: paint() gives, for the theme of the moment, a function (x, y) => [r, g, b]; tell(x, y) the last line of the tooltip, key the legend
   (an element, or a function that makes it for the theme of the moment). numbers(): rows for the CSV file, where z is not all or not there. */
import { howToRead } from './charts.js';
import { ramp } from './colors.js';
import { guard, save } from './dialogs.js';
import { clear, h } from './dom.js';
import { csvLine, drawn, label, svgText } from './figure.js';
import { S } from './state.js';
import { fmt } from './text.js';
import { niceTicks } from './ticks.js';

const MARGIN = { l: 66, r: 14, t: 10, b: 40 };
const clamp = v => Math.max(0, Math.min(1, v));
/* the number of the last entry of a rising list that is not above v */
function place(L, v) {
  let a = 0;
  let b = L.length - 1;
  while (b - a > 1) {
    const c = (a + b) >> 1;
    if (L[c] > v) b = c;
    else a = c;
  }
  return a;
}

class ColourMap {
  constructor(o) {
    this.o = o;
    this.height = o.height || 320;
    this.file = o.file || 'map';
    this.top = o.max || o.z.reduce((m, row) => Math.max(m, ...row), 0) || 1;
    [this.x0, this.x1] = [o.x[0], o.x.at(-1)];
    [this.y0, this.y1] = [o.y[0], o.ymax || o.y.at(-1)];
    this.w = 0;
    this.h = this.height - MARGIN.t - MARGIN.b;
    this.canvas = h('canvas', {
      style: { position: 'absolute', left: MARGIN.l + 'px', top: MARGIN.t + 'px' },
    });
    this.over = h('div', { style: { position: 'absolute', inset: 0 } });
    this.tip = h('div.tip', { hidden: true });
    this.wrap = h(
      'div',
      { style: { position: 'relative', height: this.height + 'px' } },
      this.canvas,
      this.over,
      this.tip,
    );
    this.key = h('div');
    this.drawKey();
    this.box = h(
      'div.chart.map',
      o.title && h('div.ct', o.title),
      this.tools(),
      this.wrap,
      this.key,
      howToRead(o.read),
    );
    this.followMouse();
    this.followPage();
  }
  tools() {
    const { o } = this;
    const numbers = o.numbers || (o.z.length > 2 && (() => this.rows()));
    const csv = () => save(this.file + '.csv', numbers().map(csvLine).join('\n'), 'text/csv');
    return h(
      'div.tools',
      numbers && h('button', { title: 'Download the numbers', onclick: csv }, 'CSV'),
      h('button', { title: 'Download as picture', onclick: guard(() => this.png()) }, 'PNG'),
    );
  }
  /* every pair of the axes with its value */
  rows() {
    const { o } = this;
    return [
      [o.xlabel || 'x', o.ylabel || 'y', o.zlabel || 'value'],
      ...o.x.flatMap((x, i) => o.y.map((y, j) => [x, y, o.z[i][j]])),
    ];
  }

  /* ---- values and colours */
  value(x, y) {
    const { x: X, y: Y, z } = this.o;
    const [i, j] = [place(X, x), place(Y, y)];
    const u = clamp((x - X[i]) / (X[i + 1] - X[i] || 1));
    const v = clamp((y - Y[j]) / (Y[j + 1] - Y[j] || 1));
    const [A, B] = [z[i], z[Math.min(i + 1, X.length - 1)]];
    const k = Math.min(j + 1, Y.length - 1);
    return (1 - u) * ((1 - v) * A[j] + v * A[k]) + u * ((1 - v) * B[j] + v * B[k]);
  }
  shade(x, y) {
    const z = this.value(x, y);
    return ramp(
      this.o.log
        ? Math.max(0, 1 + Math.log10(Math.max(z, 1e-9) / this.top) / 3)
        : Math.sqrt(Math.max(z, 0) / this.top),
    );
  }

  /* ---- the drawing */
  draw() {
    const { o, x0, x1, y0, y1 } = this;
    this.w = Math.max(40, (this.wrap.clientWidth || 600) - MARGIN.l - MARGIN.r);
    if (o.equal) this.w = Math.min(this.w, (this.h * (x1 - x0)) / (y1 - y0));
    this.drawColours();
    this.drawAxes();
  }
  drawColours() {
    const { o, canvas, x0, x1, y0, y1, h: hh } = this;
    canvas.width = Math.round(this.w);
    canvas.height = hh;
    const g = canvas.getContext('2d');
    const im = g.createImageData(canvas.width, hh);
    const color = o.paint ? o.paint() : (x, y) => this.shade(x, y);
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
  }
  drawAxes() {
    const { o, w, h: hh, height: H, x0, x1, y0, y1 } = this;
    const { l: left, t: top } = MARGIN;
    const W = w + left + MARGIN.r;
    const sx = x => left + ((x - x0) / (x1 - x0)) * w;
    const sy = y => top + hh - ((y - y0) / (y1 - y0)) * hh;
    const s = h('svg', {
      viewBox: `0 0 ${W} ${H}`,
      height: H,
      role: 'img',
      'aria-label': o.title || 'Colour map',
      ...(o.equal && { style: { width: W + 'px' } }), // narrower than its frame: not centred in it
    });
    const line = (a, b, c, e) =>
      h('line', { x1: a, y1: b, x2: c, y2: e, stroke: 'var(--ink3)', 'stroke-width': 1 });
    for (const [v, t] of o.xticks ||
      niceTicks(x0, x1, Math.max(2, Math.round(w / 84))).map(at => [at, null])) {
      const x = sx(v);
      if (t != null) s.append(line(x, top, x, top + hh));
      s.append(label(x, top + hh + 18, t ?? fmt(v, 4)));
    }
    for (const l of o.hlines || []) {
      const y = sy(l.y);
      if (y < top || y > top + hh) continue;
      const e = line(left, y, left + w, y);
      e.setAttribute('stroke-dasharray', '5 4');
      s.append(e);
    }
    o.over?.(s, sx, sy);
    for (const v of niceTicks(y0, y1, Math.round(hh / 44)))
      s.append(label(left - 7, sy(v) + 4, fmt(v, 4), { 'text-anchor': 'end' }));
    s.append(
      label(left + w / 2, H - 4, o.xlabel),
      label(0, 0, o.ylabel, { transform: `translate(12 ${top + hh / 2}) rotate(-90)` }),
    );
    clear(this.over, s);
  }
  drawKey() {
    const { key } = this.o;
    clear(this.key, typeof key === 'function' ? key() : key || this.usualKey());
  }
  usualKey() {
    const { o, top } = this;
    const scale = o.log ? 'three decades' : 'square-root scale';
    const hues = [0, 0.25, 0.5, 0.75, 1].map(t => `rgb(${ramp(t).map(Math.round)})`).join();
    const strip = {
      width: '130px',
      height: '9px',
      borderRadius: '3px',
      background: `linear-gradient(90deg, ${hues})`,
    };
    const e = h(
      'div.row.tiny.muted',
      { style: { marginTop: '4px' } },
      '0',
      h('span', { style: strip }),
      h('span', fmt(top, 3)),
      o.zlabel && h('span', o.zlabel, `, ${scale}`),
    );
    e.ramp = ['0', [fmt(top, 3), [o.zlabel, scale].filter(Boolean).join(', ')].join(' '), ramp];
    return e;
  }

  /* ---- what it reacts to */
  followMouse() {
    const { o, over, tip } = this;
    const at = e => {
      const r = this.wrap.getBoundingClientRect();
      const u = clamp((e.clientX - r.left - MARGIN.l) / this.w);
      const v = clamp(1 - (e.clientY - r.top - MARGIN.t) / this.h);
      return [this.x0 + u * (this.x1 - this.x0), this.y0 + v * (this.y1 - this.y0), r];
    };
    over.addEventListener('pointermove', e => {
      const [x, y, r] = at(e);
      clear(
        tip,
        !o.xticks && h('div', `${o.xlabel}: ${fmt(x, 3)}`),
        h('div', `${o.ylabel}: ${fmt(y, 3)}`),
        h('b', o.tell ? o.tell(x, y) : `${o.zlabel || 'Value'}: ${fmt(this.value(x, y), 3)}`),
      );
      tip.hidden = false;
      tip.style.left = Math.min(r.width - 190, e.clientX - r.left + 14) + 'px';
      tip.style.top = e.clientY - r.top + 12 + 'px';
    });
    over.addEventListener('pointerleave', () => (tip.hidden = true));
    if (o.on) over.addEventListener('click', e => o.on(...at(e).slice(0, 2)));
  }
  followPage() {
    const watch = new ResizeObserver(() => this.draw());
    const recolour = () => {
      this.draw();
      this.drawKey();
    };
    watch.observe(this.wrap);
    window.addEventListener('themechange', recolour);
    S.cleanup.push(() => {
      watch.disconnect();
      window.removeEventListener('themechange', recolour);
    });
  }

  /* title, colours, axes and key on one canvas, three times as fine as on the screen */
  async png() {
    const { o, key, w, h: hh, height: H } = this;
    const c = h('canvas');
    const g = c.getContext('2d');
    const plain = '13px Helvetica, Arial, sans-serif';
    g.font = plain;
    const row = keyRow(key, t => g.measureText(t).width);
    const head = o.title ? 28 : 0;
    const width = w + MARGIN.l + MARGIN.r;
    const all = [Math.max(width, MARGIN.l + row.width) + 10, head + H + (row.width ? 40 : 8)];
    [c.width, c.height] = all.map(v => Math.round(3 * v)); // this also forgets the font
    const color = name => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
    g.scale(3, 3);
    g.fillStyle = color('--surface');
    g.fillRect(0, 0, ...all);
    g.drawImage(this.canvas, MARGIN.l, head + MARGIN.t, w, hh);
    g.drawImage(await drawn(svgText(this.over.querySelector('svg'), width, true)), 0, head, width, H);
    if (o.title) {
      g.font = `600 15${plain.slice(2)}`;
      g.fillStyle = color('--ink');
      g.fillText(o.title, MARGIN.l, 19);
    }
    g.font = plain;
    row.draw(g, MARGIN.l, head + H + 22, color('--ink2'));
    c.toBlob(b => save(this.file + '.png', b));
  }
}

/* The key of a map as a row on a canvas: a strip of colours between its ends, or coloured squares with their names. long: the width of a text */
function keyRow(key, long) {
  const strip = [key, ...key.querySelectorAll('*')].find(e => e.ramp)?.ramp;
  const names = [...key.querySelectorAll('i.sq')].map(s => [
    getComputedStyle(s).backgroundColor,
    s.parentNode.textContent,
  ]);
  const width = strip
    ? long(strip[0]) + long(strip[1]) + 150
    : names.reduce((n, [, t]) => n + long(t) + 35, 0);
  const draw = (g, from, y, ink) => {
    let x = from;
    const word = t => {
      g.fillStyle = ink;
      g.fillText(t, x, y);
      x += long(t) + 10;
    };
    if (strip) {
      const [low, high, colour] = strip;
      word(low);
      for (let i = 0; i < 130; i++) {
        g.fillStyle = `rgb(${colour(i / 129).map(Math.round)})`;
        g.fillRect(x + i, y - 10, 1.5, 11);
      }
      x += 140;
      word(high);
    }
    for (const [colour, t] of names) {
      g.fillStyle = colour;
      g.fillRect(x, y - 10, 11, 11);
      x += 17;
      word(t);
      x += 8;
    }
  };
  return { width, draw };
}

/* the element of a map; redraw() belongs to it */
export function heat(o) {
  const map = new ColourMap(o);
  map.box.redraw = () => map.draw();
  return map.box;
}
