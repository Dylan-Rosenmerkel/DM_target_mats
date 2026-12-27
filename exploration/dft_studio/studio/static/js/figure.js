/* A drawing of the page as a file: SVG with real colours, a picture, rows of numbers. */
import { h, SVGNS } from './dom.js';

/* a text in a drawing */
export function label(x, y, text, look = {}) {
  const e = h('text', { x, y, 'font-size': 13, fill: 'var(--ink2)', 'text-anchor': 'middle', ...look });
  e.textContent = text;
  return e;
}

/* a drawing as the text of a file: with colours in place of the names of colours, and a background unless `bare` */
export function svgText(svg, width, bare = false) {
  const c = svg.cloneNode(true);
  const cs = getComputedStyle(document.documentElement);
  c.setAttribute('xmlns', SVGNS);
  c.setAttribute('width', width);
  const t = new XMLSerializer()
    .serializeToString(c)
    .replace(/var\((--[\w-]+)\)/g, (_, k) => cs.getPropertyValue(k).trim() || '#888');
  const ground = `<rect width="100%" height="100%" fill="${cs.getPropertyValue('--surface').trim()}"/>`;
  return t.replace(
    /(<svg[^>]*>)/,
    `$1<style>text{font-family:Helvetica,Arial,sans-serif}</style>${bare ? '' : ground}`,
  );
}

export const drawn = text =>
  new Promise((done, failed) => {
    const i = new Image();
    i.onload = () => done(i);
    i.onerror = () => failed(Error('The browser could not draw the picture.'));
    i.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(text);
  });

export const csvLine = row =>
  row
    .map(v => (typeof v === 'string' && /[",\n]/.test(v) ? `"${v.replace(/"/g, '""')}"` : (v ?? '')))
    .join(',');
