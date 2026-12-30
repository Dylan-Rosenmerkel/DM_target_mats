/* Colours that follow the numbers: one hue from faint to strong, two hues for a quantity with a sign, light or dark background. */
import { keep } from './state.js';

export const BELOW = '#257de0'; // filled

export const ABOVE = '#f47230'; // empty

export const MORE = '#257de0'; // above zero, in every picture of a quantity with a sign: electrons gained, spin up

export const LESS = '#f47230'; // below zero

/* #rrggbb as three numbers from 0 to 1 */
export const rgb = c => [1, 3, 5].map(i => parseInt(c.slice(i, i + 2), 16) / 255);

/* the tint under a curve: that of orange, red and pink would be pink on white, so theirs is grey */
const WARM = ['var(--empty)', 'var(--s2)', 'var(--s5)', 'var(--s8)', 'var(--bad)', '#f47230'];

export const shadeOf = color => (WARM.includes(color) ? 'var(--ink3)' : color);

/* colour map z[ix][iy] over two axes; one hue, light to dark (the reverse on a dark page). o: {x, y, z, xlabel, ylabel, zlabel, title, max, log, height, on(ix)}.
   Other colours: paint() gives, for the theme of the moment, a function (x, y) => [r, g, b]; tell(x, y) the last line of the tooltip, key the legend
   (an element, or a function that makes it for the theme of the moment). numbers(): rows for the CSV file, where z is not all or not there */
const RAMP = {
  light: ['#f4f8fd', '#9ec5f4', '#3987e5', '#184f95', '#0a2747'],
  dark: ['#181b1f', '#184f95', '#3987e5', '#9ec5f4', '#e4f0fd'],
};

export const isDark = () => document.documentElement.dataset.theme === 'dark';

export function ramp(t) {
  const L = (isDark() ? RAMP.dark : RAMP.light).map(c => [1, 3, 5].map(i => parseInt(c.slice(i, i + 2), 16)));
  const u = Math.max(0, Math.min(1, t)) * (L.length - 1);
  const i = Math.min(L.length - 2, Math.floor(u));
  return L[i].map((a, k) => a + (u - i) * (L[i + 1][k] - a));
}

/* the same colours for a picture of a surface, where high always means bright, on any background */
export const glow = t => ramp(isDark() ? t : 1 - t);

export function setTheme(t) {
  document.documentElement.dataset.theme = t;
  keep.set('theme', t);
  window.dispatchEvent(new Event('themechange'));
}
