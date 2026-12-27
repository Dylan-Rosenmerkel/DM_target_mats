/* What the Rate Lab shows: how often dark matter would be seen, how weak a coupling, the spectrum, the pairs, the change over the day. */
import { bars, chart } from './charts.js';
import { errorBox } from './dialogs.js';
import { clear, h } from './dom.js';
import { energy, energyField, select } from './fields.js';
import { items, link, more, table } from './pieces.js';
import { sourceName } from './ratesources.js';
import { S } from './state.js';
import { ang, chem, fmt } from './text.js';

const SHORT = { 'σ̄_e (cm²)': 'σ̄ₑ (cm²)', 'σ̄_n (cm²)': 'σ̄ₙ (cm²)', g_ae: 'gₐₑ' };
/* the coupling or cross section that the reach is given in, with proper subscripts */
export const reachName = d => SHORT[d.reach_label] || d.reach_label;
const label = x => sourceName(x).replace(/_/g, ' ');
/* a line for every material, with names only where there are several */
const lines = (good, curve) =>
  good.map((x, i) => ({ name: good.length > 1 ? label(x) : '', ...curve(x.d), slot: i }));

/* q: the settings, m: the model, R: a list of {s: the source, d: the answer or error}; rerun(): calculates again; kept: the KeptRates */
export function rateResults(q, m, R, rerun, kept) {
  const good = R.filter(x => x.d);
  const errors = R.filter(x => x.error).map(x => errorBox(x.error));
  if (!good.length) return h('div.gap', errors);
  const daily = good.filter(x => x.d.daily);
  return h(
    'div.gap',
    errors,
    m.channel !== 'absorption' && rateCard(good, q, m, rerun),
    reachCard(good, q, m),
    daily.length > 0 && dailyCard(daily),
    h(
      'div.card.stack',
      !S.snapshot && more('Earlier results', 'the last 200 are kept', () => kept.list()),
      more('How good are these numbers?', '', () => quality(good, q, m)),
    ),
  );
}
const warnings = good =>
  good
    .filter(x => x.d.warning)
    .map(x => h('div.msg.warn', (good.length > 1 ? `${label(x)}: ` : '') + x.d.warning));

/* the numbers at the chosen mass */
function rateCard(good, q, m, rerun) {
  const one = good[0].d;
  const mass = energyField('Dark-matter mass', q.mass, v => {
    q.mass = v;
    rerun();
  });
  return h(
    'div.card.gap.lead',
    h(
      'div.row.between',
      h('h2', 'How often would it show up?'),
      h('div', { style: { width: '210px' } }, mass),
    ),
    good.length > 1
      ? table(
          ['Material', 'Events per kg year', 'Lightest mass seen', 'Gap (eV)'],
          good.map(x => [label(x), x.d.rate_at_mass, energy(x.d.m_min), x.d.edge ?? x.d.gap]),
          { num: [1, 2, 3], d: 3 },
        )
      : items([
          {
            label: 'Events per kg and year',
            value: one.rate_at_mass ?? interpolate(one.masses, one.rate, q.mass),
            note: `mass ${energy(one.mass || q.mass)}`,
          },
          { label: 'Lightest mass it can see', value: energy(one.m_min) },
        ]),
    warnings(good),
    leftOut(good),
    nearThreshold(good, q, m),
  );
}
/* what the stored momenta and levels do not hold */
function leftOut(good) {
  const edge = Math.max(...good.map(x => x.d.edge_share || 0));
  const percent = x => Math.round(100 * x);
  return [
    edge > 0.1 &&
      h(
        'div.msg.warn',
        `${percent(edge)} % of this rate comes from the largest momenta stored. The true rate is higher: repeat the response with a higher cutoff.`,
      ),
    good
      .filter(x => x.d.computed_share < 0.8)
      .map(x =>
        h(
          'div.msg',
          `${good.length > 1 ? label(x) + ': ' : ''}${percent(x.d.computed_share)} % of this rate comes from levels that the run computed, the rest from one oscillator that stands for the levels above them. More empty levels raise the share.`,
        ),
      ),
  ];
}
function reachCard(good, q, m) {
  const one = good[0].d;
  const single = good.length === 1;
  const absorb = m.channel === 'absorption';
  return h(
    'div.card.gap',
    h('h2', absorb ? 'Reach' : 'Sensitivity'),
    absorb && warnings(good),
    chart({
      series: lines(good, d => ({ x: d.masses, y: d.reach })),
      x: { label: 'Dark-matter mass', log: true, name: energy },
      y: {
        label: `${absorb ? 'Weakest coupling' : 'Smallest cross section'} seen, ${reachName(one)}`,
        log: true,
        low: true,
        span: 6,
      },
      vlines: absorb ? [] : [{ x: q.mass, label: energy(q.mass) }],
      read: absorb
        ? 'How weak a coupling the detector could still see, for each mass. Lower is better.'
        : 'How small a cross section the detector could still see, for each dark-matter mass. Lower is better. On the left the dark matter is too light to give enough energy; on the right it is heavy, so there are fewer particles.',
      file: 'reach',
      height: 350,
      tipx: energy,
    }),
    h(
      'p.muted.small',
      `Lower is better. The line is where ${fmt(q.events)} events appear in ${fmt(q.exposure)} kg year without background.`,
    ),
    h(
      'div.stack',
      single &&
        !absorb &&
        one.spectrum &&
        more('Energy given to the crystal', 'the spectrum a detector would see', () => spectrumOf(one, m)),
      single && one.pairs && pairsOf(one),
      more('Rate against mass', 'for the couplings chosen', () => rateChart(good)),
    ),
  );
}
const rateChart = good =>
  chart({
    series: lines(good, d => ({ x: d.masses, y: d.rate.map(v => (v > 0 ? v : null)) })),
    x: { label: 'Dark-matter mass', log: true, name: energy },
    y: { label: 'Events per kg year', log: true, span: 9 },
    read: 'How many events the chosen couplings would give. On the left the dark matter is too light to lift an electron across the gap; on the right it is heavy, so there are fewer particles.',
    file: 'rate',
    height: 300,
    tipx: energy,
  });
function quality(good, q, m) {
  const one = good.length === 1 ? good[0].d : null;
  const sigma =
    one?.sigma_at_mass != null
      ? ` Cross section at ${energy(one.mass || q.mass)}: ${fmt(one.sigma_at_mass, 3)} cm².`
      : '';
  return h(
    'div.gap',
    good.map(x => h('div', !one && h('b', label(x) + ': '), h('span', ang(x.d.quality)))),
    m.channel !== 'absorption' && good.some(x => !x.d.full) && accuracyOf(m),
    one?.published > 0 &&
      one.rate_at_mass > 0 &&
      h(
        'p',
        `The published formula gives ${fmt(one.published / one.rate_at_mass, 2)} times as many events here, because it adds up the waves of the field one by one, as if they could not cancel. `,
        link('#/guide/dm', 'Why'),
      ),
    h('p.muted.small', `Counted: every event above ${least(q, one)}.${sigma}`),
    h(
      'p.muted.small',
      'Halo: Maxwell distribution (220 km/s) cut at the escape speed (544 km/s), Earth at 232 km/s, 0.3 GeV/cm³. Checked against the repository’s own rate code to 0.3 %.',
    ),
  );
}

export const interpolate = (X, Y, x) => {
  const i = X.findIndex(v => v >= x);
  if (i <= 0) return i ? null : Y[0];
  const t = Math.log(x / X[i - 1]) / Math.log(X[i] / X[i - 1]);
  return Y[i - 1] + t * (Y[i] - Y[i - 1]);
};
function spectrumOf(d, m) {
  const s = d.spectrum;
  const w = s.w || s.e_meV;
  const phonon = !s.dR || m.channel === 'phonon';
  const y = s.dR || s.rate;
  if (!w || !y) return null;
  const mev = phonon || w[w.length - 1] < 1;
  return chart({
    series: [
      { x: mev && s.w ? w.map(v => 1000 * v) : w, y: mev && s.w ? y.map(v => v / 1000) : y, area: true },
    ],
    x: {
      label: mev ? 'Energy deposited (meV)' : 'Energy deposited (eV)',
      lim: mev ? null : [0, Math.min(50, w[w.length - 1])],
    },
    y: { label: mev ? 'Events per kg year and meV' : 'Events per kg year and eV', zero: true },
    read: 'How often each energy is given to the crystal. The area under the curve is the whole rate.',
    file: 'spectrum',
    height: 260,
  });
}
function pairsOf(d) {
  const P = d.pairs.filter(p => p.rate > 0);
  if (!P.length) return null;
  const all = P.reduce((a, p) => a + p.rate, 0);
  const pairs = n => `${n} ${n === 1 ? 'pair' : 'pairs'}`;
  const most = P.reduce((a, p) => (p.rate > a.rate ? p : a));
  return more('Electron-hole pairs per event', `most often ${pairs(most.n)}`, () =>
    h(
      'div.gap',
      bars(
        P.map(p => [pairs(p.n), (100 * p.rate) / all, 'var(--s1)']),
        {
          unit: '%',
          max: 100,
          read: 'Each bar is the share of all events that set free this many electron-hole pairs. Together the bars make 100 %.',
        },
      ),
      h(
        'p.muted.small',
        'One pair already needs a detector that counts single electrons, such as a Skipper-CCD. Backgrounds are lowest from two pairs up.',
      ),
    ),
  );
}
/* the smallest energy that counts as an event, in words */
function least(q, one) {
  if (q.emin) return `${fmt(q.emin, 3)} eV`;
  if (one && one.gap === 0)
    return '1 meV, because a metal has no gap. Enter the threshold of your detector above';
  return `the ${indirect(one) ? 'smallest direct ' : ''}gap${one && one.gap != null ? ` (${fmt(one.gap, 3)} eV)` : ''}`;
}

/* whether the loss function of a result starts above the true gap of its material */
const indirect = d => d && d.edge != null && d.gap - d.edge > 0.05;

/* the broadening of a computed loss function leaks below the gap; that matters when only the first eV above threshold is reached */
function nearThreshold(good, q, m) {
  const upright = good.find(x => indirect(x.d) && q.mass < 6 * x.d.m_min && !(q.emin >= x.d.gap));
  if (upright)
    return h(
      'div.msg.warn',
      `This response comes from light, which lifts electrons straight up: it starts at ${fmt(upright.d.gap, 3)} eV, the smallest direct gap. Dark matter can also use the indirect gap of ${fmt(upright.d.edge, 3)} eV. Those events are left out, so this close to the lightest mass the true rate is higher. The calculation "Excitations (TDDFT, BSE)" with all momenta includes them.`,
    );
  const run = good.filter(
    x =>
      String(x.s.id || '').startsWith('job:') &&
      x.d.m_min &&
      q.mass < 6 * x.d.m_min &&
      m.channel === 'electron' &&
      x.d.gap > 0.1,
  );
  return run.length
    ? h(
        'div.msg.warn',
        'So close to the threshold only the first eV above the gap counts, and there the artificial line width of the calculation adds strength that is not real: rates can be several times too high. Repeat the response with half the broadening and see whether the number holds.',
      )
    : null;
}
/* L: the materials with a response at every momentum */
function dailyCard(L) {
  const d = L[0].d.daily;
  return h(
    'div.card.gap',
    h('h2', 'Change over the day'),
    h(
      'p.small',
      'The Earth turns the crystal through the dark-matter wind. If the crystal responds differently along different axes, the rate goes up and down once in every sidereal day, a rhythm that ordinary backgrounds have no reason to follow.',
    ),
    chart({
      series: lines(L, ({ daily }) => ({ x: daily.hours, y: daily.relative })),
      x: { label: 'Sidereal time (hours)', ticks: [0, 6, 12, 18, 24].map(t => [t, String(t)]) },
      y: { label: 'Rate relative to the average' },
      read: 'The rate through one turn of the Earth. A background does not follow this rhythm, so a swing is a fingerprint of dark matter.',
      file: 'daily',
      height: 260,
    }),
    L.length > 1
      ? table(
          ['Material', 'Size of the change (%)', 'Events needed to see it at 3 sigma'],
          L.map(x => [label(x), 100 * x.d.daily.size, x.d.daily.events_3sigma ?? 'too small to matter']),
          { num: [1, 2], d: 3 },
        )
      : items([
          {
            label: 'Size of the change',
            value: 100 * d.size,
            unit: '%',
            note: 'half the distance from lowest to highest',
          },
          {
            label: 'Events needed to see it',
            value: d.events_3sigma,
            note: d.events_3sigma == null ? 'too small to matter' : 'at 3 sigma, without background',
          },
        ]),
    h(
      'div.stack',
      more('Against mass', '', () =>
        chart({
          series: lines(L, ({ daily }) => ({
            x: daily.against_mass.map(p => p[0]),
            y: daily.against_mass.map(p => 100 * p[1]),
            points: true,
            line: true,
          })),
          x: { label: 'Dark-matter mass', log: true, name: energy },
          y: { label: 'Size of the change (%)', zero: true },
          read: 'How large the daily swing is for each mass. It is usually largest close to the lowest mass that can still be seen.',
          file: 'daily-mass',
          height: 260,
          tipx: energy,
        }),
      ),
    ),
  );
}
/* measured error of the two shortcuts, from the project's own full calculations */
function accuracyOf(m) {
  const c = S.boot.rate_check;
  if (!c || m.channel !== 'electron') return null;
  const kind = 'light';
  const names = Object.keys(c.materials);
  const col = c.masses_eV.map(energy);
  const rows = (est, k) => names.map(n => [chem(n), ...c.materials[n][est][k]]);
  const box = h('div');
  const draw = v =>
    clear(
      box,
      table(['Shortcut / full', ...col], rows(...v.split(' ')), { num: col.map((_, i) => i + 1), d: 2 }),
    );
  draw('penn ' + kind);
  return h(
    'div.gap',
    h(
      'p.small',
      'For nine crystals this project has the full response. The table divides the quick result by the full one: 1 is perfect.',
    ),
    select(
      [
        ['penn light', 'From an optical run, light mediator'],
        ['penn heavy', 'From an optical run, heavy mediator'],
        ['estimate light', 'Estimate without a calculation, light mediator'],
        ['estimate heavy', 'Estimate without a calculation, heavy mediator'],
      ],
      'penn light',
      draw,
      { 'aria-label': 'Comparison' },
    ),
    box,
  );
}
