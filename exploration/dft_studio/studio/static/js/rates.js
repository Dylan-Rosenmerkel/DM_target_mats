/* Rate Lab: from a Lagrangian and a material response to event rates, spectra, electron-hole pairs, reach and daily modulation. */
import { api, later } from './api.js';
import { bars, chart } from './charts.js';
import { errorBox, guard, into, toast } from './dialogs.js';
import { add, clear, h } from './dom.js';
import { check, energy, energyField, numField, sciField, select } from './fields.js';
import { pickDialog } from './picker.js';
import { head, items, link, more, table } from './pieces.js';
import { cellOf } from './places.js';
import { page, show } from './route.js';
import { allRuns, isExample, S } from './state.js';
import { ago, ang, chem, fmt, math } from './text.js';

const SHORT = { 'σ̄_e (cm²)': 'σ̄ₑ (cm²)', 'σ̄_n (cm²)': 'σ̄ₙ (cm²)', g_ae: 'gₐₑ' };

/* which responses can this model use: electron models need a loss function, the nucleon models a run of their own */
const OWN = { phonon: ['phonons', 'dfpt', 'heat'], migdal: ['migdal'] };
const ELECTRONIC = {
  optics: 'optical loss function',
  tddft: 'TDDFT response',
  dfpt: 'polar phonons',
  dots: 'steps between the levels of a dot',
};
function sourcesFor(channel) {
  const done = allRuns().filter(j => j.status === 'done');
  const pick = goals => done.filter(j => goals.includes(j.goal));
  const named = (L, f) =>
    L.map(j => ({ id: 'job:' + j.id, name: j.name + (isExample(j.id) ? ' (example)' : ''), sub: f(j) }));
  if (OWN[channel])
    return {
      runs: named(pick(OWN[channel]), () => (channel === 'phonon' ? 'phonons' : 'Migdal effect')),
      packages: [],
    };
  return {
    runs: named(pick(Object.keys(ELECTRONIC)), j =>
      j.momenta ? 'loss function at every momentum' : ELECTRONIC[j.goal],
    ),
    packages: S.boot.packages,
  };
}

const firstPackage = () => (S.boot.packages.find(p => p.id.includes('/Si/')) || S.boot.packages[0] || {}).id;

page('rates', async (box, r) => {
  const kept = S.snapshot ? [] : (await api('kept_rates')).entries;
  const q = (S.mem.rates = S.mem.rates ||
    (!r.q.m && !r.q.model && usable(kept[0])) || {
      model: 'dark_photon',
      params: {},
      sources: [{ id: firstPackage() }],
      mass: 1e7,
      exposure: 1,
      events: 3,
      emin: null,
      direction: false,
      axis: [0, 0, 1],
    });
  if (r.q.model) q.model = r.q.model;
  if (!S.boot.models.some(m => m.id === q.model)) q.model = 'dark_photon'; // it was deleted
  if (r.q.m && q.asked !== r.q.m) {
    q.asked = r.q.m;
    /* a force that this material's data can answer for */
    const j = allRuns().find(x => 'job:' + x.id === r.q.m);
    const { channel } = S.boot.models.find(m => m.id === q.model);
    const fits = OWN[channel] ? j && OWN[channel].includes(j.goal) : !j || ELECTRONIC[j.goal];
    if (!fits)
      q.model = j && j.goal === 'migdal' ? 'migdal' : j && !ELECTRONIC[j.goal] ? 'nucleon' : 'dark_photon';
    q.sources = [r.q.m.startsWith('job:') ? { id: r.q.m } : await estimateSource(r.q.m)];
  }
  const model = () => S.boot.models.find(m => m.id === q.model);
  const left = h('div.gap');
  const out = h('div.gap');
  const run = later(() => into(out, () => compute_(), 'Integrating over the dark-matter velocities…'), 450);

  const compute_ = async () => {
    const m = model();
    const S_ = q.sources.filter(s => s.id || s.estimate);
    if (!S_.length) return h('div.empty', h('p', 'Choose a material response on the left.'));
    const R = await Promise.all(
      S_.map(async s => {
        try {
          return {
            s,
            d: await api('rates', {
              model: q.model,
              params: q.params[q.model] || {},
              source: s.estimate || s.id,
              mass: q.mass,
              exposure: q.exposure,
              events: q.events,
              emin: q.emin,
              eeh: s.eeh,
              direction: q.direction,
              axis: q.axis,
            }),
          };
        } catch (e) {
          return { s, error: e };
        }
      }),
    );
    if (!S.snapshot && !R.some(x => x.error)) pending = keptRate(q, m, R);
    keepSoon();
    return rateResults(q, m, R, run, kept, again);
  };

  /* what stood still for some seconds, or was there when the page was left, goes into the list of earlier results */
  let pending = null;
  const keepNow = async () => {
    const e = pending;
    pending = null;
    if (!e) return;
    try {
      const { id } = await api('keep_rate', e);
      const same = kept.findIndex(x => JSON.stringify(x.setup) === JSON.stringify(e.setup));
      if (same >= 0) kept.splice(same, 1);
      kept.unshift({ ...e, id, created: Date.now() / 1000 });
    } catch (x) {
      console.warn(x);
    }
  };
  const keepSoon = later(keepNow, 6000);
  S.cleanup.push(keepNow);
  const again = e => {
    S.mem.rates = structuredClone(e.setup);
    show();
  };

  const drawModel = () => {
    const m = model();
    const P = (q.params[q.model] =
      q.params[q.model] || Object.fromEntries(m.params.map(p => [p.id, p.default])));
    const GROUP = {
      electron: 'Scattering off electrons',
      absorption: 'Absorption',
      nucleus: 'Scattering off nuclei',
      own: 'Yours',
    };
    const opts = Object.entries(GROUP)
      .filter(([k]) => k !== 'own' || S.boot.models.some(x => x.own))
      .map(([k, t]) =>
        h(
          'optgroup',
          { label: t },
          S.boot.models
            .filter(x => (x.own ? 'own' : OWN[x.channel] ? 'nucleus' : x.channel) === k)
            .map(x => h('option', { value: x.id, selected: x.id === q.model }, x.name)),
        ),
      );
    const sel = h(
      'select',
      {
        'aria-label': 'Model',
        onchange: () => {
          q.model = sel.value;
          drawModel();
          drawSources();
          run();
        },
      },
      opts,
    );
    clear(law, h('div.eq', { 'aria-label': 'Lagrangian' }, math(m.tex)), h('p', m.plain));
    clear(
      modelCard,
      h('h2', 'Interaction'),
      sel,
      h(
        'div.stack',
        more('Couplings and masses', '', () =>
          h(
            'div.fields',
            m.params.map(p =>
              (p.name.endsWith(' (eV)') ? energyField : sciField)(
                math(p.name.replace(' (eV)', '')),
                P[p.id],
                v => {
                  P[p.id] = v;
                  run();
                },
              ),
            ),
          ),
        ),
        h(
          'p.small',
          link(
            '#/own/model' + (m.own ? '/' + m.id : ''),
            m.own ? 'Change this interaction' : 'Write your own interaction',
          ),
        ),
        more('The theory behind it', '', () =>
          h(
            'div.gap',
            h('div', h('h4', 'Cross section'), h('div.eq', math(m.sigma))),
            h('div', h('h4', 'Screening in the crystal'), h('p.small', m.screened)),
            h('div', h('h4', 'What is left out'), h('p.small', S.boot.excluded)),
          ),
        ),
      ),
    );
  };

  const earlier = {}; // the materials that were chosen for each kind of data
  let kindBefore = '';
  const drawSources = () => {
    const m = model();
    const A = sourcesFor(m.channel);
    const known = new Set([...A.runs, ...A.packages].map(x => x.id));
    const own = OWN[m.channel];
    /* a force on nuclei and one on electrons need different data: what does not fit leaves the list, and comes back with the other force */
    const fits = s => (s.estimate ? !own : !s.id || known.has(s.id));
    if (!q.sources.every(fits)) {
      const old = q.sources;
      q.sources = earlier[own ? m.channel : ''] || [];
      earlier[kindBefore] = old;
      q.sources = q.sources.filter(fits);
    }
    kindBefore = own ? m.channel : '';
    if (!q.sources.length || (own && !q.sources.some(s => s.id)))
      q.sources = own ? [A.runs.length ? { id: A.runs[0].id } : {}] : [{ id: firstPackage() }];
    const pickSource = (s, i) => {
      const e = h(
        'select',
        {
          'aria-label': 'Material response',
          onchange: guard(async () => {
            if (e.value === 'estimate') {
              drawSources();
              pickDialog('Estimate for which material?', async x => {
                q.sources[i] = await estimateSource(x.id);
                drawSources();
                run();
              });
              return;
            }
            q.sources[i] = { id: e.value };
            drawSources();
            run();
          }),
        },
        !s.id && !s.estimate && h('option', { value: '', selected: true }, 'Choose…'),
        s.estimate && h('option', { value: 'now', selected: true }, s.name + ' (estimate)'),
        A.runs.length > 0 &&
          h(
            'optgroup',
            { label: 'Your runs' },
            A.runs.map(x => h('option', { value: x.id, selected: x.id === s.id }, `${x.name} (${x.sub})`)),
          ),
        A.packages.length > 0 &&
          h(
            'optgroup',
            { label: 'Calculated in this project' },
            A.packages.map(x =>
              h('option', { value: x.id, selected: x.id === s.id }, x.name.replace(/_/g, ' ')),
            ),
          ),
        !own &&
          h(
            'optgroup',
            { label: 'Without a calculation' },
            h('option', { value: 'estimate' }, 'Estimate any library material…'),
          ),
      );
      return h(
        'div.row',
        { style: { flexWrap: 'nowrap' } },
        h('div', { style: { flex: 1, minWidth: 0 } }, e),
        q.sources.length > 1 &&
          h(
            'button.sm.quiet',
            {
              'aria-label': 'Remove',
              onclick: () => {
                q.sources.splice(i, 1);
                drawSources();
                run();
              },
            },
            '✕',
          ),
      );
    };
    clear(
      sourceCard,
      h('h2', 'Material'),
      own && !A.runs.length
        ? h(
            'div.msg.warn',
            m.channel === 'phonon'
              ? 'This model needs a finished phonon calculation. '
              : 'This model needs the calculation "Migdal effect" for the material. ',
            link('#/new?goal=' + own[0], 'Start one'),
          )
        : q.sources.map(pickSource),
      m.channel !== 'phonon' &&
        q.sources.length < 5 &&
        h(
          'button.sm',
          {
            onclick: () => {
              q.sources.push({});
              drawSources();
            },
          },
          'Compare with another',
        ),
      h(
        'div.stack',
        more('Exposure and threshold', `${q.exposure} kg year, ${q.events} events`, () =>
          h(
            'div.fields',
            numField('Exposure (kg year)', q.exposure, v => {
              if (v > 0) {
                q.exposure = v;
                run();
              }
            }),
            numField(
              'Events for the reach',
              q.events,
              v => {
                if (v > 0) {
                  q.events = v;
                  run();
                }
              },
              {},
              '3: 95 % limit without background',
            ),
            numField(
              'Lowest energy counted (eV)',
              q.emin,
              v => {
                q.emin = v;
                run();
              },
              {},
              'Empty: the gap',
            ),
          ),
        ),
        m.channel === 'electron' &&
          more('Daily modulation', 'needs the response at every momentum', () =>
            h(
              'div.gap',
              check(
                'Compute how the rate changes over the day',
                q.direction,
                v => {
                  q.direction = v;
                  run();
                },
                'Only for runs with the option “Loss function at every momentum”. Takes some seconds.',
              ),
              h(
                'div.fields',
                ['x', 'y', 'z'].map((a, i) =>
                  numField(
                    `Crystal axis along the Earth's axis, ${a}`,
                    q.axis[i],
                    v => {
                      q.axis[i] = v || 0;
                      if (q.direction) run();
                    },
                    { step: 1 },
                  ),
                ),
              ),
            ),
          ),
      ),
    );
  };
  const modelCard = h('div.panel.gap');
  const sourceCard = h('div.panel.gap');
  const law = h('div.law');
  add(left, [sourceCard, modelCard]);
  add(box, [
    head(
      'Rate Lab',
      'Choose how dark matter talks to ordinary matter; read off how often it would show up in a crystal.',
    ),
    law,
    h('div.grid', { class: 'lab' }, left, out),
  ]);
  drawModel();
  drawSources();
  run();
});

/* settings from the list of earlier results, if everything they name is still there */
function usable(e) {
  if (!e || !S.boot.models.some(m => m.id === e.setup.model)) return null;
  const there = s =>
    s.estimate ||
    S.boot.packages.some(p => p.id === s.id) ||
    allRuns().some(j => 'job:' + j.id === s.id && j.status === 'done');
  return e.setup.sources.every(there) ? structuredClone(e.setup) : null;
}
/* a result as one entry of that list */
function keptRate(q, m, R) {
  const names = R.map(x => sourceName(x).replace(/_/g, ' ')).join(', ');
  const absorb = m.channel === 'absorption';
  const best = d => Math.min(...d.reach.filter(v => v > 0));
  const number = d =>
    absorb
      ? `${SHORT[d.reach_label] || d.reach_label} down to ${fmt(best(d), 3)}`
      : fmt(d.rate_at_mass ?? interpolate(d.masses, d.rate, q.mass), 3);
  return {
    title: `${m.name}, ${names}${absorb ? '' : `, ${energy(q.mass)}`}`.slice(0, 300),
    result: (R.map(x => number(x.d)).join(', ') + (absorb ? '' : ' events per kg and year')).slice(0, 300),
    setup: structuredClone(q),
  };
}
function earlierRates(kept, again) {
  const list = h('div.gap');
  const draw = () =>
    clear(
      list,
      kept.length
        ? kept.map(e =>
            h(
              'div.row.between',
              h('div', h('b', e.title), h('div.small.muted', `${e.result}, ${ago(e.created)}`)),
              h(
                'div.row',
                usable(e)
                  ? h('button.sm', { onclick: () => again(e) }, 'Open')
                  : h('span.muted.small', 'Its run or interaction was deleted'),
                h(
                  'button.sm.quiet',
                  {
                    'aria-label': `Remove ${e.title}`,
                    onclick: guard(async () => {
                      await api('forget_rate', { id: e.id });
                      kept.splice(kept.indexOf(e), 1);
                      draw();
                    }),
                  },
                  '✕',
                ),
              ),
            ),
          )
        : h('p.muted.small', 'Every result that stays on the screen for some seconds is kept here.'),
    );
  draw();
  return list;
}

async function estimateSource(id) {
  const d = await cellOf(id);
  const m = S.boot.materials.find(x => x.id === id) || {};
  if (m.gap_exp == null)
    toast(
      'No measured gap is stored for this material: 1 eV is assumed. Run a gap calculation for a better value.',
    );
  return {
    name: m.name || id,
    estimate: { structure: d.structure, gap: m.gap_exp ?? 1, eps_inf: m.eps_inf, name: m.name || id },
  };
}

const sourceName = x =>
  x.s.name ||
  (S.boot.packages.find(p => p.id === x.s.id) || {}).name ||
  x.d.name ||
  (allRuns().find(j => 'job:' + j.id === x.s.id) || {}).name ||
  '';
function rateResults(q, m, R, rerun, kept, again) {
  const good = R.filter(x => x.d);
  const bad = R.filter(x => x.error);
  const L = [];
  const label = x => sourceName(x).replace(/_/g, ' ');
  for (const x of bad) L.push(errorBox(x.error));
  if (!good.length) return h('div.gap', L);
  const one = good[0].d;
  const many = good.length > 1;
  const absorb = m.channel === 'absorption';
  const warnings = good
    .filter(x => x.d.warning)
    .map(x => h('div.msg.warn', (many ? `${label(x)}: ` : '') + x.d.warning));

  /* headline numbers at the chosen mass */
  if (!absorb)
    L.push(
      h(
        'div.card.gap.lead',
        h(
          'div.row.between',
          h('h2', 'How often would it show up?'),
          h(
            'div',
            { style: { width: '210px' } },
            energyField('Dark-matter mass', q.mass, v => {
              q.mass = v;
              rerun();
            }),
          ),
        ),
        many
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
        warnings,
        good.some(x => x.d.edge_share > 0.1) &&
          h(
            'div.msg.warn',
            `${Math.round(100 * Math.max(...good.map(x => x.d.edge_share || 0)))} % of this rate comes from the largest momenta stored. The true rate is higher: repeat the response with a higher cutoff.`,
          ),
        good
          .filter(x => x.d.computed_share < 0.8)
          .map(x =>
            h(
              'div.msg',
              `${many ? label(x) + ': ' : ''}${Math.round(100 * x.d.computed_share)} % of this rate comes from levels that the run computed, the rest from one oscillator that stands for the levels above them. More empty levels raise the share.`,
            ),
          ),
        nearThreshold(good, q, m),
      ),
    );

  L.push(
    h(
      'div.card.gap',
      h('h2', absorb ? 'Reach' : 'Sensitivity'),
      absorb && warnings,
      chart({
        series: good.map((x, i) => ({ name: many ? label(x) : '', x: x.d.masses, y: x.d.reach, slot: i })),
        x: { label: 'Dark-matter mass', log: true, name: energy },
        y: {
          label: `${absorb ? 'Weakest coupling' : 'Smallest cross section'} seen, ${SHORT[one.reach_label] || one.reach_label}`,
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
        !many &&
          !absorb &&
          one.spectrum &&
          more('Energy given to the crystal', 'the spectrum a detector would see', () => spectrumOf(one, m)),
        !many && one.pairs && pairsOf(one),
        more('Rate against mass', 'for the couplings chosen', () =>
          chart({
            series: good.map((x, i) => ({
              name: many ? label(x) : '',
              x: x.d.masses,
              y: x.d.rate.map(v => (v > 0 ? v : null)),
              slot: i,
            })),
            x: { label: 'Dark-matter mass', log: true, name: energy },
            y: { label: 'Events per kg year', log: true, span: 9 },
            read: 'How many events the chosen couplings would give. On the left the dark matter is too light to lift an electron across the gap; on the right it is heavy, so there are fewer particles.',
            file: 'rate',
            height: 300,
            tipx: energy,
          }),
        ),
      ),
    ),
  );
  if (good.some(x => x.d.daily))
    L.push(
      dailyCard(
        good.filter(x => x.d.daily),
        label,
      ),
    );
  L.push(
    h(
      'div.card.stack',
      !S.snapshot && more('Earlier results', 'the last 200 are kept', () => earlierRates(kept, again)),
      more('How good are these numbers?', '', () =>
        h(
          'div.gap',
          good.map(x => h('div', many && h('b', label(x) + ': '), h('span', ang(x.d.quality)))),
          !absorb && good.some(x => !x.d.full) && accuracyOf(m),
          !many &&
            one.published > 0 &&
            one.rate_at_mass > 0 &&
            h(
              'p',
              `The published formula gives ${fmt(one.published / one.rate_at_mass, 2)} times as many events here, because it adds up the waves of the field one by one, as if they could not cancel. `,
              link('#/guide/dm', 'Why'),
            ),
          h(
            'p.muted.small',
            `Counted: every event above ${least(q, many ? null : one)}.${!many && one.sigma_at_mass != null ? ` Cross section at ${energy(one.mass || q.mass)}: ${fmt(one.sigma_at_mass, 3)} cm².` : ''}`,
          ),
          h(
            'p.muted.small',
            'Halo: Maxwell distribution (220 km/s) cut at the escape speed (544 km/s), Earth at 232 km/s, 0.3 GeV/cm³. Checked against the repository’s own rate code to 0.3 %.',
          ),
        ),
      ),
    ),
  );
  return h('div.gap', L);
}
const interpolate = (X, Y, x) => {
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
function dailyCard(L, label) {
  const d = L[0].d.daily;
  return h(
    'div.card.gap',
    h('h2', 'Change over the day'),
    h(
      'p.small',
      'The Earth turns the crystal through the dark-matter wind. If the crystal responds differently along different axes, the rate goes up and down once in every sidereal day, a rhythm that ordinary backgrounds have no reason to follow.',
    ),
    chart({
      series: L.map((x, i) => ({
        name: L.length > 1 ? label(x) : '',
        x: x.d.daily.hours,
        y: x.d.daily.relative,
        slot: i,
      })),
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
          series: L.map((x, i) => ({
            name: L.length > 1 ? label(x) : '',
            x: x.d.daily.against_mass.map(p => p[0]),
            y: x.d.daily.against_mass.map(p => 100 * p[1]),
            slot: i,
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
