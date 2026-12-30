/* Rate Lab: from a Lagrangian and a material response to event rates, spectra, electron-hole pairs, reach and daily modulation.
   What can answer is in ratesources.js, the results are drawn in rateresults.js. */
import { api, later } from './api.js';
import { guard, into } from './dialogs.js';
import { add, clear, h } from './dom.js';
import { check, energyField, numField, sciField } from './fields.js';
import { KeptRates, usable } from './keptrates.js';
import { pickDialog } from './picker.js';
import { head, link, more } from './pieces.js';
import { rateResults } from './rateresults.js';
import { ELECTRONIC, estimateSource, firstPackage, OWN, sourcesFor } from './ratesources.js';
import { page, show } from './route.js';
import { allRuns, S } from './state.js';
import { math } from './text.js';

page('rates', async (box, r) => {
  const kept = S.snapshot ? [] : (await api('kept_rates')).entries;
  const lab = new RateLab(await startingSettings(r.q, kept[0]), kept);
  add(box, lab.build());
  lab.run();
});

const modelOf = q => S.boot.models.find(m => m.id === q.model);

/* the settings of this visit, of the last result, or a light mediator in silicon; the address (material m, model) counts more */
async function startingSettings({ m, model }, latest) {
  const q = (S.mem.rates = S.mem.rates ||
    (!m && !model && usable(latest)) || {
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
  if (model) q.model = model;
  if (!modelOf(q)) q.model = 'dark_photon'; // it was deleted
  if (m && q.asked !== m) {
    q.asked = m;
    q.model = fittingModel(
      q,
      allRuns().find(x => 'job:' + x.id === m),
    );
    q.sources = [m.startsWith('job:') ? { id: m } : await estimateSource(m)];
  }
  return q;
}
/* a force that the data of this run can answer for; without a run it is an estimate, which knows electrons only */
function fittingModel(q, run) {
  const { channel } = modelOf(q);
  if (OWN[channel] ? run && OWN[channel].includes(run.goal) : !run || ELECTRONIC[run.goal]) return q.model;
  if (!run || ELECTRONIC[run.goal]) return 'dark_photon';
  return run.goal === 'migdal' ? 'migdal' : 'nucleon';
}

const MODEL_GROUPS = {
  electron: 'Scattering off electrons',
  absorption: 'Absorption',
  nucleus: 'Scattering off nuclei',
  own: 'Yours',
};
const groupOf = m => (m.own ? 'own' : OWN[m.channel] ? 'nucleus' : m.channel);

/* q: the settings, kept in the memory of the page and with every result */
class RateLab {
  constructor(q, kept) {
    this.q = q;
    this.kept = new KeptRates(kept, e => {
      S.mem.rates = structuredClone(e.setup);
      show();
    });
    this.earlier = {}; // the materials that were chosen for each kind of data
    this.kindBefore = '';
    this.law = h('div.law');
    this.modelCard = h('div.panel.gap');
    this.sourceCard = h('div.panel.gap');
    this.out = h('div.gap');
    this.run = later(
      () => into(this.out, () => this.results(), 'Integrating over the dark-matter velocities…'),
      450,
    );
    S.cleanup.push(() => this.kept.keep());
  }
  build() {
    this.drawModel();
    this.drawSources();
    return [
      head(
        'Rate Lab',
        'Choose how dark matter talks to ordinary matter; read off how often it would show up in a crystal.',
      ),
      this.law,
      h('div.grid.lab', h('div.gap', this.sourceCard, this.modelCard), this.out),
    ];
  }
  /* takes a value from a field and calculates again */
  set(key, valid = () => true) {
    return v => {
      if (!valid(v)) return;
      this.q[key] = v;
      this.run();
    };
  }

  /* ---- the results */
  async results() {
    const { q } = this;
    const m = modelOf(q);
    const chosen = q.sources.filter(s => s.id || s.estimate);
    if (!chosen.length) return h('div.empty', h('p', 'Choose a material response on the left.'));
    const R = await Promise.all(
      chosen.map(async s => {
        try {
          return { s, d: await this.rate(s) };
        } catch (error) {
          return { s, error };
        }
      }),
    );
    this.kept.offer(q, m, R);
    return rateResults(q, m, R, this.run, this.kept);
  }
  rate(s) {
    const { model, params, mass, exposure, events, emin, direction, axis } = this.q;
    return api('rates', {
      model,
      params: params[model] || {},
      source: s.estimate || s.id,
      mass,
      exposure,
      events,
      emin,
      eeh: s.eeh,
      direction,
      axis,
    });
  }

  /* ---- the interaction */
  drawModel() {
    const { q } = this;
    const m = modelOf(q);
    q.params[q.model] ||= Object.fromEntries(m.params.map(p => [p.id, p.default]));
    clear(this.law, h('div.eq', { 'aria-label': 'Lagrangian' }, math(m.tex)), h('p', m.plain));
    clear(
      this.modelCard,
      h('h2', 'Interaction'),
      this.modelMenu(),
      h(
        'div.stack',
        more('Couplings and masses', '', () => this.couplings(m)),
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
  }
  modelMenu() {
    const { models } = S.boot;
    const option = m => h('option', { value: m.id, selected: m.id === this.q.model }, m.name);
    const menu = h(
      'select',
      {
        'aria-label': 'Model',
        onchange: () => {
          this.q.model = menu.value;
          this.drawModel();
          this.drawSources();
          this.run();
        },
      },
      Object.entries(MODEL_GROUPS)
        .filter(([k]) => k !== 'own' || models.some(m => m.own))
        .map(([k, label]) => h('optgroup', { label }, models.filter(m => groupOf(m) === k).map(option))),
    );
    return menu;
  }
  couplings(m) {
    const values = this.q.params[m.id];
    return h(
      'div.fields',
      m.params.map(p =>
        (p.name.endsWith(' (eV)') ? energyField : sciField)(
          math(p.name.replace(' (eV)', '')),
          values[p.id],
          v => {
            values[p.id] = v;
            this.run();
          },
        ),
      ),
    );
  }

  /* ---- the materials */
  drawSources() {
    const { q } = this;
    const { channel } = modelOf(q);
    const known = sourcesFor(channel);
    this.keepFitting(channel, known);
    clear(
      this.sourceCard,
      h('h2', 'Material'),
      OWN[channel] && !known.runs.length
        ? this.nothingYet(channel)
        : q.sources.map((s, i) => this.sourceLine(s, i, known, !OWN[channel])),
      channel !== 'phonon' &&
        q.sources.length < 5 &&
        h(
          'button.sm',
          { onclick: () => this.setSource(q.sources.length, {}, false) },
          'Compare with another',
        ),
      h(
        'div.stack',
        this.exposureFold(),
        channel === 'electron' &&
          more('Daily modulation', 'needs the response at every momentum', () => this.dailyFields()),
      ),
    );
  }
  /* a force on nuclei and one on electrons need different data: what does not fit leaves the list, and comes back with the other force */
  keepFitting(channel, { runs, packages }) {
    const { q, earlier } = this;
    const own = OWN[channel];
    const kind = own ? channel : '';
    const known = new Set([...runs, ...packages].map(x => x.id));
    const fits = s => (s.estimate ? !own : !s.id || known.has(s.id));
    if (!q.sources.every(fits)) {
      const before = q.sources;
      q.sources = (earlier[kind] || []).filter(fits);
      earlier[this.kindBefore] = before;
    }
    this.kindBefore = kind;
    if (!q.sources.length || (own && !q.sources.some(s => s.id)))
      q.sources = own ? [runs.length ? { id: runs[0].id } : {}] : [{ id: firstPackage() }];
  }
  nothingYet(channel) {
    return h(
      'div.msg.warn',
      channel === 'phonon'
        ? 'This model needs a finished phonon calculation. '
        : 'This model needs the calculation "Migdal effect" for the material. ',
      link('#/new?goal=' + OWN[channel][0], 'Start one'),
    );
  }
  setSource(i, s, run = true) {
    this.q.sources[i] = s;
    this.drawSources();
    if (run) this.run();
  }
  /* the i-th material: a menu of everything that fits, and a cross to take it away. estimates: whether these are offered */
  sourceLine(s, i, { runs, packages }, estimates) {
    const option = (x, name) => h('option', { value: x.id, selected: x.id === s.id }, name);
    const group = (label, L) => L.length > 0 && h('optgroup', { label }, L);
    const estimate = () => {
      this.drawSources(); // the menu shows the old choice until a material is picked
      pickDialog('Estimate for which material?', async x => this.setSource(i, await estimateSource(x.id)));
    };
    const menu = h(
      'select',
      {
        'aria-label': 'Material response',
        onchange: guard(() =>
          menu.value === 'estimate' ? estimate() : this.setSource(i, { id: menu.value }),
        ),
      },
      !s.id && !s.estimate && h('option', { value: '', selected: true }, 'Choose…'),
      s.estimate && h('option', { value: 'now', selected: true }, s.name + ' (estimate)'),
      group(
        'Your runs',
        runs.map(x => option(x, `${x.name} (${x.sub})`)),
      ),
      group(
        'Calculated in this project',
        packages.map(x => option(x, x.name.replace(/_/g, ' '))),
      ),
      estimates &&
        group('Without a calculation', [
          h('option', { value: 'estimate' }, 'Estimate any library material…'),
        ]),
    );
    const remove = () => {
      this.q.sources.splice(i, 1);
      this.drawSources();
      this.run();
    };
    return h(
      'div.row',
      { style: { flexWrap: 'nowrap' } },
      h('div', { style: { flex: 1, minWidth: 0 } }, menu),
      this.q.sources.length > 1 && h('button.sm.quiet', { 'aria-label': 'Remove', onclick: remove }, '✕'),
    );
  }
  exposureFold() {
    const { q } = this;
    const positive = v => v > 0;
    return more('Exposure and threshold', `${q.exposure} kg year, ${q.events} events`, () =>
      h(
        'div.fields',
        numField('Exposure (kg year)', q.exposure, this.set('exposure', positive)),
        numField(
          'Events for the reach',
          q.events,
          this.set('events', positive),
          {},
          '3: 95 % limit without background',
        ),
        numField('Lowest energy counted (eV)', q.emin, this.set('emin'), {}, 'Empty: the gap'),
      ),
    );
  }
  dailyFields() {
    const { q } = this;
    const along = (name, i) =>
      numField(
        `Crystal axis along the Earth's axis, ${name}`,
        q.axis[i],
        v => {
          q.axis[i] = v || 0;
          if (q.direction) this.run();
        },
        { step: 1 },
      );
    return h(
      'div.gap',
      check(
        'Compute how the rate changes over the day',
        q.direction,
        this.set('direction'),
        'Only for runs with the option “Loss function at every momentum”. Takes some seconds.',
      ),
      h('div.fields', ['x', 'y', 'z'].map(along)),
    );
  }
}
