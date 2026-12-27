/* The results of the Rate Lab that were looked at: kept in a list, to open again. */
import { api, later } from './api.js';
import { guard } from './dialogs.js';
import { clear, h } from './dom.js';
import { energy } from './fields.js';
import { interpolate, reachName } from './rateresults.js';
import { sourceName } from './ratesources.js';
import { allRuns, S } from './state.js';
import { ago, fmt } from './text.js';

/* settings from the list of earlier results, if everything they name is still there */
export function usable(e) {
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
      ? `${reachName(d)} down to ${fmt(best(d), 3)}`
      : fmt(d.rate_at_mass ?? interpolate(d.masses, d.rate, q.mass), 3);
  return {
    title: `${m.name}, ${names}${absorb ? '' : `, ${energy(q.mass)}`}`.slice(0, 300),
    result: (R.map(x => number(x.d)).join(', ') + (absorb ? '' : ' events per kg and year')).slice(0, 300),
    setup: structuredClone(q),
  };
}

/* What stood still for some seconds, or was there when the page was left, goes into the list. entries: newest first; open(entry): shows one again */
export class KeptRates {
  constructor(entries, open) {
    this.entries = entries;
    this.open = open;
    this.next = null;
    this.soon = later(() => this.keep(), 6000);
  }
  /* q: the settings, m: the model, R: the results; none after a failure, or in the demo */
  offer(q, m, R) {
    if (!S.snapshot && !R.some(x => x.error)) this.next = keptRate(q, m, R);
    this.soon();
  }
  async keep() {
    const e = this.next;
    this.next = null;
    if (!e) return;
    try {
      const { id } = await api('keep_rate', e);
      const same = this.entries.findIndex(x => JSON.stringify(x.setup) === JSON.stringify(e.setup));
      if (same >= 0) this.entries.splice(same, 1);
      this.entries.unshift({ ...e, id, created: Date.now() / 1000 });
    } catch (x) {
      console.warn(x);
    }
  }
  list() {
    const box = h('div.gap');
    const forget = async e => {
      await api('forget_rate', { id: e.id });
      this.entries.splice(this.entries.indexOf(e), 1);
      draw();
    };
    const line = e =>
      h(
        'div.row.between',
        h('div', h('b', e.title), h('div.small.muted', `${e.result}, ${ago(e.created)}`)),
        h(
          'div.row',
          usable(e)
            ? h('button.sm', { onclick: () => this.open(e) }, 'Open')
            : h('span.muted.small', 'Its run or interaction was deleted'),
          h('button.sm.quiet', { 'aria-label': `Remove ${e.title}`, onclick: guard(() => forget(e)) }, '✕'),
        ),
      );
    const draw = () =>
      clear(
        box,
        this.entries.length
          ? this.entries.map(line)
          : h('p.muted.small', 'Every result that stays on the screen for some seconds is kept here.'),
      );
    draw();
    return box;
  }
}
