/* What the page knows: the answer of the server at the start (S.boot), the runs, the draft, and the names of goals, programs and functionals. */

export const S = { boot: null, pages: {}, cleanup: [], mem: {}, opened: {}, at: '' };

export const keep = {
  get(k, d) {
    try {
      const v = localStorage.getItem('dfts.' + k);
      return v == null ? d : JSON.parse(v);
    } catch (e) {
      return d;
    }
  },
  set(k, v) {
    try {
      localStorage.setItem('dfts.' + k, JSON.stringify(v));
    } catch {
      /* a private window: the setting lasts as long as the page */
    }
  },
};

export const fn = id =>
  ({ libxc: S.boot.custom, unknown: S.boot.unknown })[id] ||
  S.boot.functionals.find(f => f.id === id) || { id, name: id };

/* the name of the functional in a set of parameters; a choice from libxc is named by its parts */
/* a model written from nothing has no functional and no grid */
export const fromNothing = p => p.engine === 'hamiltonian' && p.functional === 'unknown';

export const grid = p => (p.kpts && !fromNothing(p) ? p.kpts.join(' × ') : '');

export const xcName = p =>
  fromNothing(p)
    ? 'Own model'
    : p.own
      ? p.own.name
      : p.functional === 'libxc' && p.xc?.length
        ? p.xc.join(' + ')
        : fn(p.functional).name;

/* the user's own runs, then the finished ones that come with Studio */
export const allRuns = () => [...(S.jobs || []), ...S.boot.examples];

export const isExample = id => id.startsWith('example-');

export const knownGoal = id =>
  [...S.boot.goals, ...S.boot.calculations, ...S.boot.others.goals].find(g => g.id === id);

export const goal = id => knownGoal(id) || { id, name: id.startsWith('own_') ? 'Your calculation' : id };

export const engine = id =>
  [...S.boot.engines, ...S.boot.others.engines].find(g => g.id === id) || { id, name: id };
