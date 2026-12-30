/* What state a run is in, and what can be done with it from any list. */
import { api } from './api.js';
import { guard } from './dialogs.js';
import { h } from './dom.js';
import { tag } from './pieces.js';
import { go } from './route.js';
import { allRuns, engine, S } from './state.js';

export const STATUS = {
  queued: ['Waiting', ''],
  running: ['Running', 'acc'],
  done: ['Done', 'ok'],
  failed: ['Failed', 'bad'],
  stopped: ['Stopped', 'warn'],
  draft: ['Draft', ''],
  exported: ['Input files only', ''],
};

export const statusTag = s => tag((STATUS[s] || ['', ''])[1], (STATUS[s] || [s])[0]);

export const progressBar = f =>
  h(
    'div',
    {
      class: 'bar' + (f == null ? ' ind' : ''),
      role: 'progressbar',
      'aria-valuenow': f == null ? null : Math.round(100 * f),
    },
    h('i', { style: f == null ? null : { width: Math.max(2, 100 * f) + '%' } }),
  );

export const active = s => s === 'running' || s === 'queued';

export const LEVEL = {
  ok: ['Fine', 'ok'],
  warn: ['Look', 'warn'],
  bad: ['Problem', 'bad'],
  info: ['Note', ''],
};

/* the page of a new calculation with the structure and settings of a run; fix: {params, goal} to change */
export const repeat = guard(async (job, { params, goal: other, cores = job.cores, label } = {}) => {
  if (job.goal === 'hamiltonian') {
    go('own/hamiltonian/' + encodeURIComponent('run:' + job.id));
    return;
  }
  if (job.engine === 'own') {
    S.mem.again = { goal: job.goal, options: job.extra.options };
    go(`own/start/${job.goal}?base=${encodeURIComponent(job.extra.base)}`);
    return;
  }
  await structureFromRun(job.id);
  const g = other || job.goal;
  const old = repeatable(job).params;
  S.mem.reuse =
    g === job.goal
      ? { goal: g, params: { ...old, ...params }, extra: job.extra, cores }
      : { goal: g, params: { ...old, options: {}, ...params }, cores };
  for (const [k, v] of Object.entries(S.mem.reuse.params)) if (v === null) delete S.mem.reuse.params[k]; // suggested anew
  const change = label?.match(/^Repeat ((?:with|on) .+)$/);
  S.mem.reuse.note = `The settings of the run "${job.name}"${change ? ', but ' + change[1] : ''}.`;
  go('new?goal=' + g);
});

export async function structureFromRun(id) {
  const d = await api('structure', { job: id, ops: [] });
  const j = allRuns().find(x => x.id === id) || {};
  const m = S.boot.materials.find(x => x.id === j.material_id) || {};
  S.mem.structure = {
    structure: d.structure,
    info: d.info,
    view: d.view,
    character: d.character,
    name: m.name || d.info.formula,
    id: j.material_id,
    gap: m.gap_exp,
    computed: true,
  };
  S.mem.draft = null;
}

/* the program that made the numbers; results from elsewhere name it themselves */
export const program = (j, version) => {
  const m = j.imported;
  return m && m.program ? m.program + (version && m.version ? ' ' + m.version : '') : engine(j.engine).name;
};

/* settings for a new run: what the imported file did not say is left to Studio */
function repeatable(job) {
  if (!job.imported) return { params: job.params };
  const p = Object.fromEntries(Object.entries(job.params).filter(([, v]) => v != null));
  if (p.functional === 'unknown') delete p.functional;
  if (!p.smearing) delete p.smearing; // tetrahedron method: no width
  if (!engine(p.engine).runs) {
    delete p.engine; // Studio picks one it can run; the cutoff belongs to the program
    delete p.ecut;
  }
  return { params: p };
}
