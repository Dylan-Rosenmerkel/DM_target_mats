/* Other computers that Studio can send runs to: the list in Settings, and the choice before a start. */
import { api } from './api.js';
import { dialog, guard, toast } from './dialogs.js';
import { clear, h } from './dom.js';
import { field, numField, select } from './fields.js';
import { link, more, table } from './pieces.js';
import { S } from './state.js';
import { ago } from './text.js';

const QUEUES = [
  ['slurm', 'Slurm (sbatch)'],
  ['pbs', 'PBS (qsub)'],
  ['none', 'No queue: start at once'],
];
export const clusterList = () => (S.boot.settings && S.boot.settings.clusters) || [];

async function storeClusters(L) {
  const r = await api('settings', { clusters: L });
  S.boot.settings.clusters = r.settings.clusters;
}

/* what a test login found, in one or two lines */
function clusterFindings({ programs, missing }) {
  const names = Object.keys(programs).filter(n => !['sbatch', 'qsub', 'srun', 'python3'].includes(n));
  return h(
    'div.gap',
    h(
      `div.msg.${missing.length ? 'warn' : 'ok'}`,
      h('b', missing.length ? 'Connected, but: ' : 'Connected. '),
      missing.length ? missing.join(' ') : `Found ${names.join(', ')}.`,
    ),
    more('What was found', '', () =>
      table(
        ['Program', 'Where'],
        Object.entries(programs).map(([k, v]) => [k, h('span.mono', v)]),
      ),
    ),
  );
}

/* add or change one cluster */
function editCluster(old, done) {
  const c = { scheduler: 'slurm', folder: '~/dft_studio', cores: 16, hours: 24, ...old };
  const out = h('div', { 'aria-live': 'polite' });
  const text = (k, label, placeholder, hint) =>
    field(
      label,
      h('input', {
        value: c[k] || '',
        placeholder,
        spellcheck: 'false',
        autocapitalize: 'off',
        oninput: e => (c[k] = e.target.value.trim()),
      }),
      hint,
    );
  const lines = (k, label, placeholder, hint) =>
    field(
      label,
      h('textarea.mono', {
        rows: 4,
        value: c[k] || '',
        placeholder,
        spellcheck: 'false',
        oninput: e => (c[k] = e.target.value),
      }),
      hint,
    );
  const box = dialog(
    old ? old.name : 'Add a cluster',
    h(
      'div.gap',
      h(
        'p.muted',
        'Studio uses the ssh of this computer and your own login. It never asks for a password: the login has to work without one. ',
        link('#/guide/elsewhere', 'How to set that up'),
      ),
      h(
        'div.fields',
        text('name', 'Name', 'Cluster'),
        text('host', 'Address', 'name@login.example.edu', 'Or a name from ~/.ssh/config.'),
        field(
          'Queue',
          select(QUEUES, c.scheduler, v => (c.scheduler = v)),
        ),
        numField('Cores per run', c.cores, v => (c.cores = v), { min: 1, step: 1 }),
        numField('Time limit (hours)', c.hours, v => (c.hours = v), { min: 0.1 }),
        text('folder', 'Folder for runs', '~/dft_studio', 'Best on the scratch disk.'),
      ),
      lines(
        'setup',
        'Set-up lines',
        'module load gpaw\nmodule load quantum-espresso',
        'What you type there before you can start gpaw or pw.x.',
      ),
      more('Lines for the queue', 'account, partition, memory', () =>
        lines('header', 'Added at the top of the script', '#SBATCH --account=…\n#SBATCH --partition=…'),
      ),
      out,
      h(
        'div.row',
        h(
          'button.primary',
          {
            onclick: guard(async () => {
              const L = clusterList();
              await storeClusters(old ? L.map(x => (x.name === old.name ? c : x)) : [...L, c]);
              box.close();
              done();
            }),
          },
          'Save',
        ),
        h(
          'button',
          {
            onclick: guard(async e => {
              const b = e.currentTarget;
              b.disabled = true;
              clear(out, h('p.muted', 'Logging in …'));
              try {
                clear(out, clusterFindings(await api('cluster_test', c)));
              } catch (x) {
                clear(out, h('div.msg.bad', x.message));
              } finally {
                b.disabled = false;
              }
            }),
          },
          'Test the connection',
        ),
      ),
    ),
  );
}

/* the part of Settings */
export function clusterCard() {
  const box = h('div.card.gap');
  const change = async L => {
    await storeClusters(L);
    draw();
  };
  const remove = guard(async c => {
    const before = clusterList();
    await change(before.filter(x => x.name !== c.name));
    toast(`${c.name} removed from the list. Its files stay where they are.`, {
      label: 'Undo',
      act: () => change(before),
    });
  });
  const draw = () => {
    const L = clusterList();
    clear(
      box,
      h('h2', 'Clusters'),
      h(
        'p.muted',
        L.length
          ? 'Before a start you choose where the run goes. Studio follows it there and brings the results back.'
          : 'Studio can send runs to a cluster over ssh, follow them, and bring the results back.',
      ),
      L.length > 0 &&
        table(
          ['Name', 'Address', 'Queue', 'Cores', ''],
          L.map(c => [
            c.name,
            h('span.mono', c.host),
            QUEUES.find(q => q[0] === c.scheduler)[1].replace(/[ :].*/, ''),
            c.cores,
            h(
              'span.row',
              h('button.sm', { onclick: () => editCluster(c, draw) }, 'Change'),
              h('button.sm', { onclick: () => remove(c) }, 'Remove'),
            ),
          ]),
        ),
      h('div', h('button', { onclick: () => editCluster(null, draw) }, 'Add a cluster')),
    );
  };
  draw();
  return box;
}

/* where the next run goes; nothing to choose while there is only this computer */
export function whereToRun(now, on) {
  const L = clusterList();
  if (!L.length) return null;
  return field(
    'Run on',
    select([['', 'This computer'], ...L.map(c => [c.name, `${c.name}, ${c.cores} cores`])], now || '', on),
  );
}

/* the state of a run that is somewhere else, for its page */
export function remoteFacts({ state: s }) {
  const r = s.remote;
  if (!r) return null;
  const where = {
    sending: 'The files are on their way.',
    waiting: `Job ${r.job} waits in the queue.`,
    running: `Job ${r.job} is running.`,
    unknown: `Job ${r.job}: the queue did not answer. Studio asks again.`,
  };
  return h(
    'div.gap',
    h(
      'p.muted',
      h('b', r.cluster),
      ': ',
      where[r.queue] || `Job ${r.job} has ended. Studio is fetching its files.`,
      r.seen && ` Last look ${ago(r.seen)}.`,
    ),
    r.trouble &&
      h(
        'div.msg.warn',
        h('b', 'No contact. '),
        r.trouble,
        ' The run goes on without Studio in the meantime.',
      ),
  );
}
