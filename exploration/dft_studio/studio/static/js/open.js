/* DFT Studio: opening results that were computed elsewhere */
import { api } from './api.js';
import { dialog, errorBox, guard } from './dialogs.js';
import { clear, h } from './dom.js';
import { field } from './fields.js';
import { more, table } from './pieces.js';
import { go } from './route.js';
import { engine, S } from './state.js';
import { fmt } from './text.js';
import { watch } from './watch.js';

/* every file in a drop, also inside folders: [{file, name with its folder}] */
async function dropped(items) {
  const out = [];
  const walk = async (entry, base) => {
    if (entry.isFile)
      return out.push({
        file: await new Promise((ok, no) => entry.file(ok, no)),
        name: base + entry.name,
      });
    const reader = entry.createReader();
    for (;;) {
      const L = await new Promise((ok, no) => reader.readEntries(ok, no)); // at most 100 at a time
      if (!L.length) return null;
      for (const e of L) await walk(e, `${base}${entry.name}/`);
    }
  };
  /* the list of items is emptied after the first await: take the entries first */
  const entries = [...items].map(i => i.webkitGetAsEntry && i.webkitGetAsEntry()).filter(Boolean);
  for (const e of entries) await walk(e, '');
  return out;
}

/* files that never hold results and can be very large */
const IDLE = /(^|\/)(wfc[^/]*|WAVECAR|CHGCAR|CHG|charge-density[^/]*|POTCAR|[^/]*\.upf|UNK[^/]*)$/i;

export async function upload(files, onStep) {
  let session = '';
  let n = 0;
  for (const { file, name } of files) {
    onStep(`Reading ${name} (${++n} of ${files.length})…`);
    const r = await fetch(
      `/api/upload?name=${encodeURIComponent(name)}${session ? '&session=' + session : ''}`,
      { method: 'POST', headers: { 'X-Studio': S.boot.token }, body: file },
    );
    const d = await r.json().catch(() => ({}));
    if (!r.ok) throw new Error(d.error || r.statusText);
    session = d.session;
  }
  return session;
}

/* `job`: the run these results belong to; without it new runs are made */
export function openResults(job, first) {
  let files = [];
  const state = { path: '', name: '' };
  const list = h('div');
  const out = h('div');
  const size = n => (n > 1e6 ? fmt(n / 1e6, 3) + ' MB' : fmt(Math.max(1, n / 1e3), 3) + ' kB');
  const show = () => {
    clear(out);
    const L = files.slice(0, 8);
    clear(
      list,
      files.length > 0 &&
        h(
          'div.gap',
          table(
            ['File', 'Size', ''],
            L.map(f => [
              h('span.mono', f.name),
              size(f.file.size),
              h(
                'button.sm',
                {
                  'aria-label': `Leave out ${f.name}`,
                  onclick: () => {
                    files = files.filter(x => x !== f);
                    show();
                  },
                },
                'Leave out',
              ),
            ]),
            { num: [1] },
          ),
          files.length > L.length && h('p.muted.small', `and ${files.length - L.length} more`),
        ),
    );
  };
  const take = L => {
    files = files.concat(L.filter(f => f.file.size > 0 && !IDLE.test(f.name)));
    show();
  };
  const pick = a =>
    h('input', {
      type: 'file',
      multiple: true,
      style: { display: 'none' },
      ...a,
      onchange: e => {
        take([...e.target.files].map(f => ({ file: f, name: f.webkitRelativePath || f.name })));
        e.target.value = '';
      },
    });
  const zone = h(
    'div.dropzone',
    h('p', h('b', 'Drop files or a folder here')),
    h(
      'div.row',
      { style: { justifyContent: 'center' } },
      h('label.btn.sm', 'Choose files', pick({})),
      h('label.btn.sm', 'Choose a folder', pick({ webkitdirectory: true })),
    ),
  );
  zone.addEventListener('dragover', e => {
    e.preventDefault();
    zone.classList.add('over');
  });
  zone.addEventListener('dragleave', () => zone.classList.remove('over'));
  zone.addEventListener(
    'drop',
    guard(async e => {
      e.preventDefault();
      zone.classList.remove('over');
      take(await dropped(e.dataTransfer.items));
    }),
  );
  const start = h('button.primary', 'Open');
  start.addEventListener('click', async () => {
    start.disabled = true;
    const line = h('p.muted.small', 'Reading…');
    clear(out, line);
    try {
      if (!files.length && !state.path.trim()) throw new Error('Choose files first, or name a folder.');
      const q = files.length
        ? { session: await upload(files, t => (line.textContent = t)) }
        : { path: state.path };
      line.textContent = 'Working out what is in these files…';
      const r = await api('open', { ...q, into: job && job.id, name: state.name });
      watch();
      const n = r.ids.length;
      if (r.skipped.length) {
        /* say what was left out before moving on */
        clear(
          out,
          h(
            'div.msg.warn',
            h('b', `Opened ${n} calculation${n > 1 ? 's' : ''}. `),
            'Some files could not be read:',
            h(
              'ul',
              r.skipped.map(t => h('li', t)),
            ),
          ),
          h(
            'button.primary',
            { style: { marginTop: '10px' }, onclick: () => arrive(r.ids) },
            'Show the results',
          ),
        );
        return;
      }
      arrive(r.ids);
    } catch (e) {
      clear(out, errorBox(e));
    } finally {
      start.disabled = false;
    }
  });
  const d = dialog(
    job ? 'Open the results of this run' : 'Open results computed elsewhere',
    h(
      'div.gap',
      h(
        'p.muted',
        job
          ? engine(job.engine).id === 'vasp'
            ? 'Add vasprun.xml. For bands add the files of both steps, from their two folders.'
            : 'Add results.tgz: the script run.sh writes it next to the outputs when it ends.'
          : 'From a cluster, a colleague or an older project. Studio reads the output and shows it on the same page as its own runs.',
      ),
      zone,
      list,
      !job &&
        field(
          'Name (optional)',
          h('input', {
            placeholder: 'Taken from the material and the file',
            oninput: e => (state.name = e.target.value),
          }),
        ),
      more('A folder on the computer that runs Studio', 'nothing is uploaded', () =>
        field(
          'Folder or file',
          h('input.mono', {
            placeholder: '/home/me/calculations/silicon',
            oninput: e => (state.path = e.target.value),
          }),
          'Used when no files are chosen above. Outputs in the folder itself are read, and the XML files of Quantum ESPRESSO and VASP in its subfolders.',
        ),
      ),
      h('div.row', start),
      out,
      !job && more('What can be opened', 'programs and files', canOpen),
    ),
  );
  function arrive(ids) {
    d.close();
    const to = ids.length === 1 ? 'run/' + ids[0] : 'runs';
    if (location.hash === '#/' + to) return window.dispatchEvent(new HashChangeEvent('hashchange'));
    return go(to);
  }
  if (first) take(first);
}

function canOpen() {
  return h(
    'div.gap',
    table(
      ['Program', 'Files', 'What you get'],
      [
        [
          'DFT Studio',
          h('span.mono', 'results.tgz'),
          'Everything: it goes back into the run whose bundle you downloaded',
        ],
        [
          'Quantum ESPRESSO',
          h('span', 'output of pw.x, ', h('span.mono', 'data-file-schema.xml')),
          'Energy, forces, gap, bands, relaxation',
        ],
        [
          'VASP',
          h('span.mono', 'vasprun.xml'),
          'Energy, forces, gap, bands, relaxation, density of states, dielectric function',
        ],
        ['GPAW', h('span.mono', '.gpw'), 'Energy, forces, gap, bands'],
        [
          'ABINIT, FHI-aims, CASTEP, NWChem, ORCA, Gaussian, GAMESS, ONETEP, Turbomole',
          'main output',
          'Energy, forces, relaxation',
        ],
      ],
    ),
    h(
      'ul.small',
      h('li', 'Files that belong together become one run: add the ground state and the band path in one go.'),
      h('li', 'Compressed files (.gz, .xz, .bz2) and archives (.zip, .tgz) work as they are.'),
      h(
        'li',
        'What a file does not say is shown as unknown. Studio does not guess k-points, cutoffs or functionals.',
      ),
    ),
  );
}
