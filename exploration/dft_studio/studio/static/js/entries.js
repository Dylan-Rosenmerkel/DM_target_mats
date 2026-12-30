/* What people add themselves: the kinds of entries, and the buttons to save, export and delete one. */
import { api, later } from './api.js';
import { guard, save, toast } from './dialogs.js';
import { h } from './dom.js';
import { go, show } from './route.js';
import { S } from './state.js';

export const ADD = {
  functional: {
    name: 'A functional',
    what: 'Change the share of exact exchange, combine library parts, or write the exchange as a formula.',
    done: 'It is in the list of functionals now, under "Yours".',
  },
  model: {
    name: 'An interaction of dark matter',
    what: 'Write down the force as a formula. The Rate Lab turns it into rates, spectra and reach.',
    done: 'It is in the Rate Lab now, under "Yours".',
  },
  calculation: {
    name: 'A calculation',
    also: 'python, script, program, post-processing, analysis, workflow, plugin, extension, finished run, map, film',
    what: 'A short Python function: with new DFT, on a finished run, or around another program. Studio starts it, follows it and draws what it returns.',
    done: 'It is on the page of own calculations now, under "Yours".',
  },
  hamiltonian: {
    name: 'A Hamiltonian',
    also: 'tight binding, hopping, model, lattice, Hubbard, Haldane, Kane-Mele, Zeeman, field, strain, superconductor, Majorana, Chern',
    what: 'Your own orbitals and terms, or a change to the bands of a finished run. Sliders move the bands while you watch.',
    done: 'It is on the page of Hamiltonians now, under "Yours".',
  },
};

const PROGRAMS = ['calculation', 'hamiltonian']; // kinds that are Python files

/* saving and deleting return the menus anew */
function takeMenus({ functionals, models, goals, hamiltonians, broken }) {
  Object.assign(S.boot, { functionals, models, goals, hamiltonians, broken });
  if (S.mem.rates) for (const m of models) if (m.own) delete S.mem.rates.params[m.id];
}

/* the row of buttons under an editor. get(): the entry; next: [[label, id => go somewhere]] */
export function ownButtons(kind, old, get, next) {
  const keep = then =>
    guard(async () => {
      const r = await api('own_save', { kind, entry: get(), replaces: old && old.id });
      takeMenus(r);
      toast(ADD[kind].done);
      then(r.id);
    });
  return h(
    'div.row',
    next.map(([label, then], i) => h(i ? 'button' : 'button.primary', { onclick: keep(then) }, label)),
    h('button', { onclick: keep(() => go('own')) }, 'Save'),
    old && h('span', { style: { flex: 1 } }),
    old &&
      h(
        'button.quiet',
        {
          onclick: guard(async () => {
            const { text } = await api(`own_source?kind=${kind}&id=${old.id}`);
            save(old.id + (PROGRAMS.includes(kind) ? '.py' : '.json'), text);
          }),
        },
        'Download the file',
      ),
    old &&
      h(
        'button.quiet',
        {
          onclick: guard(async () => {
            const entry = await api(`own_source?kind=${kind}&id=${old.id}`);
            takeMenus(await api('own_delete', { kind, id: old.id }));
            go('own');
            toast(`${old.name} deleted`, {
              label: 'Undo',
              act: async () => {
                const again = PROGRAMS.includes(kind) ? entry.text : JSON.parse(entry.text);
                takeMenus(await api('own_save', { kind, entry: again }));
                show();
              },
            });
          }),
        },
        'Delete',
      ),
  );
}

/* asks the server what it thinks of an entry whenever it changed; only the last answer is drawn */
export function watcher(kind, get, draw) {
  let turn = 0;
  return later(async () => {
    const now = ++turn;
    let r;
    try {
      r = await api('own_check', { kind, entry: get() });
    } catch (e) {
      r = { error: e.message };
    }
    if (now === turn) draw(r);
  }, 300);
}
