/* Questions to the server, and when to ask them: once the typing stops, one at a time, every few seconds. */
import { S } from './state.js';

export async function api(path, body) {
  if (S.snapshot) return S.snapshot(path, body);
  let r;
  try {
    r = await fetch(
      '/api/' + path,
      body === undefined
        ? {}
        : {
            method: 'POST',
            headers: { 'Content-Type': 'application/json', 'X-Studio': S.boot ? S.boot.token : '' },
            body: JSON.stringify(body),
          },
    );
  } catch (e) {
    throw new Error(
      S.boot?.app
        ? 'DFT Studio has stopped, as it does when nobody has used it for a while. Open the app again: all runs are kept.'
        : 'Studio is not answering. Is the program still running in its terminal?',
      { cause: e },
    );
  }
  const t = await r.text();
  let d;
  try {
    d = JSON.parse(t);
  } catch (e) {
    d = t;
  }
  if (!r.ok) throw new Error((d && d.error) || r.statusText);
  return d;
}

export const later = (f, ms = 250) => {
  let t;
  return (...a) => {
    clearTimeout(t);
    t = setTimeout(() => f(...a), ms);
  };
};

export function every(ms, f) {
  const t = setInterval(() => {
    if (!document.hidden) f();
  }, ms);
  S.cleanup.push(() => clearInterval(t));
}

/* every functional of libxc: [{id, name, kind, family, usable, why, only, refs}]. only: the one engine that has it, if not all do */
export async function loadLibxc() {
  if (!S.libxc) S.libxc = Object.values((await api('libxc')).items);
  return S.libxc;
}

/* asks one question at a time: while an answer is on its way only the newest of the next questions is kept */
export function follower(ask, draw) {
  let busy = false;
  let again = null;
  return async function run(...a) {
    if (busy) {
      again = a;
      return;
    }
    busy = true;
    try {
      do {
        const now = again || a;
        again = null;
        let r;
        try {
          r = await ask(...now);
        } catch (e) {
          r = { broken: e.message };
        }
        if (!again) draw(r, ...now);
      } while (again);
    } finally {
      busy = false;
    }
  };
}
