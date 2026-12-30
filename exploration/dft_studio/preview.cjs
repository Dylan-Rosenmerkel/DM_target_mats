/* Makes a copy of Studio that needs no server: the page plus recorded answers.

     python -m studio --no-browser --port 8790 &            (with an empty DFT_STUDIO_DIR, so that only the examples show)
     node preview.cjs http://127.0.0.1:8790 OUTPUT_FOLDER
     node preview.cjs http://127.0.0.1:8790 OUTPUT_FOLDER --add run/example-PbS-dot gallery      (to a copy that is there)
     node preview.cjs http://127.0.0.1:8790 OUTPUT_FOLDER --file demo.html                       (one page that holds it all)

   Every page is opened in Chromium, the click-downs are opened, the usual choices are made, and each answer of the server is
   kept. The result can be opened by any web server or published as a set of static files. Needs node with Playwright. */
'use strict';
const fs = require('fs');
const path = require('path');
const { chromium } = require('playwright');
const PAGES = require('./tests/pages.json');
const expose = require('./tests/expose.cjs');

const [base, out, how, ...rest] = process.argv.slice(2);
if (!out || (how && !(['--add', '--file'].includes(how) && rest.length))) {
  console.error(
    'usage: node preview.cjs http://127.0.0.1:PORT OUTPUT_FOLDER [--add PAGE... | --file NAME.html]',
  );
  process.exit(2);
}
const STATIC = path.join(__dirname, 'studio', 'static');
const CHUNK = 600e3; // characters per data file
const TARGETS = /\/(Si|Ge|GaAs|SrSn2As2)\//;
const FORMULAS = ['SrSn2As2', 'EuCd2As2', 'BN', 'GaAs', 'CsPbI3', 'SrTiO3', 'MgB2', 'Bi2Se3'];
/* besides those of the first page: materials that a visitor is likely to try */
const POPULAR = [
  'cur-GaAs-zincblende',
  'cur-Ge-diamond',
  'cur-GaN-wurtzite',
  'cur-MgO-rocksalt',
  'cur-NaCl-rocksalt',
  'cur-PbS-rocksalt',
  'cur-BN-hbn',
  'cur-C-graphite',
  'cur-Bi2Se3-tetradymite',
  'cur-Al-fcc',
  'cur-Cu-fcc',
  'mol-g2-c6h6',
];
const answers = new Map();

/* what a request is known by; the page builds the same text (see SHIM) */
const key = (url, body) => url + (body ? '\n' + body : '');

async function record(page) {
  page.on('request', r => open.add(r));
  page.on('requestfinished', r => open.delete(r));
  page.on('requestfailed', r => open.delete(r));
  page.on('response', async r => {
    const u = r.url();
    if (!u.includes('/api/') || r.status() !== 200) return;
    const q = u.slice(u.indexOf('/api/') + 5);
    if (/^(csv|bundle|pictures)/.test(q)) return; // pictures are asked for in varying groups: see below
    try {
      answers.set(key(q, r.request().postData()), await r.text());
    } catch {
      /* the page moved on before the answer was read */
    }
  });
}
/* waits until no request has been open for a fifth of a second */
const open = new Set();
async function settle(page) {
  for (let quiet = 0; quiet < 4; quiet = open.size ? 0 : quiet + 1) await page.waitForTimeout(50);
}

async function openAll(page) {
  let done = false;
  for (let i = 0; i < 8; i++) {
    const n = await page.evaluate(() => {
      const closed = [...document.querySelectorAll('main details:not([open]) > summary')];
      closed.forEach(s => s.click());
      return closed.length;
    });
    if (!n && done) break; // twice nothing left to open
    done = !n;
    if (done) await page.waitForTimeout(400); // some pages wait a moment before they ask, and draw their rows after it
    await settle(page);
  }
}
const seen = new Set();
async function visit(page, hash, act = openAll) {
  if (seen.has(hash)) return;
  seen.add(hash);
  console.log(`${answers.size} answers; opening ${hash}`);
  await page.goto(`${base}/#/${hash}`);
  await settle(page);
  open.clear();
  await page.reload(); // choices of an earlier page must not leak into the requests
  await settle(page);
  await act(page);
}

/* a finished run: all its parts */
async function run(page) {
  await openAll(page);
  for (const id of await page.$$eval('main .parts button', L => L.map(e => e.dataset.id))) {
    await page.$eval(`main .parts [data-id="${id}"]`, e => e.click());
    await settle(page);
    await openAll(page);
  }
}

/* a new calculation: everything opened, at each accuracy */
async function calculation(page) {
  for (const name of ['Quick look', 'Tight', 'Standard']) {
    await page
      .locator('.picks.three .pick', { hasText: name })
      .click({ timeout: 2000 })
      .catch(() => {}); // builders have none
    await page.waitForTimeout(400); // the page itself waits a moment before it asks
    await settle(page);
  }
  await openAll(page);
}

/* the crystals that the first page offers one after the other */
async function firstPage(page) {
  for (let i = 0; i < 9; i++) {
    await page.getByRole('button', { name: 'Another' }).click();
    await page.waitForTimeout(300);
    await settle(page);
  }
}

/* every picture is made when it comes near the window; some have buttons */
async function gallery(page) {
  for (const card of await page.locator('.exhibit').all()) {
    await card.scrollIntoViewIfNeeded();
    await card.locator('[aria-busy]').waitFor({ state: 'detached', timeout: 60000 });
    for (const b of await card.locator('.seg button').all()) {
      await b.click();
      await settle(page);
    }
  }
}

/* every interaction with every material that is worth comparing */
async function rates(page, boot) {
  await openAll(page);
  for (const m of boot.models) {
    await page.getByLabel('Model', { exact: true }).selectOption(m.id);
    await page.waitForTimeout(600); // the page itself waits a moment before it asks
    await settle(page);
    const material = page.getByLabel('Material response').first();
    const ids = await material.locator('option').evaluateAll(L => L.map(o => o.value));
    for (const id of ids.filter(v => TARGETS.test(v) || v.startsWith('job:'))) {
      await material.selectOption(id);
      await page.waitForTimeout(600);
      await settle(page);
    }
  }
}

const SHIM = `/* answers recorded from a running Studio, in place of its server */
import { toast } from './dialogs.js';
import { S } from './state.js';

(() => {
  const chunks = {};
  const load = n => (chunks[n] = chunks[n] || fetch('data/' + n).then(r => r.json()));
  const index = load('index.json');
  const key = (url, body) => url + (body === undefined ? '' : '\\n' + JSON.stringify(body));
  S.first = 'gallery'; // what there is to see comes first
  /* nothing can be calculated here: Start leads to a finished run of the same kind */
  const finished = goal => {
    const same = S.boot.examples.filter(j => j.goal === goal);
    const now = S.mem.structure?.info.formula;
    const j = same.find(x => x.formula === now) || same[0];
    if (!j) throw new Error('The demo has no finished calculation of this kind. The program itself can do it.');
    toast(
      j.formula === now
        ? 'The demo shows a calculation that was finished before.'
        : 'The demo calculates nothing. This is a finished calculation of the same kind, for ' + j.formula + '.',
    );
    return { id: j.id };
  };
  S.snapshot = async (url, body) => {
    if (url === 'launch') return finished(body.goal);
    if (url === 'pictures') {
      const known = await index;
      const L = body.ids.filter(id => known['picture ' + id]);
      return Object.fromEntries(
        await Promise.all(
          L.map(async id => [id, (await load(known['picture ' + id]))['picture ' + id]]),
        ),
      );
    }
    const file = (await index)[key(url, body)];
    if (!file)
      throw new Error(
        'This is a demo with recorded answers, and this choice is not among them. Try silicon, gallium arsenide or SrSn2As2, or use the program itself.',
      );
    return structuredClone((await load(file))[key(url, body)]);
  };
  document.addEventListener(
    'click',
    e => {
      const a = e.target.closest('a[href^="/api/"], a[download]');
      if (!a) return;
      e.preventDefault();
      toast('Downloads work in the installed program.');
    },
    true,
  );
})();
`;

/* the copy as one page that needs no server and no network; every file of answers is packed inside it */
function onePage(name) {
  const zlib = require('zlib');
  const read = f => fs.readFileSync(path.join(out, f));
  const text = f => read(f).toString('utf8');
  const packed = b => b.toString('base64');
  const load = "fetch('data/' + n).then(r => r.json())";
  const UNPACK = `const unpacked = async name => {
  const b = Uint8Array.from(atob(document.getElementById(name).textContent), c => c.charCodeAt(0));
  return new Response(new Blob([b]).stream().pipeThrough(new DecompressionStream('gzip'))).json();
};
`;
  const css = text('app.css').replace(
    /url\((fonts\/[^)]+)\)/g,
    (_, f) => `url(data:font/woff2;base64,${packed(read(f))})`,
  );
  const data = fs.readdirSync(path.join(out, 'data')).map(f => {
    const z = zlib.gzipSync(read('data/' + f), { level: 9 });
    return `<script type="text/plain" id="${f}">${packed(z)}</script>`;
  });
  const modules = joined(['snapshot.js', 'start.js'], f => text('js/' + f));
  if (!modules.includes(load)) throw new Error('snapshot.js does not load its answers as expected');
  const js = (UNPACK + modules.replace(load, 'unpacked(n)')).replaceAll('</script', '<\\/script');
  const html = text('index.html')
    .replace('<link rel="stylesheet" href="app.css" />', () => `<style>\n${css}\n</style>`)
    .replace(/<script type="module" src="js\/snapshot.js"><\/script>\s*/, () => data.join('\n') + '\n')
    .replace(/<script type="module" src="js\/start.js"><\/script>/, () => `<script>\n${js}\n</script>`);
  if (html.includes('<script type="module"')) throw new Error('index.html loads its modules in another way');
  fs.writeFileSync(name, html);
  console.log(`${name}: ${(html.length / 1e6).toFixed(1)} MB`);
}

/* The modules as one script, in the order in which a browser runs them. Each becomes a function that hands out what it exports: this needs modules
   that do not depend on each other in a circle and no name exported twice, see tests/test_modules.py */
function joined(entries, read) {
  const done = new Set();
  const parts = ["'use strict';"];
  const add = file => {
    if (done.has(file)) return;
    done.add(file);
    let js = read(file);
    for (const m of js.matchAll(/^import (?:\{[^}]*\} from )?'\.\/([\w.]+)';$/gm)) add(m[1]);
    js = js.replace(/^import (?:\{[^}]*\} from )?'[^']+';\n/gm, '');
    const names = [...js.matchAll(/^export (?:const|let|class|(?:async )?function\*?) ([\w$]+)/gm)].map(
      m => m[1],
    );
    js = js.replace(/^export /gm, '');
    parts.push(`const { ${names.join(', ')} } = (() => {\n${js}return { ${names.join(', ')} };\n})();`);
  };
  entries.forEach(add);
  return parts.join('\n');
}

/* the answers of a copy that is already there */
function known() {
  for (const f of fs.readdirSync(path.join(out, 'data')).filter(x => x.startsWith('part')))
    for (const [k, d] of Object.entries(JSON.parse(fs.readFileSync(path.join(out, 'data', f), 'utf8'))))
      answers.set(k, typeof d === 'string' ? d : JSON.stringify(d));
}

/* every page there is */
async function everything(page, boot) {
  await visit(page, 'home', firstPage);
  await visit(page, 'gallery', gallery);
  await visit(page, 'rates', p => rates(p, boot));
  for (const j of boot.examples) {
    await visit(page, 'run/' + j.id, run);
    await visit(page, 'report/' + j.id);
  }
  for (const g of new Set(boot.examples.map(j => j.group).filter(Boolean)))
    for (const view of ['sheet/', 'report/sheet/']) await visit(page, view + g);
  for (const p of PAGES) await visit(page, p);
  for (const g of boot.goals) await visit(page, `new?m=cur-Si-diamond&goal=${g.id}`, calculation);
  await expose(page);
  const [shown, asked] = await page.evaluate(async () => {
    const { SHOWPIECES, ASKED_FIRST } = await import('/js/home.js');
    return [SHOWPIECES, ASKED_FIRST];
  });
  for (const m of [...shown, ...POPULAR]) {
    await visit(page, 'material/' + m);
    for (const g of asked) await visit(page, `new?m=${m}&goal=${g}`, calculation);
  }
}

/* what a page given by hand needs */
const WAYS = { home: firstPage, gallery, run, new: calculation };

(async () => {
  if (how === '--file') {
    await onePage(rest[0]);
    return;
  }
  const browser = await chromium.launch({
    args: ['--use-gl=swiftshader', '--enable-webgl', '--ignore-gpu-blocklist'],
  });
  const context = await browser.newContext({ viewport: { width: 1360, height: 900 } });
  const page = await context.newPage();
  await record(page);
  const boot = await (await fetch(base + '/api/boot')).json();

  if (how === '--add') {
    known();
    for (const p of rest) {
      const name = p.split(/[/?]/)[0];
      await visit(page, p, name === 'rates' ? q => rates(q, boot) : WAYS[name]);
    }
  } else await everything(page, boot);
  await browser.close();

  /* the structure of every material, as its page and as the calculation page ask for it */
  const post = async (url, body) => {
    const r = await fetch(`${base}/api/${url}`, {
      method: 'POST',
      headers: { 'Content-Type': 'application/json', 'X-Studio': boot.token },
      body: JSON.stringify(body),
    });
    return r.ok ? r.text() : null;
  };
  for (const m of boot.materials.filter(x => x.source !== 'prototype'))
    for (const body of [{ id: m.id }, m.source === 'porous' && { id: m.id, ops: [{ op: 'conventional' }] }]) {
      const text = body && (await post('structure', body));
      if (text) answers.set(key('structure', JSON.stringify(body)), text);
    }
  /* the data sheet of every material */
  for (const { id } of boot.materials) {
    const url = `datasheet?material=${id}`;
    const r = await fetch(`${base}/api/${url}`);
    if (r.ok) answers.set(key(url), await r.text());
  }
  /* structures proposed for a formula, for a few that a visitor may try */
  for (const formula of FORMULAS) {
    const body = { formula };
    const text = await post('propose', body);
    if (text) answers.set(key('propose', JSON.stringify(body)), text);
  }
  /* the small drawings of all materials and examples, one answer each */
  const drawn = [...boot.materials.map(m => m.id), ...boot.examples.map(j => 'job:' + j.id)];
  for (let i = 0; i < drawn.length; i += 200)
    for (const [id, p] of Object.entries(
      JSON.parse(await post('pictures', { ids: drawn.slice(i, i + 200) })),
    ))
      answers.set('picture ' + id, JSON.stringify(p));

  fs.rmSync(out, { recursive: true, force: true });
  fs.mkdirSync(path.join(out, 'data'), { recursive: true });
  const index = {};
  let chunk = {};
  let size = 0;
  let n = 0;
  const flush = () => {
    if (!size) return;
    fs.writeFileSync(path.join(out, 'data', `part${n++}.json`), JSON.stringify(chunk));
    [chunk, size] = [{}, 0];
  };
  for (const [k, text] of answers) {
    let d;
    try {
      d = JSON.parse(text);
    } catch {
      d = text;
    }
    if (k === 'boot') {
      delete d.token;
      d.work = '';
      d.own.folder = '~/DFT-Studio/own';
      for (const e of Object.values(d.status)) if (e && e.where) e.where = '';
    }
    if (k.startsWith('job?')) delete d.folder; // where the run lies on this computer
    const clean = JSON.stringify(d).replaceAll(process.env.HOME + '/', '~/');
    if (size + clean.length > CHUNK) flush();
    chunk[k] = JSON.parse(clean);
    index[k] = `part${n}.json`;
    size += clean.length;
  }
  flush();
  fs.writeFileSync(path.join(out, 'data', 'index.json'), JSON.stringify(index));

  fs.cpSync(path.join(STATIC, 'js'), path.join(out, 'js'), { recursive: true });
  fs.cpSync(path.join(STATIC, 'fonts'), path.join(out, 'fonts'), { recursive: true });
  fs.copyFileSync(path.join(STATIC, 'app.css'), path.join(out, 'app.css'));
  fs.writeFileSync(path.join(out, 'js', 'snapshot.js'), SHIM);
  const html = fs
    .readFileSync(path.join(STATIC, 'index.html'), 'utf8')
    .replace(
      /(<title>.*<\/title>)/,
      `$1
    <meta
      name="claude:search"
      content="Preview of DFT Studio, a program for running density functional theory calculations of materials. Browse crystals, MOFs and molecules in 3D, see how a calculation is set up, open finished runs with band structures, phonons, spectra and dark-matter event rates, and read the guide. Answers are recorded; nothing is computed here."
    />`,
    )
    .replace(
      '<script type="module" src="js/start.js">',
      '<script type="module" src="js/snapshot.js"></script>\n    <script type="module" src="js/start.js">',
    );
  fs.writeFileSync(path.join(out, 'index.html'), html);
  const total = fs
    .readdirSync(path.join(out, 'data'))
    .reduce((s, f) => s + fs.statSync(path.join(out, 'data', f)).size, 0);
  console.log(`${answers.size} answers, ${(total / 1e6).toFixed(1)} MB in ${n + 1} files`);
})();
