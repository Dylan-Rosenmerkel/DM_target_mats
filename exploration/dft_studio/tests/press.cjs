// Presses every button, box and menu of a running Studio once, page by page, and reports script errors and error messages.
// Nothing is started, deleted or fetched from elsewhere: those requests are stopped in the browser.
//   node press.cjs http://127.0.0.1:8765              all pages
//   node press.cjs http://127.0.0.1:8765 run/ new?    pages whose address begins like this
const { chromium } = require('playwright');

const PAGES = [
  'home',
  'materials',
  'material/cur-Si-diamond',
  'material/cur-MoS2-2H',
  'material/por-irmof-1',
  'material/mol-naphthalene',
  'runs',
  'sheet/example-silicon',
  'compare/example-Si-bands/example-Si-wannier',
  'report/example-MnF2-magnetic',
  'interfaces',
  'interfaces?one=cur-Si-diamond',
  'interfaces?ribbon=cur-C-graphite',
  'interfaces?dot=cur-PbS-rocksalt',
  'defects',
  'hops',
  'rates',
  'toolbox',
  'own',
  'own/functional',
  'own/model',
  'own/calculation',
  'own/hamiltonian',
  'own/hamiltonian?base=example-MoS2-berry',
  'neutrons?run=example-Si-phonons',
  'neutrons?run=example-MnF2-magnetic',
  'synthesis',
  'synthesis?run=example-BaSnO3-stability',
  'guide',
  'methods',
  'speed',
  'settings',
];
/* what changes something outside the page, or leaves the computer */
const HELD =
  /\/api\/(launch|job$|get_pseudos|search|settings|own|delete|save|open|upload|clusters?|bring_back|show_folder|keep_rate|forget_rate)/;
const SKIP = /^(Start|Stop|Delete|Remove|Get the|Search$|Asking|Relax these|Undo|Close)/;
/* right answers, also to a button that was pressed with nothing filled in, or where it makes no sense */
const FAIR =
  /^(Error: )?(Copied$|This browser will tell you|First paste or build|That did not work. Choose files first|None of these elements carries|supercell factors must be at least|"" is not a chemical element)/;
/* on the page for a new calculation: every program is pressed for every question, and the page says what it cannot do */
const REFUSED =
  /cannot do this combination in Studio\.$|: The built-in engine has no spin polarisation\. Use GPAW|^No pseudopotential file for|^Wannier functions with spin-orbit coupling need Quantum ESPRESSO here/;
const MOST = 260; // presses on one page; a page that has more is reported

(async () => {
  const [base, ...only] = process.argv.slice(2);
  const browser = await chromium.launch({
    args: ['--use-gl=swiftshader', '--enable-webgl', '--ignore-gpu-blocklist'],
  });
  const boot = await (await fetch(base + '/api/boot')).json();
  const all = [
    ...PAGES,
    ...boot.examples.map(j => 'run/' + j.id),
    ...boot.goals.map(g => 'new?m=cur-Si-diamond&goal=' + g.id),
  ].filter(p => !only.length || only.some(o => p.startsWith(o)));
  const problems = new Set();
  let presses = 0;
  let downloads = 0;

  const visit = async p => {
    const context = await browser.newContext({
      viewport: { width: 1360, height: 900 },
      acceptDownloads: true,
      permissions: ['clipboard-read', 'clipboard-write', 'notifications'],
    });
    const page = await context.newPage();
    let where = p;
    page.on('pageerror', e => problems.add(`${where}: ${e.message}`));
    page.on('console', m => {
      /* errors that the page caught arrive as warnings */
      if (HELD.test(m.location().url)) return;
      if (FAIR.test(m.text()) || /status of 400/.test(m.text())) return; // the page shows the reason, which is judged below
      if (['error', 'warning'].includes(m.type()) && !/held back|GPU|WebGL|GL Driver/.test(m.text()))
        problems.add(`${where}: ${m.text().split('\n')[0]}`);
    });
    page.on('dialog', d => d.dismiss());
    await page.route(HELD, r =>
      r.request().method() === 'POST'
        ? r.fulfill({
            status: 400,
            contentType: 'application/json',
            body: '{"error":"held back by the test"}',
          })
        : r.continue(),
    );
    const settle = async () => {
      await page.waitForTimeout(120);
      await page
        .waitForFunction(() => !document.querySelector('main .wait, dialog .wait'), null, { timeout: 60000 })
        .catch(() => problems.add(`${where}: still working after a minute`));
    };
    const open = async () => {
      await page.goto('about:blank');
      await page.goto(`${base}/#/${p}`);
      await page.waitForFunction(() => document.querySelector('main')?.innerText.length > 30, null, {
        timeout: 30000,
      });
      await settle();
    };
    /* marks the next control that has not been used yet: one that the last press has brought up, before it is gone again, or else the first.
       Returns its name and the names of all that wait */
    const next = (used, seen) =>
      page.evaluate(
        ([used_, seen_, skip]) => {
          const root = document.querySelector('dialog[open]') || document.body;
          for (const e of root.querySelectorAll('details:not([open])')) if (e.offsetParent) e.open = true;
          document.querySelector('[data-press]')?.removeAttribute('data-press');
          const waiting = [];
          for (const e of root.querySelectorAll('button, select, input[type=checkbox]')) {
            const title = e
              .closest('dialog, .card, .panel, .choice, details')
              ?.querySelector('h2, summary')?.innerText;
            const text =
              (e.tagName === 'SELECT' ? 'menu ' + e.length : e.closest('label')?.innerText || e.innerText) ||
              '';
            const name = `${text.split('\n')[0].trim() || e.title || e.getAttribute('aria-label')} [${(title || '').split('\n')[0]}]`;
            if (
              e.closest('#nav') ||
              used_.includes(name) ||
              e.disabled ||
              !e.offsetParent ||
              new RegExp(skip).test(text.trim())
            )
              continue;
            waiting.push([name, e]);
          }
          const pick = waiting.find(([name]) => !seen_.includes(name)) || waiting[0];
          if (!pick) return null;
          pick[1].setAttribute('data-press', '');
          return [pick[0], waiting.map(w => w[0])];
        },
        [[...used], [...seen], SKIP.source],
      );
    try {
      await open();
      const used = new Set();
      const seen = new Set();
      let again = 0;
      const files = new Set();
      let left = [];
      while (used.size < MOST) {
        await page.waitForTimeout(60);
        const found = await next(used, seen);
        for (const f of await page.$$eval('a[download]', L => L.map(a => a.href))) files.add(f);
        left = found ? found[1] : [];
        if (!found) {
          const box = await page.$('dialog[open]');
          if (!box) break;
          await page.evaluate(() => document.querySelector('dialog[open]').close());
          continue;
        }
        const [name, waiting] = found;
        for (const w of waiting) seen.add(w);
        used.add(name);
        where = `${p}: ${name}`;
        const pressed = await page.evaluate(() => {
          const e = document.querySelector('[data-press]');
          if (e?.tagName === 'SELECT') {
            e.selectedIndex = (e.selectedIndex + 1) % e.length;
            e.dispatchEvent(new Event('change', { bubbles: true }));
          } else e?.click();
          return !!e;
        });
        if (pressed) presses++;
        else if (again++ < 20) used.delete(name); // the page was drawn anew in between: look for it again
        await settle();
        const bad = await page.evaluate(() =>
          [...document.querySelectorAll('main .msg.bad, dialog .msg.bad, #toast div')].map(
            m => m.innerText.split('\n')[0],
          ),
        );
        for (const b of bad)
          if (!/held back/.test(b) && !FAIR.test(b) && !(p.startsWith('new?') && REFUSED.test(b)))
            problems.add(`${where}: says "${b}"`);
        await page.evaluate(() => document.getElementById('toast')?.replaceChildren());
        /* the parts of a run have addresses that begin like its own */
        const here = await page.evaluate(() => location.hash.slice(2));
        if (here !== p && !(p.startsWith('run/') && here.startsWith(p + '/'))) await open();
      }
      if (left.length && used.size >= MOST) problems.add(`${p}: ${left.length} controls were not pressed`);
      /* every file that the page offers can be had; a backup of everything is tested elsewhere */
      for (const f of files) {
        where = f;
        const status = /\/api\/backup/.test(f)
          ? 200
          : await page.evaluate(async u => {
              const r = await fetch(u);
              await r.body?.cancel();
              return r.status;
            }, f);
        downloads++;
        if (status !== 200) problems.add(`${p}: ${f} answers ${status}`);
      }
    } catch (e) {
      problems.add(`${where}: ${e.message.split('\n')[0]}`);
    }
    await context.close();
  };
  const waiting = [...all];
  const worker = async () => {
    while (waiting.length) await visit(waiting.shift());
  };
  await Promise.all(Array.from({ length: +(process.env.PRESS_WORKERS || 2) }, worker));
  await browser.close();
  console.log(`${presses} presses and ${downloads} downloads on ${all.length} pages`);
  if (problems.size) {
    console.log([...problems].join('\n'));
    process.exit(1);
  }
})();
