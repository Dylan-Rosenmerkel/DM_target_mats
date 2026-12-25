// Opens every page of a running Studio in Chromium, and every drop-down on it. Reports script errors, error boxes, empty
// drop-downs, curves that are not drawn, sideways scrolling, and pages that say too much before anything is opened.
//   node pages.cjs http://127.0.0.1:8765
//   node pages.cjs ADDRESS_OF_A_PREVIEW http://127.0.0.1:8765     (a preview has no server that could list its pages)
const { chromium } = require('playwright');

const PAGES = [
  'home',
  'materials',
  'material/cur-Si-diamond',
  'material/por-irmof-1',
  'material/mol-naphthalene',
  'material/cur-MnF2-rutile',
  'material/cur-C-graphite',
  'new',
  'runs',
  'sheet/example-silicon',
  'compare/example-Si-bands/example-Si-wannier',
  'compare/example-Si-phonons/example-BN-dfpt',
  'report/example-MnF2-magnetic',
  'report/sheet/example-silicon',
  'interfaces',
  'interfaces?one=cur-Si-diamond',
  'defects',
  'hops',
  'hops?m=mol-g2-nh3',
  'hops?m=cur-Si-diamond&kind=interstitial',
  'rates',
  'toolbox',
  'own',
  'own/functional',
  'own/model',
  'neutrons',
  'neutrons?run=example-MnF2-magnetic',
  'guide/neutrons',
  'synthesis',
  'synthesis?run=example-SrSn2As2-stability',
  'synthesis?run=example-BaSnO3-stability',
  'run/example-Al-heat',
  'guide/synthesis',
  'guide/heat',
  'own/calculation',
  'own/calculation?base=example-Si-motion',
  'own/calculation/new',
  'own/calculation/after',
  'own/calculation/own_studio_sliding_layers',
  'own/start/own_studio_crystal_at_temperature?base=example-Si-motion',
  'own/start/own_studio_gap_and_vibration',
  'own/hamiltonian',
  'own/hamiltonian?base=example-MoS2-berry',
  'own/hamiltonian/honeycomb',
  'own/hamiltonian/majorana_wire',
  'own/hamiltonian/new',
  'own/hamiltonian/field_and_strain?base=example-MoS2-berry',
  'guide',
  'methods',
  'speed',
  'settings',
];
const SIZES = { wide: { width: 1360, height: 900 }, phone: { width: 390, height: 844 } };

(async () => {
  const base = process.argv[2];
  const browser = await chromium.launch({
    args: ['--use-gl=swiftshader', '--enable-webgl', '--ignore-gpu-blocklist'],
  });
  const boot = await (await fetch((process.argv[3] || base) + '/api/boot')).json();
  const pages = [
    ...PAGES,
    ...boot.examples.map(j => 'run/' + j.id),
    ...boot.goals.map(g => 'new?m=cur-Si-diamond&goal=' + g.id),
  ];
  const problems = [];
  /* opens the drop-downs, then those inside them; each must hold something in the end */
  const LISTS = /^(guide(\/.*)?|materials|runs|report\/.*)$/; // as long as what they list, or a text to read
  const FIRST_LOOK = 1500; // characters
  const unfold = async (page, where) => {
    for (let depth = 0; depth < 4; depth++) {
      const opened = await page.evaluate(() => {
        const closed = [...document.querySelectorAll('main details:not([open])')].filter(e => e.offsetParent);
        for (const e of closed) e.open = true;
        return closed.length;
      });
      if (!opened) break;
      await page.waitForTimeout(150);
      await page
        .waitForFunction(() => !document.querySelector('main .wait'), null, { timeout: 60000 })
        .catch(() => problems.push(`${where}: a drop-down is still working after a minute`));
    }
    const bad = await page.evaluate(() =>
      [...document.querySelectorAll('main details[open]')]
        .filter(e => e.offsetParent)
        .map(e => [e.querySelector('summary').innerText.split('\n')[0], e.lastElementChild])
        .filter(([, body]) => !body.innerText.trim() || body.querySelector(':scope > .msg.bad'))
        .map(([name, body]) => `"${name}" ${body.innerText || 'is empty'}`),
    );
    for (const b of bad) problems.push(`${where}: ${b}`);
    if (await page.evaluate(() => document.documentElement.scrollWidth > innerWidth))
      problems.push(`${where}: wider than the window with everything open`);
    /* a curve without one valid point has an empty path: its legend would name something that is not there */
    const empty = await page.evaluate(
      () => document.querySelectorAll('main svg path[d=""], main svg path[d*="NaN"]').length,
    );
    if (empty) problems.push(`${where}: ${empty} curves without a single point`);
  };
  const visit = async (size, list) => {
    const context = await browser.newContext({ viewport: SIZES[size] });
    const page = await context.newPage();
    let where = '';
    page.on('pageerror', e => problems.push(`${where}: ${e.message}`));
    page.on('console', m => {
      if (m.type() === 'error') problems.push(`${where}: ${m.text().split('\n')[0]}`);
    });
    for (const p of list) {
      where = `${p} (${size})`;
      await page.goto(`${base}/#/${p}`);
      try {
        await page.waitForFunction(
          () => {
            const page = document.querySelector('main');
            const t = (page.offsetParent ? page : document.querySelector('#list')).innerText; // in a small window the list is a page
            return t.length > 30 && !/^Loading/.test(t);
          },
          null,
          { timeout: 30000 },
        );
      } catch {
        problems.push(`${where}: did not load`);
        continue;
      }
      await page.waitForTimeout(400);
      const [text, wide] = await page.evaluate(() => [
        document.querySelector('main').innerText.slice(0, 300),
        document.documentElement.scrollWidth > innerWidth,
      ]);
      if (/That did not work/.test(text)) problems.push(`${where}: ${text.split('\n')[0]}`);
      if (wide) problems.push(`${where}: wider than the window`);
      const said = await page.evaluate(() => {
        const options = [...document.querySelectorAll('main option')].reduce(
          (n, o) => n + o.innerText.length,
          0,
        );
        return document.querySelector('main').innerText.length - options;
      });
      if (said > FIRST_LOOK && !LISTS.test(p)) problems.push(`${where}: ${said} characters at first sight`);
      if (size === 'wide' || !/^(run|new\?)/.test(p)) await unfold(page, where);
      if (size === 'wide' && p.startsWith('run/'))
        for (const tab of (await page.locator('main [role=tab]').all()).slice(1)) {
          await tab.click();
          await unfold(page, `${where}, ${(await tab.innerText()).split('\n')[0]}`);
        }
    }
    await context.close();
  };
  /* two windows of each size share the pages */
  await Promise.all(
    Object.keys(SIZES).flatMap(size =>
      [0, 1].map(n =>
        visit(
          size,
          pages.filter((_, i) => i % 2 === n),
        ),
      ),
    ),
  );
  await browser.close();
  console.log(JSON.stringify({ pages: pages.length, problems }, null, 1));
  process.exit(problems.length ? 1 : 0);
})();
