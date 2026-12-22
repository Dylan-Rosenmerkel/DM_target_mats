// Opens every page of a running Studio in Chromium and reports script errors, error boxes and sideways scrolling.
//   node pages.cjs http://127.0.0.1:8765
//   node pages.cjs ADDRESS_OF_A_PREVIEW http://127.0.0.1:8765     (a preview has no server that could list its pages)
const { chromium } = require('playwright');

const PAGES = [
  'home',
  'materials',
  'material/cur-Si-diamond',
  'material/por-irmof-1',
  'material/mol-naphthalene',
  'new',
  'runs',
  'sheet/example-silicon',
  'interfaces',
  'interfaces?one=cur-Si-diamond',
  'defects',
  'rates',
  'toolbox',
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
    ...boot.goals.map(g => 'new?goal=' + g.id),
  ];
  const problems = [];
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
            const t = document.querySelector('main').innerText;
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
