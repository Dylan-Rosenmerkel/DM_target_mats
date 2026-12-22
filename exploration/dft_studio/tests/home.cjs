// The first page as a visitor uses it: search, choose, ask; then the element filter of the library.
//   node home.cjs http://127.0.0.1:8765
const assert = require('node:assert');
const { chromium } = require('playwright');

(async () => {
  const base = process.argv[2];
  const browser = await chromium.launch({
    args: ['--use-gl=swiftshader', '--enable-webgl', '--ignore-gpu-blocklist'],
  });
  const page = await browser.newPage({ viewport: { width: 1360, height: 900 } });
  const errors = [];
  page.on('pageerror', e => errors.push(e.message));

  await page.goto(base);
  await page.fill('input[role=combobox]', 'mos2');
  await page.waitForSelector('.find li');
  await page.keyboard.press('Enter');
  await page.waitForFunction(() => /^MoS/.test(document.querySelector('.plate .cap b').innerText));
  await page.click('.ask:has-text("Band structure")');
  await page.waitForFunction(() => location.hash.startsWith('#/new'));
  await page.waitForSelector('.ask[aria-pressed=true]');
  assert.match(await page.innerText('.ask[aria-pressed=true]'), /Band structure/);
  assert.match(await page.innerText('.step'), /MoS2/);

  await page.goto(base + '/#/materials');
  await page.click('button[aria-controls=elements]');
  await page.click('.ptable button:text-is("Sr")');
  await page.click('.ptable button:text-is("Sn")');
  const names = await page.$$eval('.mat b', L => L.map(e => e.innerText.replace(/\s/g, '')));
  assert(names.length && names.every(n => /Sr/.test(n) && /Sn/.test(n)), names.join());
  assert(await page.isDisabled('.ptable button:text-is("Ga")'));

  /* crystal pictures are painted: not all pixels have the same colour */
  await page.waitForFunction(() => {
    const c = document.querySelector('.mat canvas');
    const d = c.getContext('2d').getImageData(0, 0, c.width, c.height).data;
    const seen = new Set();
    for (let i = 0; i < d.length; i += 4) seen.add(d[i] + ',' + d[i + 1] + ',' + d[i + 2]);
    return seen.size > 50;
  });
  assert.deepStrictEqual(errors, []);
  await browser.close();
})().catch(e => {
  console.error(e.message);
  process.exit(1);
});
