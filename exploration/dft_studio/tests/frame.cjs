// The menu, the page of all runs, and the column next to an open run: its parts, other runs, and the runs to tick for a comparison.
//   node frame.cjs http://127.0.0.1:8765
const assert = require('node:assert');
const fs = require('node:fs');
const { chromium } = require('playwright');
const expose = require('./expose.cjs');

(async () => {
  const base = process.argv[2];
  const browser = await chromium.launch({
    args: ['--use-gl=swiftshader', '--enable-webgl', '--ignore-gpu-blocklist'],
  });
  const page = await browser.newPage({ viewport: { width: 1440, height: 900 } });
  const errors = [];
  page.setDefaultTimeout(15000);
  page.on('pageerror', e => errors.push(e.message));
  const title = text => page.waitForFunction(x => document.querySelector('main h1')?.innerText === x, text);
  const open = () => page.locator('#list [aria-current="page"]');
  const go = hash => page.goto(`${base}/#/${hash}`);
  const hash = () => page.evaluate(() => location.hash);

  /* all runs in one table; the filter and the search leave what fits */
  await go('runs');
  await title('Runs');
  await page.click('.chip:has-text("Examples")');
  const listed = () => page.locator('.runtable a.runrow:not(.all) .what b').allTextContents(); // also inside a closed set
  const every = await listed();
  assert(every.length > 20, `${every.length} examples`);
  await page.fill('main input[type=search]', 'superconduct');
  const found = await listed();
  assert(found.length > 0 && found.length < 8, found.join());
  await page.fill('main input[type=search]', '');
  assert.deepEqual(await listed(), every);
  assert.equal(
    await page.locator('.runset[open]').count(),
    0,
    'the search unfolded a set, which stays open after it',
  );
  await page.selectOption('main select[aria-label="Order"]', 'material');
  assert.equal((await listed()).length, every.length);
  await page.selectOption('main select[aria-label="Order"]', 'time');

  /* a run shows its answer first; the column next to it lists what else it has */
  await page.click('.runset summary:has-text("Silicon: characterise everything")');
  await page.click('.runset[open] .runrow:has(b:text-is("Band structure"))');
  await title('Silicon: band structure');
  assert.equal(await hash(), '#/run/example-Si-bands');
  const heads = () => page.locator('#list .entries h3').allInnerTexts();
  assert.deepEqual(await heads(), ['Results', 'About this run', 'The same set']);
  assert.match(await open().innerText(), /0\.578 eV/);

  /* the parts have addresses, and only one is in sight */
  await page.click('#list .entry:has-text("Checks")');
  assert.equal(await hash(), '#/run/example-Si-bands/checks');
  await page.waitForSelector('.trust b');
  assert.equal(await page.locator('main .chart:visible').count(), 0);
  await page.reload();
  await page.waitForSelector('.trust b');
  await page.click('#list .entry:has-text("Settings")');
  await page.waitForSelector('main dt:text-is("Functional")');
  assert.equal(await page.locator('.trust').count(), 0);
  await page.click('main .onward button');
  assert.match(await open().innerText(), /^Files/);

  /* the arrow keys go from entry to entry, also to another run of the set */
  await page.locator('#list .entry:has-text("Elastic constants")').focus();
  await page.keyboard.press('ArrowUp');
  await page.keyboard.press('Enter');
  await page.waitForFunction(() => document.querySelector('main h1')?.innerText === 'Silicon: phonons');
  await page.click('#list .entry:has-text("Property sheet")');
  await title('Silicon: characterise everything');

  /* runs are ticked to be compared; the address follows, and those like the first one come first */
  await go('run/example-Si-bands');
  await title('Silicon: band structure');
  await page.click('button:text-is("Compare")');
  await title('Compare runs');
  assert.equal(await page.locator('#list input:checked').count(), 1);
  assert.deepStrictEqual((await heads()).slice(0, 2), ['Band structure of Si', 'Other runs of Si']);
  await page.locator('#list label:has-text("quasiparticle energies")').first().click();
  await title('Compare runs of Si');
  assert.equal(await hash(), '#/compare/example-Si-bands/example-Si-gw');
  await page.waitForSelector('.gapbar');
  const [short, long] = await page.locator('.gapbar i').evaluateAll(L => L.map(e => e.offsetWidth));
  assert(Math.abs(short / long - 0.5776 / 1.1019) < 0.02, `the bars are ${short} and ${long} wide`);
  const line = await page.locator('.gapbar em').first();
  const at = await line.evaluate(e => e.offsetLeft);
  assert(Math.abs(at / long - 1.17 / 1.1019) < 0.02, `the measured gap is at ${at}`);
  assert.equal(await page.innerText('.seg [aria-pressed="true"]'), 'All bands');
  await page.click('button:text-is("Around the gap")');
  assert.equal(await page.innerText('.seg [aria-pressed="true"]'), 'Around the gap');
  await page.locator('#list label:has-text("quasiparticle energies")').first().click();
  await title('Compare runs');
  await page.click('#list a:text-is("Done")');
  await title('Silicon: band structure');

  /* materials: the data sheet with every method and the measured value */
  await go('material/cur-Si-diamond');
  await page.waitForSelector('.sheet_');
  const row = name => page.locator('.sheet_ tr', { has: page.locator(`td:first-child:text-is("${name}")`) });
  assert.match(await row('Band gap').innerText(), /1\.102 eV\s+GW on PBE\s*GPAW\s+1\.17 eV, indirect/);
  const lines = () => page.locator('.sheet_ tbody tr:visible').count();
  const few = await lines();
  await row('Smallest direct gap').locator('button').click();
  assert((await lines()) > few);
  assert.equal(await row('Bulk modulus').count(), 0); // a long sheet opens group by group
  await page.click('.sheets_ summary:has-text("Stiffness")');
  assert.match(await row('Bulk modulus').innerText(), /94\.01 GPa\s+PBEsol/);
  await page.waitForSelector('.of_ svg');
  await go('material/cur-GaAs-zincblende');
  await title('GaAs');
  await page.waitForSelector('main button:text-is("Calculate")');
  await page.waitForSelector('main .btn:text-is("Band structure")'); // no run yet: what to ask first

  /* a changed crystal is another one: its data sheet disappears until the change is undone */
  await go('material/cur-Si-diamond');
  await page.waitForSelector('.sheet_');
  await page.click('summary:has-text("Change the structure")');
  await page.locator('main button:text-is("Apply")').first().click();
  await page.waitForFunction(() => /You changed the crystal/.test(document.querySelector('main').innerText));
  assert(await page.locator('.sheet_').first().isHidden());
  await page.click('main button:text-is("Undo")');
  await page.waitForSelector('.sheet_');

  /* the guide searches its articles */
  await go('guide');
  await title('Your first calculation');
  await page.fill('#list input[type=search]', 'spin-orbit magnets');
  const articles = await page.locator('#list .entry').allInnerTexts();
  assert(articles.length > 0 && articles.length < 15, articles.join());
  await page.locator('#list .entry').first().click();
  await title(articles[0]);

  /* a map can be saved as numbers and as a picture */
  await go('run/example-BN-sliding');
  await page.waitForSelector('.chart.map canvas');
  const saved = async name => {
    await page.hover('.chart.map');
    const file = page.waitForEvent('download');
    await page.click(`.chart.map .tools button:text-is("${name}")`);
    return fs.readFileSync(await (await file).path());
  };
  const [names, ...rows] = (await saved('CSV')).toString().split('\n');
  assert.equal(names.split(',').length, 3, names);
  const places = k => new Set(rows.map(r => r.split(',')[k])).size;
  assert.equal(rows.length, places(0) * places(1));
  assert(rows.every(r => r.split(',').every(v => v !== '' && isFinite(v))));
  const picture = await saved('PNG');
  assert.equal(picture.toString('latin1', 1, 4), 'PNG');
  assert(picture.readUInt32BE(16) > 1000, 'three times as fine as on the screen');

  /* a narrow window: no column. The parts of a run stand above it, and the way back is on the page */
  await page.setViewportSize({ width: 1000, height: 800 });
  await go('run/example-Si-bands');
  await title('Silicon: band structure');
  assert(await page.locator('#list').isHidden());
  await page.click('.parts button:has-text("Checks")');
  await page.waitForSelector('.trust b');
  assert.equal(await hash(), '#/run/example-Si-bands/checks');
  await page.click('.crumb a:text-is("Runs")');
  await title('Runs');
  await page.setViewportSize({ width: 1440, height: 900 });

  /* a phone: the menu unfolds below the header, which stays where it is, and closes on the next page */
  await page.setViewportSize({ width: 390, height: 844 });
  await go('home');
  const link = page.locator('#nav a.nl:text-is("Guide")');
  assert(await link.isHidden());
  const top = async () => (await page.locator('#nav .brand').boundingBox()).y;
  const before = await top();
  await page.click('#menu');
  assert(await link.isVisible());
  assert.equal(await top(), before);
  await expose(page);
  await page.evaluate(() => nav('home', document.getElementById('nav').classList.contains('unfolded')));
  assert(await link.isVisible(), 'the number of running calculations changed: no reason to close the menu');
  await link.click();
  await page.waitForSelector('#list .entry');
  assert(await link.isHidden());

  assert.deepStrictEqual(errors, []);
  await browser.close();
})().catch(e => {
  console.error(e.message);
  process.exit(1);
});
