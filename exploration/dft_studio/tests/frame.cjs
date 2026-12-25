// The menu, the list and the page: the list keeps its place, says which entry is open, chooses runs to compare, and becomes a page of its
// own in a narrow window.
//   node frame.cjs http://127.0.0.1:8765
const assert = require('node:assert');
const fs = require('node:fs');
const { chromium } = require('playwright');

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

  /* runs: the newest one stands next to the list, and the arrow keys lead to the next */
  await go('runs');
  await page.waitForSelector('main h1');
  assert.equal(await open().count(), 1);
  await go('run/example-Si-bands');
  await title('Silicon: band structure');
  await open().filter({ hasText: 'gap 0.578 eV' }).waitFor(); // its number may come a moment after the page
  await page.evaluate(() => (document.querySelector('#list .entries').mark = 'the same list'));
  await page.locator('#list .entry:has-text("Elastic constants")').click();
  await title('Silicon: elastic constants');
  assert.match(await open().innerText(), /bulk modulus 94 GPa/);
  await page.keyboard.press('ArrowUp');
  await page.keyboard.press('Enter');
  await title('Silicon: phonons');
  assert.equal(await page.evaluate(() => document.querySelector('#list .entries').mark), 'the same list');
  const [inside, below] = await page.evaluate(() => {
    const e = document.querySelector('#list [aria-current="page"]').getBoundingClientRect();
    const box = document.querySelector('#list .entries').getBoundingClientRect();
    return [e.top >= box.top - 1, e.bottom <= box.bottom + 1];
  });
  assert(inside && below, 'the open entry is out of sight');

  /* the parts of a run have addresses */
  await page.click('[role=tab]:has-text("Checks")');
  assert.equal(await hash(), '#/run/example-Si-phonons/checks');
  await page.waitForSelector('.trust b');
  await page.reload();
  await page.waitForSelector('.trust b');
  await page.click('[role=tab]:has-text("Settings and files")');
  await page.waitForSelector('main dt:text-is("Functional")');
  await page.click('[role=tab]:has-text("Results")');
  assert.equal(await hash(), '#/run/example-Si-phonons');

  /* search, and the property sheet of a set */
  await page.fill('#list input[type=search]', 'superconduct');
  const found = await page.locator('#list .entry b').allInnerTexts();
  assert(found.length > 0 && found.length < 8, found.join());
  await page.fill('#list input[type=search]', '');
  await page.click('#list .entry.sheet');
  await title('Silicon: characterise everything');
  assert.match(await open().innerText(), /Property sheet/);

  /* runs are ticked to be compared; the address follows, and those like the first one come first */
  await go('run/example-Si-bands');
  await title('Silicon: band structure');
  await page.click('button:text-is("Compare")');
  await title('Compare runs');
  assert.equal(await page.locator('#list input:checked').count(), 1);
  const heads = await page.locator('#list .entries h3').allInnerTexts();
  assert.deepStrictEqual(heads.slice(0, 2), ['Band structure of Si', 'Other runs of Si']);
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
  assert.match(await open().innerText(), /^Si\s+Diamond/);
  await page.fill('#list input[type=search]', 'gallium');
  await page.fill('#list input[type=search]', 'Ga As');
  await page.locator('#list .entry').first().click();
  await title('GaAs');
  await page.waitForSelector('main button:text-is("Calculate")');
  await page.waitForSelector('main .btn:text-is("Band structure")'); // no run yet: what to ask first
  await page.fill('#list input[type=search]', '');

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

  /* a narrow window: the list is the page of the runs, and the page of a run has no list */
  await page.setViewportSize({ width: 1000, height: 800 });
  await go('runs');
  await page.waitForSelector('#list .entry');
  assert(await page.locator('main').isHidden());
  assert.equal(await open().count(), 0);
  await page.click('#list .entry:has-text("Band structure")');
  await title('Silicon: band structure');
  assert(await page.locator('#list').isHidden());
  await page.click('.crumb a:text-is("Runs")');
  await page.waitForSelector('#list .entry');
  await page.setViewportSize({ width: 1440, height: 900 });
  await page.waitForSelector('main h1');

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
