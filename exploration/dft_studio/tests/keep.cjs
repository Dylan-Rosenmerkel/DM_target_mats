// Work is kept: a result of the Rate Lab comes back after closing the page, and a backup brings back what was deleted.
//   node keep.cjs http://127.0.0.1:8765
const assert = require('node:assert');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const { chromium } = require('playwright');

(async () => {
  const base = process.argv[2];
  const folder = fs.mkdtempSync(path.join(os.tmpdir(), 'keep-'));
  const browser = await chromium.launch();
  const errors = [];
  /* a new context remembers nothing: like a browser that was closed and opened again */
  const open = async hash => {
    const context = await browser.newContext({
      viewport: { width: 1360, height: 900 },
      acceptDownloads: true,
    });
    const page = await context.newPage();
    page.on('pageerror', e => errors.push(e.message));
    await page.goto(`${base}/#/${hash}`);
    return page;
  };
  const mass = page => page.locator('label:has-text("Dark-matter mass") input');
  const earlier = async page => {
    await page.click('summary:has-text("Earlier results")');
    const list = page.locator('details:has(summary:has-text("Earlier results")) button:text-is("Open")');
    await list.first().waitFor(); // the list is written when it is opened
    return list;
  };

  let page = await open('rates');
  await page.waitForSelector('text=Events per kg and year');
  await mass(page).fill('25 MeV');
  await mass(page).press('Enter');
  await page.waitForSelector('text=mass 25 MeV');
  await page.route('**/api/keep_rate', async x => {
    await new Promise(done => setTimeout(done, 1500));
    await x.continue();
  });
  await page.click('a:has-text("Settings")'); // leaving the page keeps what it showed, and the next page waits for that
  await page.waitForFunction(() => document.querySelector('h1')?.innerText === 'Settings');
  await page.waitForSelector('text=1 result of the Rate Lab');
  await page.context().close();

  page = await open('rates');
  await page.waitForSelector('text=mass 25 MeV'); // it opens as it was left
  assert.equal(await (await earlier(page)).count(), 1);
  await page.context().close();

  page = await open('settings');
  const download = page.waitForEvent('download');
  await page.click('a:text-is("Back up everything")');
  const file = await (await download).path();
  const backup = path.join(folder, 'backup.zip');
  fs.copyFileSync(file, backup);
  await page.context().close();

  page = await open('rates');
  await page.waitForSelector('text=mass 25 MeV');
  await earlier(page);
  await page.click('button[aria-label^="Remove Dark photon"]');
  await page.waitForSelector('text=Every result that stays on the screen');
  await page.goto(`${base}/#/settings`);
  const bring = page.locator('label:has-text("Bring back a backup") input');
  await bring.setInputFiles(backup);
  await page.waitForSelector('text=Added: 1 result of the Rate Lab.');
  await bring.setInputFiles(backup);
  await page.waitForSelector('text=Everything in this backup is already here.');
  fs.writeFileSync(path.join(folder, 'other.zip'), 'something else');
  await bring.setInputFiles(path.join(folder, 'other.zip'));
  await page.waitForSelector('text=This file is not a backup of DFT Studio.');

  assert.deepEqual(errors, []);
  await browser.close();
  fs.rmSync(folder, { recursive: true });
})().catch(e => {
  console.error(e);
  process.exit(1);
});
