// Opens result files through the page, as a user would, and checks where that leads.
//   node open.cjs http://127.0.0.1:8765 WRONG_FILE SCF_OUTPUT BANDS_OUTPUT
const { chromium } = require('playwright');

(async () => {
  const [base, wrong, ...files] = process.argv.slice(2);
  const browser = await chromium.launch({ args: ['--use-gl=swiftshader', '--enable-webgl'] });
  const page = await browser.newPage();
  const problems = [];
  page.on('pageerror', e => problems.push(e.message));
  const expect = (ok, what) => ok || problems.push(what);
  const input = 'dialog input[type=file]:not([webkitdirectory])';
  const text = s => page.locator(s).innerText();

  await page.goto(`${base}/#/runs`);
  await page.click('main button:has-text("Open results")');
  await page.click('dialog button:text-is("Open")');
  await page.waitForSelector('dialog .msg.bad');
  expect(/Choose files first/.test(await text('dialog .msg.bad')), 'no hint when nothing was chosen');

  await page.setInputFiles(input, wrong);
  await page.click('dialog button:text-is("Open")');
  await page.waitForFunction(() => /no results/.test(document.querySelector('dialog').innerText));
  await page.click('dialog button:has-text("Leave out")');

  await page.setInputFiles(input, files);
  await page.fill('dialog input[placeholder^="Taken from"]', 'An older run');
  await page.click('dialog button:text-is("Open")');
  await page.waitForFunction(() => location.hash.startsWith('#/run/'), null, { timeout: 30000 });
  await page.waitForSelector('main svg');
  const run = await text('main');
  expect(run.includes('An older run'), 'the name is missing');
  expect(/Band gap\s+0\.0881/.test(run), 'the gap is missing');
  expect((await page.locator('button:text-is("Start again")').count()) === 0, 'offers to start it');

  await page.click('button:has-text("Repeat with changes")');
  await page.waitForFunction(() => location.hash.startsWith('#/new'));
  await page.waitForFunction(() => /Memory/.test(document.querySelector('main').innerText));
  expect(/SrSn2As2/.test((await text('main')).replace(/\n/g, '')), 'the material was not taken over');

  await browser.close();
  console.log(JSON.stringify(problems));
  process.exit(problems.length ? 1 : 0);
})();
