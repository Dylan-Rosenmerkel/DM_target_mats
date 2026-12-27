// The way of somebody who opens Studio for the first time: a material by its name, a question, the settings, Start; help on every page; and what a
// failed run offers. In a wide window and in a narrow one.
//   node newcomer.cjs http://127.0.0.1:8765
const assert = require('node:assert');
const fs = require('node:fs');
const path = require('node:path');
const { chromium } = require('playwright');
const expose = require('./expose.cjs');
const JS = path.join(__dirname, '..', 'studio', 'static', 'js');

(async () => {
  const base = process.argv[2];
  const browser = await chromium.launch({
    args: ['--use-gl=swiftshader', '--enable-webgl', '--ignore-gpu-blocklist'],
  });
  const errors = [];

  const walk = async (width, height) => {
    const page = await browser.newPage({ viewport: { width, height } });
    page.setDefaultTimeout(15000);
    page.on('pageerror', e => errors.push(`${width}: ${e.message}`));
    const title = text =>
      page.waitForFunction(x => document.querySelector('main h1')?.innerText.trim() === x, text);
    const go = hash => page.goto(`${base}/#/${hash}`);
    const step = () => page.locator('.steps [aria-current="step"]').getAttribute('data-step');
    /* the main pages are one press away in every window */
    const entry = name =>
      page.locator(`#nav :is(.nl, .quick a):visible`, { hasText: new RegExp(`^${name}`) }).first();
    await go('home');
    await page.waitForSelector('main h1');
    await expose(page);
    for (const name of ['Start', 'New', 'Runs', 'Materials', 'Gallery', 'Tools'])
      assert(await entry(name).isVisible(), `${name} is not in sight at ${width}`);

    await entry('New').click();
    await title('Choose a material');
    assert.equal(await step(), 'material');
    const search = page.locator('main input[role=combobox]');
    /* nothing by this name: it says so, and offers the ways to bring a material */
    await search.fill('unobtainium');
    await page.waitForSelector('.find li:has-text("nothing by this name")');
    for (const [name, formula] of [
      ['gallium arsenide', 'GaAs'],
      ['aluminum', 'Al'],
      ['table salt', 'NaCl'],
      ['silicon', 'Si'],
    ]) {
      await search.fill(name);
      await page.waitForFunction(
        f => document.querySelector('.find li[role=option] b')?.innerText === f,
        formula,
      );
    }
    await search.press('Enter');
    await title('What do you want to know about Si?');
    assert.equal(await step(), 'question');
    await page.fill('main input[type=search]', 'zzz');
    await page.waitForSelector('.asks:has-text("No question matches")');
    await page.fill('main input[type=search]', '');
    await page.click('.asks .pick:has-text("Band structure")');

    /* settings: nothing has to be filled in, and Start is in sight without scrolling, also after scrolling */
    await title('Band structure of Si');
    assert.equal(await step(), 'settings');
    await page.waitForSelector('.startbar .cost:has-text("Takes about")');
    const inSight = async () => {
      const b = await page.locator('.startbar button.big').boundingBox();
      assert(b.y >= 0 && b.y + b.height <= height, `Start is at ${b.y} in a window ${height} high`);
    };
    await inSight();
    await page.click('.choice > summary:has-text("Method")');
    await page.evaluate(() => window.scrollTo(0, document.body.scrollHeight));
    await inSight();

    /* back to another material: the question stays; back to another question: the material stays */
    await page.click('.steps a:has-text("Material")');
    await page.locator('main .mat', { hasText: /^GaAs/ }).click();
    await title('Band structure of GaAs');
    await page.click('.steps a:has-text("Question")');
    await page.click('.asks .pick:has-text("Ground state")');
    await title('Ground state of GaAs');
    /* the test of the grid is a question of its own */
    await page.click('.choice > summary:has-text("Grid")');
    await page.click('button:text-is("Test which grid is enough")');
    await title('Convergence test for GaAs');
    assert.match(await page.innerText('.steps li:nth-child(2)'), /Convergence/);

    /* what was built can be changed: the way back leads to the builder, as it was left */
    await go('interfaces?dot=cur-Si-diamond');
    await page.waitForFunction(() => S.mem.dot && document.querySelector('main button.primary:enabled'));
    await page.locator('main input[type=range]').first().fill('15');
    await page.waitForFunction(() => S.mem.dot.width === 15);
    await page.waitForTimeout(700); // the builder waits a moment before it cuts the new dot
    await page.click('main button.primary:enabled');
    await page.waitForSelector('.steps .shut:has-text("Quantum dot")');
    await page.click('.steps a:has-text("Material")');
    await page.waitForSelector('main button.primary');
    assert.equal(await page.evaluate(() => S.mem.dot.width), 15);
    assert.match(await page.evaluate(() => location.hash), /interfaces\?dot=cur-Si-diamond/);

    /* a run that failed: the reason first, and a button that does what helps */
    await page.route('**/api/job?id=example-Si-bands', async route => {
      const d = await (await route.fetch()).json();
      d.state.status = 'failed';
      d.state.error = {
        title: 'The self-consistent cycle did not settle',
        text: 'The density kept changing.',
        fix: 'Let it move in smaller steps.',
        do: [
          { label: 'Repeat with smaller steps', params: { careful: true } },
          { label: 'Look at the structure', to: 'structure' },
        ],
        raw: 'convergence NOT achieved',
      };
      await route.fulfill({ json: d });
    });
    await go('run/example-Si-bands');
    await page.waitForSelector('.msg.bad:has-text("did not settle")');
    assert.equal(await page.locator('main .verdict').count(), 0);
    await page.click('main button:text-is("Repeat with smaller steps")');
    await title('Band structure of Si');
    assert.match(await page.innerText('.remarks'), /The settings of the run .*, but with smaller steps/);
    await page.waitForSelector('.startbar .cost:has-text("Takes about")');
    assert.equal(await page.evaluate(() => S.mem.draft.request().params.careful), true);
    await page.close();
  };

  /* every page explains itself, with words that stand on it: a button named in the help exists somewhere in the program */
  const help = async () => {
    const page = await browser.newPage({ viewport: { width: 1360, height: 900 } });
    page.setDefaultTimeout(15000);
    page.on('pageerror', e => errors.push(`help: ${e.message}`));
    await page.goto(`${base}/#/guide/dft`);
    await page.waitForSelector('main h1');
    await expose(page);
    const [pages, said, asks] = await page.evaluate(() => [
      Object.keys(S.pages).filter(k => !HELP[k] && !['new', 'run'].includes(k)),
      JSON.stringify([
        HELP,
        STEP_HELP,
        ['failed', 'running', 'done'].map(s => {
          S.jobs = [{ id: 'x', status: s, goal: 'bands' }];
          return helpOf({ name: 'run', args: ['x'] });
        }),
      ]),
      S.boot.goals.map(g => g.name),
    ]);
    assert.deepEqual(pages, [], 'pages without help');
    const text = fs
      .readdirSync(JS)
      .filter(f => f !== 'help.js')
      .map(f => fs.readFileSync(path.join(JS, f), 'utf8'))
      .join('\n');
    const named = [...said.matchAll(/\\"([A-Z][^"\\]+)\\"/g)].map(m => m[1].replace(/[.,]$/, ''));
    assert(named.length > 12, `only ${named.length} names found in the help`);
    for (const x of new Set(named)) assert(text.includes(x) || asks.includes(x), `help names "${x}"`);
    await page.click('button.aid_');
    await page.waitForSelector('dialog h2:text-is("Guide")');
    await page.keyboard.press('Escape');
    await page.keyboard.press('?');
    await page.waitForSelector('dialog .aid li');
    await page.click('dialog .aid a:text-is("Words explained")');
    await page.waitForFunction(() => location.hash === '#/guide/words' && !document.querySelector('dialog'));
    await page.close();
  };

  await Promise.all([walk(1360, 860), walk(420, 800), help()]);
  assert.deepStrictEqual(errors, []);
  await browser.close();
})().catch(e => {
  console.error(e.message);
  process.exit(1);
});
