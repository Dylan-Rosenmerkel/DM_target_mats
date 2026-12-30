// "Add your own" as a user goes through it: save an entry, find it in the list, delete it, take that back, delete it for good.
//   node own.cjs http://127.0.0.1:8765
const assert = require('node:assert');
const { chromium } = require('playwright');

(async () => {
  const base = process.argv[2];
  const browser = await chromium.launch();
  const page = await browser.newPage({ viewport: { width: 1360, height: 900 } });
  const errors = [];
  page.on('pageerror', e => errors.push(e.message));

  const named = name => page.locator(`.pick:has(b:text-is("${name}"))`);
  const button = text => page.click(`button:text-is("${text}")`);
  const cases = [
    ['functional', 'Trial functional', () => page.fill('label:has-text("Name") input', 'Trial functional')],
    ['model', 'Trial force', () => page.fill('label:has-text("Name") input', 'Trial force')],
    [
      'calculation',
      'Trial calculation',
      async () => {
        const area = page.locator('textarea[aria-label="The file"]');
        const text = await area.inputValue();
        const renamed = text.replace(/^"{3}.*$/m, '"""Trial calculation'); // its first line is its name
        assert.notEqual(renamed, text);
        await area.fill(renamed);
      },
      'calculation/new',
    ],
  ];
  for (const [kind, name, fill, where] of cases) {
    await page.goto(`${base}/#/own/${where || kind}`);
    await page.waitForSelector('button:text-is("Save")');
    await fill();
    await button('Save');
    await named(name).waitFor();
    await named(name).click();
    await button('Delete');
    const message = page.locator('#toast > *', { hasText: `${name} deleted` });
    await message.waitFor();
    await page.waitForFunction(() => document.querySelector('h1')?.innerText === 'Add your own');
    assert.equal(await named(name).count(), 0);
    await message.locator('button:text-is("Undo")').click();
    await named(name).waitFor();
    /* it came back whole: its page opens, and nothing is reported as broken */
    assert.equal(await page.locator('text=Files that cannot be used').count(), 0);
    await named(name).click();
    await page.waitForFunction(x => document.querySelector('h1')?.innerText === x, name);
    await button('Delete');
    await page.waitForFunction(() => document.querySelector('h1')?.innerText === 'Add your own');
    assert.equal(await named(name).count(), 0);
  }
  assert.deepEqual(errors, []);
  await browser.close();
})().catch(e => {
  console.error(e);
  process.exit(1);
});
