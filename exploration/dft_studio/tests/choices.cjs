// What was chosen on a page is what gets calculated: each step here once lost or changed a choice without saying so.
//   node choices.cjs http://127.0.0.1:8765
const assert = require('node:assert');
const { chromium } = require('playwright');
const expose = require('./expose.cjs');

(async () => {
  const base = process.argv[2];
  const browser = await chromium.launch();
  const page = await browser.newPage({ viewport: { width: 1280, height: 1000 } });
  const errors = [];
  page.on('pageerror', e => errors.push(e.message));
  const draft = f => page.evaluate(`(${f})(S.mem.draft)`);
  const open = async where => {
    await page.goto(`${base}/#/home`);
    await page.goto(`${base}/#/${where}`);
    await page.waitForSelector('.cost');
  };
  const button = text => page.click(`button:text-is("${text}")`);
  const settled = (f, a) => page.waitForFunction(f, a);

  /* 1. files edited by hand belong to the settings they were written for: with others they go, and the page says so */
  await open('new?m=cur-Si-diamond&goal=scf');
  await expose(page);
  await page.click('summary:has-text("Name, input files, size")');
  await button('See the input files');
  await page.fill('dialog textarea', 'EDITED');
  await button('Use these files');
  await settled(() => S.mem.draft.files);
  await page.locator('summary h2:text-is("Grid")').click();
  await page.fill('label:has-text("Plane-wave cutoff") input', '333');
  await settled(() => !S.mem.draft.files && S.mem.draft.params.ecut === 333);
  await page.waitForSelector('#toast > *');

  /* 2. "Coarser" gets coarser every time */
  let last = await draft(d => d.params.kpts[0]);
  for (let i = 0; i < 4; i++) {
    await button('Coarser');
    const next = await draft(d => d.params.kpts[0]);
    assert.ok(next < last, `${last} to ${next}`);
    last = next;
  }

  /* 3. another material keeps the question */
  await open('new?m=cur-Si-diamond&goal=bands');
  await page.click('.steps a:has-text("Material")');
  await page.fill('main input[role=combobox]', 'GaAs');
  await page.locator('main .find li').first().click();
  await settled(() => S.mem.structure.name === 'GaAs' && S.mem.draft.goal === 'bands');
  await page.waitForSelector('h1:has-text("Band structure of GaAs")');

  /* 4. a functional of one's own gives way when another one is chosen, and stays away */
  await page.goto(`${base}/#/home`);
  await page.evaluate(async () => {
    await chooseMaterial('cur-Si-diamond');
    const own = {
      id: 'own_mine',
      name: 'Mine',
      kind: 'hybrid',
      base: 'PBE0',
      fraction: 0.3,
      short: 'My own.',
    };
    const params = {
      functional: 'PBE',
      engine: 'gpaw',
      kpts: [4, 4, 4],
      ecut: 400,
      smearing: 0.05,
      conv: 1e-6,
    };
    S.mem.reuse = { goal: 'scf', params: { ...params, U: {}, options: {}, own } };
  });
  await page.goto(`${base}/#/new?goal=scf`);
  await page.waitForSelector('.cost');
  assert.equal(await page.evaluate(() => xcName(S.mem.draft.params)), 'Mine');
  await page.locator('summary h2:text-is("Method")').click();
  await page.locator('summary h2:text-is("Functional")').click();
  await page
    .locator('details.choice[open] details.choice[open] .picks button.pick[aria-pressed=false]')
    .first()
    .click();
  await settled(() => !S.mem.draft.params.own);
  const chosen = await draft(d => d.params.functional);
  await page.locator('.picks.three button.pick').first().click();
  await page.waitForSelector('.cost');
  assert.deepEqual(await draft(d => [d.params.functional, !!d.params.own]), [chosen, false]);

  /* 5. back to the suggestions: until they arrive the page can be used, and what is chosen then stays */
  await page.locator('summary h2:text-is("Grid")').click();
  await button('Coarser');
  let answer;
  await page.route('**/api/advise', r => (answer = () => r.continue()));
  await button('Back to the suggested grid');
  for (let i = 0; !answer && i < 100; i++) await page.waitForTimeout(50);
  await button('Coarser');
  const coarse = await draft(d => d.params.kpts);
  await answer();
  await page.unroute('**/api/advise');
  await settled(() => !('ecut' in S.mem.draft.touched) && S.mem.draft.advice.params.ecut);
  await page.waitForTimeout(300);
  assert.deepEqual(await draft(d => d.params.kpts), coarse);

  /* 6. every menu among the options takes every one of its values: a menu returns text, also for the number 5 */
  const menus = await page.evaluate(() => {
    const seen = [];
    for (const [goal_, list] of Object.entries(GOAL_OPTIONS))
      for (const [key, , , , kind, picks] of list.filter(x => x[4] === 'menu'))
        for (const [value, name] of picks) {
          const d = Object.assign(new Draft(S.mem.structure), { goal: goal_ });
          const calc = new CalcPage(h('div'), d);
          calc.optionLists = () => ({ common: list.filter(x => x[0] === key), rest: [] });
          const said = calc.optionWords({ options: { [key]: String(value) } }).join(' ');
          seen.push([goal_, key, String(value), name, kind, said]);
        }
    return seen;
  });
  assert.ok(menus.some(([goal_, key, value]) => goal_ === 'heat' && key === 'volumes' && value === '5'));
  assert.match(menus.find(x => x[1] === 'volumes' && x[2] === '5')[5], /: five/i);

  /* 7. Rate Lab: the menu shows the material that is computed, also after a force that needs other data and back */
  const asked = [];
  page.on('request', r => {
    if (r.url().endsWith('/api/rates')) asked.push(JSON.parse(r.postData()));
  });
  const menu = name => page.locator(`main select[aria-label="${name}"]`);
  const next = async act => {
    asked.length = 0;
    await act();
    await settled(() => !document.querySelector('main .wait'));
    for (let i = 0; !asked.length && i < 100; i++) await page.waitForTimeout(100);
    return asked.at(-1);
  };
  const force = id => next(() => menu('Model').selectOption(id));
  await page.goto(`${base}/#/rates?m=job:example-Si-optics`);
  await menu('Model').waitFor();
  for (const id of ['nucleon', 'dark_photon', 'migdal', 'absorb_vector']) {
    const q = await force(id);
    const shown = await menu('Material response').inputValue();
    assert.equal(q.model, id);
    assert.equal(q.source, shown, id);
    if (!['nucleon', 'migdal'].includes(id)) assert.equal(q.source, 'job:example-Si-optics');
  }

  /* 8. a link to a material wins over the force that was used last */
  await force('nucleon');
  const q = await next(() => page.goto(`${base}/#/rates?m=job:example-BN-dfpt`));
  assert.equal(q.source, 'job:example-BN-dfpt');
  await force('migdal');
  const p = await next(() => page.goto(`${base}/#/rates?m=job:example-Si-optics`));
  assert.deepEqual([p.source, p.model], ['job:example-Si-optics', 'dark_photon']);

  assert.deepEqual(errors, []);
  await browser.close();
})().catch(e => {
  console.error(e);
  process.exit(1);
});
