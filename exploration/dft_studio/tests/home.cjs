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
  const title = text => page.waitForFunction(x => document.querySelector('h1')?.innerText === x, text);
  /* a line of the page, not one that only contains it */
  const line = name =>
    page.locator('.choice', { has: page.locator(`:scope > :is(summary, .line) > h2:text-is("${name}")`) });
  await title('Band structure of MoS2');
  await page.waitForSelector('.cost');
  assert.match(await line('Method').innerText(), /PBE.*in GPAW[^]*Suggested/);
  assert(await line('Functional').isHidden()); // the first look is short
  await line('Accuracy')
    .getByText(/about \d+ (s|min|h)/)
    .first()
    .waitFor(); // the estimates come a moment later

  /* another question: from the list next to the page, or in a smaller window from the line of the page */
  assert(await line('Question').isHidden());
  await page.fill('#list input[type=search]', 'stiffness');
  await page.click('#list .entry:has-text("Elastic constants")');
  await title('Elastic constants of MoS2');
  await page.fill('#list input[type=search]', '');
  await page.setViewportSize({ width: 1100, height: 900 });
  await line('Question').locator('summary').first().click();
  await page.waitForSelector('.asks .pick[aria-pressed="true"]:visible');
  assert.equal(await page.locator('.asks details[open]').count(), 1); // one group at a time, the others say what is in them
  const group = name => page.locator(`.asks summary:has-text("${name}")`);
  assert.match(await group('Electrons and light').innerText(), /density of states, .*Migdal effect/);
  await group('Electrons and light').click();
  await page.click('.ask:has-text("Density of states")');
  await title('Density of states of MoS2');
  await page.setViewportSize({ width: 1360, height: 900 });
  assert.equal(await page.innerText('#list [aria-current="page"] b'), 'Density of states');

  /* a setting typed by hand, and back to the suggested one */
  await line('Grid').locator('summary').first().click();
  const cutoff = page.locator('label:has-text("Plane-wave cutoff") input');
  const suggested = await cutoff.inputValue();
  await cutoff.fill('');
  await cutoff.pressSequentially('432');
  assert.equal(await cutoff.inputValue(), '432'); // the field was not replaced while typing
  assert.match(await line('Grid').innerText(), /432 eV[^]*Changed by you/);
  /* coarser and finer: more points, the same distance between them in every direction */
  const points = () =>
    line('Grid')
      .locator('.tri input')
      .evaluateAll(L => L.map(x => +x.value));
  const before = await points();
  await page.click('button:text-is("Finer")');
  const after = await points();
  assert(
    after.every((n, i) => n >= before[i]) && after.some((n, i) => n > before[i]),
    `${before} -> ${after}`,
  );
  assert((await line('Grid').innerText()).includes(after.join(' × ') + ' k-points'));
  await page.click('button:text-is("Back to the suggested grid")');
  await page.waitForFunction(
    x => document.querySelector('main').innerText.includes(`cutoff ${x} eV`),
    suggested,
  );

  /* a functional put together from the parts in libxc */
  await line('Method').locator('summary').first().click();
  await line('Functional').locator('summary').first().click();
  await line('Functional').locator('summary:has-text("All functionals")').click();
  await line('Functional').locator('summary:has-text("Expert")').click();
  await page.click('.pick:has-text("Any libxc functional")');
  await page.waitForSelector('.msg:has-text("Choose one combined functional")');
  for (const part of ['GGA_X_B88', 'GGA_C_LYP']) {
    await page.fill('input[aria-label="Search libxc"]', part);
    await page.click(`tr:has(code:text-is("${part}")) button`);
  }
  await page.waitForFunction(() =>
    /GGA_X_B88 \+ GGA_C_LYP/.test(document.querySelector('.choices').innerText),
  );
  await page.waitForSelector('.cost');
  assert(await page.isEnabled('button:text-is("Start")'));
  await line('Functional').locator('.pick:has-text("PBE")').first().click();

  /* another program brings its own cutoff */
  await line('Program').locator('summary').click();
  await page.click('.pick:has-text("Quantum ESPRESSO")');
  await page.waitForFunction(() => /cutoff 1088 eV/.test(document.querySelector('.choices').innerText));

  /* a whole set, with one step left out */
  await page.click('#list .entry:has-text("Characterise everything")');
  await title('MoS2: characterise everything');
  await page.waitForSelector('.cost:has-text("7 calculations")');
  await line('Steps').locator('input[type=checkbox]').last().uncheck();
  await page.waitForSelector('.cost:has-text("6 calculations")');

  /* a question that needs a built structure leads to the builder, with the crystal chosen */
  await page.goto(base + '/#/new?m=cur-Ge-diamond&goal=defect');
  await page.waitForFunction(() => /^P on a Ge site/m.test(document.querySelector('main').innerText));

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
  /* a check that names a remedy offers it: one press changes that setting and keeps the others */
  await page.goto(base + '/#/run/example-Si-bands');
  await page.click('button:text-is("Why, and what to do")');
  await page.click('.trust button:has-text("Repeat with 10 × 10 × 10")');
  await title('Band structure of Si');
  await page.waitForSelector('.cost');
  assert.match(await line('Grid').innerText(), /10 × 10 × 10 k-points, cutoff 350 eV/);
  await page.goto(base + '/#/run/example-Si-converge');
  await page.click('button:text-is("Run with the settings found")');
  await title('Ground state of Si');

  /* the same question for several materials; Ge finds what holds germanium, not every dichalcogenide */
  await page.goto(base + '/#/new?m=cur-Si-diamond&goal=bands');
  await page.waitForSelector('.cost');
  await page.click('button:text-is("Add materials")');
  await page.fill('dialog input[type=search]', 'Ge');
  await page.waitForFunction(() => document.querySelector('dialog .mat b')?.innerText === 'Ge');
  const found = await page.$$eval('dialog .mat b', L => L.map(e => e.innerText));
  assert(
    found.every(n => /Ge/.test(n)),
    found.join(),
  );
  await page.click('dialog .mat >> nth=0');
  await page.click('dialog button:text-is("Use these 1")');
  await title('Band structure of 2 materials');
  await page.waitForSelector('.cost:has-text("2 materials")');
  assert(await page.isEnabled('button:text-is("Start all")'));

  /* quick find: the best answer comes first, also when interactions of dark matter are among them */
  for (const [text, first] of [
    ['dark', 'Dark photon'],
    ['si bands', 'Si: band structure'],
    ['zigzag', 'Ribbon of a layer'],
  ]) {
    await page.click('button.seek');
    await page.fill('dialog.seek input', text);
    const L = await page.$$eval('dialog.seek li b', L => L.map(e => e.innerText));
    assert(
      L.slice(0, 2).some(x => x.startsWith(first)),
      `${text}: ${L.join(' | ')}`,
    );
    await page.keyboard.press('Escape');
  }

  /* two runs over each other, with a word on what differs */
  await page.goto(base + '/#/run/example-Si-optics');
  await page.setViewportSize({ width: 1100, height: 900 }); // without the list: see frame.cjs for the window with it
  await page.click('button:text-is("Compare")');
  assert(await page.isDisabled('dialog .primary'));
  await page.click('dialog summary');
  await page.click('dialog label:has-text("Silicon: band structure")');
  await page.click('dialog button:text-is("Compare these 2")');
  await title('Compare runs of Si');
  assert.match(await page.innerText('.lead'), /functional and k-points differ[^]*share no curve/);
  assert.equal(await page.locator('main table:visible tbody tr').count(), 4); // the gaps as bars and all their numbers
  await page.setViewportSize({ width: 1360, height: 900 });

  /* masses are read and written with their unit; "mev" could mean two things and is not guessed */
  await page.goto(base + '/#/rates');
  /* settings to the left, results in the wide column */
  await page.waitForSelector('.lab .lead');
  const [settings, answer] = await page.locator('.lab > *').evaluateAll(L => L.map(e => e.offsetWidth));
  assert(answer > 1.8 * settings, `Rate Lab: ${settings} and ${answer} pixels wide`);
  const mass = page.locator('label:has-text("Dark-matter mass") input');
  await mass.waitFor();
  assert.equal(await mass.inputValue(), '10 MeV');
  await mass.fill('5 mev');
  assert.equal(await mass.getAttribute('aria-invalid'), 'true');
  await mass.fill('500 keV');
  await page.waitForFunction(() => /mass 500 keV/.test(document.querySelector('.lead')?.innerText));

  /* a section that was opened stays open when the numbers are computed again; one button opens and closes them all */
  const spectrum = page.locator('details', {
    has: page.locator('summary:has-text("Energy given to the crystal")'),
  });
  await spectrum.locator('summary').click();
  await mass.fill('20 MeV');
  await page.waitForFunction(() => /mass 20 MeV/.test(document.querySelector('.lead')?.innerText));
  assert.notEqual(await spectrum.getAttribute('open'), null);
  await page.click('button:text-is("Open all sections")');
  assert.equal(await page.locator('main details.more:not([open])').count(), 0);
  await page.click('button:text-is("Close all sections")');
  assert.equal(await page.locator('main details.more[open]').count(), 0);

  /* on a phone nothing is squeezed to zero width or sticks out sideways */
  await page.setViewportSize({ width: 390, height: 844 });
  for (const [hash, part] of [
    ['rates', '.law .eq'],
    ['new?m=cur-Si-diamond&goal=bands', '.choice .now'],
    ['interfaces', '.grid.tight'],
    ['material/cur-Si-diamond', '.viewer'],
  ]) {
    await page.goto(`${base}/#/${hash}`);
    await page.waitForSelector(part);
    const [width, over] = await page.$eval(part, e => [
      e.getBoundingClientRect().width,
      document.documentElement.scrollWidth - window.innerWidth,
    ]);
    assert(width > 250, `${hash}: ${part} is ${width} wide`);
    assert(over <= 0, `${hash}: ${over} too wide`);
  }
  assert.deepStrictEqual(errors, []);
  await browser.close();
})().catch(e => {
  console.error(e.message);
  process.exit(1);
});
