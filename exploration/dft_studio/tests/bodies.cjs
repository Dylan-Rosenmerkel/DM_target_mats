// The 3D pictures under the mouse: they turn, zoom, go back, fill the screen, and say what was clicked. On every kind of body that Studio draws.
//   node bodies.cjs http://127.0.0.1:8765
const { chromium } = require('playwright');
const expose = require('./expose.cjs');

(async () => {
  const base = process.argv[2];
  const browser = await chromium.launch({
    args: ['--use-gl=swiftshader', '--enable-webgl', '--ignore-gpu-blocklist'],
  });
  const page = await (await browser.newContext({ viewport: { width: 1280, height: 900 } })).newPage();
  const problems = [];
  page.on('pageerror', e => problems.push(e.message));
  const check = (ok, what) => {
    if (!ok) problems.push(what);
  };
  let where = '';

  /* opens a page, the part of the run or the folded row with this title, and a view inside it; returns the picture */
  const open = async (hash, title, view) => {
    where = [hash, title, view].filter(Boolean).join(', ');
    await page.goto('about:blank'); // nothing of the page before is left to be clicked
    await page.goto(`${base}/#/${hash}`);
    await expose(page);
    let box = page.locator('main');
    if (title && hash.startsWith('run/')) {
      await page.locator('#list .entry', { hasText: title }).first().click();
      box = page.locator('main .part');
    } else if (title) {
      const row = page.locator('main summary', { hasText: title }).first();
      await row.waitFor();
      box = row.locator('xpath=..');
      if (!(await box.evaluate(e => e.open))) await row.click();
    }
    if (view) await box.getByRole('button', { name: view, exact: true }).click();
    const viewer = box.locator('.viewer').first();
    await viewer.locator('canvas').waitFor();
    await page.waitForTimeout(700);
    return { box, viewer };
  };
  const pixels = v => v.locator('canvas').evaluate(c => c.toDataURL());
  const drag = async (v, dx, dy) => {
    const r = await v.locator('canvas').boundingBox();
    await page.mouse.move(r.x + r.width / 2, r.y + r.height / 2);
    await page.mouse.down();
    await page.mouse.move(r.x + r.width / 2 + dx, r.y + r.height / 2 + dy, { steps: 6 });
    await page.mouse.up();
    await page.waitForTimeout(150);
  };

  const handled = async v => {
    await v.scrollIntoViewIfNeeded();
    const first = await pixels(v);
    check(new Set(first).size > 40 && first.length > 4000, `${where}: nothing is drawn`);
    await drag(v, 70, 25);
    const turned = await pixels(v);
    check(turned !== first, `${where}: dragging does not turn it`);
    await v.locator('canvas').hover();
    await page.mouse.wheel(0, -300);
    await page.waitForTimeout(150);
    check((await pixels(v)) !== turned, `${where}: the wheel does not zoom`);
    await v.getByRole('button', { name: 'Back to the first view' }).click();
    await page.waitForTimeout(150);
    check((await pixels(v)) === first, `${where}: the first view does not come back`);
    const wide = (await v.boundingBox()).width;
    await v.getByRole('button', { name: 'Full screen' }).click();
    check((await v.boundingBox()).width === 1280, `${where}: it does not fill the screen`);
    await page.keyboard.press('Escape');
    check((await v.boundingBox()).width === wide, `${where}: Escape does not lead back to the page`);
  };
  /* clicks around the middle until the picture says something that matches */
  const says = async (v, pattern) => {
    const r = await v.locator('canvas').boundingBox();
    for (let i = 0; i < 60; i++) {
      const a = i * 2.4;
      const d = 0.03 * r.height * Math.sqrt(i);
      await page.mouse.click(r.x + r.width / 2 + d * Math.cos(a), r.y + r.height / 2 + d * Math.sin(a));
      if (pattern.test(await v.locator('.pickinfo').textContent())) return;
    }
    problems.push(
      `${where}: a click says "${await v.locator('.pickinfo').textContent()}", expected ${pattern}`,
    );
  };

  let x = await open('material/cur-MoS2-2H');
  await handled(x.viewer);
  /* the molybdenum atom that is best seen, between two of its sulfur atoms: 2.41 Å, and one of the three angles around it */
  const places = await x.viewer.evaluate(e => {
    const v = e.viewer;
    const seen = v.sph.map(a => ({ a, at: v.project(a.p) }));
    const open_ = q =>
      seen.every(o => o === q || o.at[2] < q.at[2] || Math.hypot(o.at[0] - q.at[0], o.at[1] - q.at[1]) > 30);
    for (const m of seen.filter(q => q.a.el === 'Mo' && open_(q))) {
      const near = seen.filter(q => q.a.el === 'S' && open_(q) && V.len(V.sub(q.a.p, m.a.p)) < 2.6);
      if (near.length > 1) return [near[0], m, near[1]].map(q => q.at.slice(0, 2));
    }
    return [];
  });
  check(places.length === 3, `${where}: no Mo atom with two free neighbours in sight`);
  const corner = await x.viewer.locator('canvas').boundingBox();
  const said = [
    /^S at \(.*Click another/,
    /^S–Mo: 2\.4\d\d Å\. Click a third atom for the angle at Mo$/,
    /^S–Mo–S: (8|13)\d\.\d°/,
  ];
  for (const [i, p] of places.entries()) {
    await page.mouse.click(corner.x + p[0], corner.y + p[1]);
    const t = await x.viewer.locator('.pickinfo').textContent();
    check(said[i].test(t), `${where}: click ${i + 1} says "${t}"`);
  }
  for (const style of ['fill', 'stick', 'poly']) {
    const before = await pixels(x.viewer);
    await x.viewer.getByLabel('Drawing style').selectOption(style);
    check((await pixels(x.viewer)) !== before, `${where}: style ${style} changes nothing`);
  }

  x = await open('run/example-Si-elastic');
  await handled(x.viewer);
  await says(x.viewer, /GPa along \(/);
  for (const kind of ['shear_min', 'squeeze', 'fast', 'slow']) {
    await x.box.locator('select').first().selectOption(kind);
    await says(
      x.viewer,
      kind === 'shear_min' ? /GPa along/ : kind === 'squeeze' ? /TPa.* along/ : /km\/s along/,
    );
  }

  x = await open('run/example-Si-gap', 'Energy bands in 3D');
  await handled(x.viewer);
  await says(x.viewer, /Band \d+: .* eV at k = \(/);
  const flat = await pixels(x.viewer);
  await x.box.getByLabel('Height of the plane').fill('0.6');
  await page.waitForTimeout(900);
  check((await pixels(x.viewer)) !== flat, `${where}: the plane does not move`);
  x = await open('run/example-Si-gap', 'Energy bands in 3D', 'Valleys');
  await handled(x.viewer);
  x = await open('run/example-Cu-dos', 'Energy bands in 3D');
  await says(x.viewer, /Band \d+: .* eV at k = \(/);

  x = await open('run/example-Si-gap', 'Electron density in 3D');
  await handled(x.viewer);
  const cloud = await pixels(x.viewer);
  await x.box.locator('select').last().selectOption('2');
  await page.waitForTimeout(400);
  const cut = await pixels(x.viewer);
  check(cut !== cloud, `${where}: no cut`);
  await x.box.getByLabel('Place of the cut').fill('0.2');
  await page.waitForTimeout(400);
  check((await pixels(x.viewer)) !== cut, `${where}: the cut does not move`);

  x = await open('own/hamiltonian/honeycomb', 'The lattice in 3D');
  await handled(x.viewer);

  x = await open('run/example-GaN-bonds', 'Bonds and charges');
  await x.box.getByText('Polar covalent.').waitFor();
  await handled(x.viewer);
  const pins = await x.viewer.locator('.pin').allTextContents();
  check(pins.join() === '+1.58,+1.58,−1.58,−1.58', `${where}: charges at the atoms: ${pins}`);
  let shown = await pixels(x.viewer);
  for (const field of ['density', 'elf', 'atom']) {
    await x.box.locator('label', { hasText: /^Show/ }).locator('select').selectOption(field);
    if (field === 'atom') await x.box.getByText(/Its volume is/).waitFor();
    await page.waitForTimeout(400);
    const next = await pixels(x.viewer);
    check(next !== shown, `${where}: ${field} looks like the one before`);
    check(!(await x.viewer.locator('.pin').count()), `${where}: charges stay on the picture of ${field}`);
    shown = next;
  }
  await x.box.getByText('Why two numbers?').click();
  await x.box.getByRole('link', { name: 'More in the guide' }).click();
  await page.getByRole('heading', { name: 'Bonds and charges', exact: true }).waitFor();

  /* the gallery: every result is among the examples, and its picture appears when the page is moved to it */
  where = 'gallery';
  await page.goto(`${base}/#/gallery`);
  await page.waitForSelector('.gallery article');
  await expose(page);
  const named = await page.evaluate(() => GALLERY.length);
  const cards = page.locator('.gallery article');
  check((await cards.count()) === named, `${where}: ${await cards.count()} of ${named} results`);
  for (const card of await cards.all()) {
    await card.scrollIntoViewIfNeeded();
    const drawn = card.locator('.picture_ :is(canvas, svg)').first();
    await drawn.waitFor({ timeout: 15000 }).catch(() => {});
    const text = await card.innerText();
    check(await drawn.isVisible(), `${where}: no picture in "${text.split('\n')[0]}"`);
    check(!/did not work|undefined|NaN/.test(text), `${where}: ${text}`);
  }

  await browser.close();
  console.log(problems.length ? problems.join('\n') : 'every body turns, zooms and speaks');
  process.exit(problems.length ? 1 : 0);
})();
