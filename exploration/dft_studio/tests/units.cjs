// The small functions behind the pages, each with inputs whose answer is known. They run in the page itself, so nothing has to be imitated.
//   node units.cjs http://127.0.0.1:8765
const assert = require('node:assert');
const { chromium } = require('playwright');
const expose = require('./expose.cjs');

(async () => {
  const base = process.argv[2];
  const browser = await chromium.launch();
  const page = await browser.newPage();
  const errors = [];
  page.on('pageerror', e => errors.push(e.message));
  await page.goto(`${base}/#/guide`);
  await page.waitForSelector('article h1');
  await expose(page);
  const run = (f, a) => page.evaluate(f, a);

  /* ticks: values that are equal but for rounding once made an endless loop, and the page froze */
  for (const [a, b] of [
    [0.3, 0.1 + 0.2],
    [-215.12, -215.12 + 3e-14],
    [7, 7],
  ])
    assert.deepEqual(await run(([x, y]) => niceTicks(x, y, 5), [a, b]), [a]);
  assert.deepEqual(
    await run(() => niceTicks(0, 1, 5)),
    [0, 0.2, 0.4, 0.6, 0.8, 1].map((_, i) => i * 0.2),
  );

  /* neighbouring ticks never carry the same text, at any place and width */
  const twins = await run(() => {
    const out = [];
    for (let e = -9; e < 6; e++)
      for (const middle of [0, 1, -21512.4, 3.3e5]) {
        const span = 1.7 * 10 ** e;
        if (span < 1e-9 * Math.abs(middle)) continue;
        const t = niceTicks(middle, middle + span, 5);
        const text = t.map(v => fmt(v, tickDigits(t)));
        if (t.length < 3 || new Set(text).size < t.length) out.push([middle, span, text]);
      }
    return out;
  });
  assert.deepEqual(twins, []);

  assert.equal(await run(() => fmt(Infinity)), '∞');
  assert.equal(await run(() => fmt(-Infinity)), '−∞');
  assert.equal(await run(() => fmt(NaN)), '–');
  assert.equal(await run(() => fmt(11328)), '11328');
  assert.equal(await run(() => fmt(11328.4)), '11330');
  assert.equal(await run(() => fmt(-1.2e-41)), '−1.2 × 10⁻⁴¹');

  /* the smallest and the largest of more numbers than a call can take */
  assert.deepEqual(
    await run(() => extent(Float64Array.from({ length: 400000 }, (_, i) => Math.sin(i)).fill(-3, 9, 10))),
    [
      -3,
      await run(() => Array.from({ length: 400000 }, (_, i) => Math.sin(i)).reduce((a, b) => Math.max(a, b))),
    ],
  );
  assert.equal(
    await run(() => {
      const n = 600;
      const x = Array.from({ length: n }, (_, i) => i);
      return ownMap({ x, y: x, z: x.map(a => x.map(b => a - b)) }, 'map').nodeName;
    }),
    'DIV',
  );

  /* a coarser grid is coarser, down to a single point, and directions that symmetry makes equal stay equal */
  for (const even of [false, true])
    for (const c of [
      { lengths: [2, 2, 2], flat: [], tied: [0, 1, 2], start: [11, 11, 11] },
      { lengths: [2.3, 2.3, 1.1], flat: [], tied: [0, 1], start: [12, 12, 6] },
      { lengths: [2.3, 2.3, 0.3], flat: [2], tied: [0, 1], start: [9, 9, 1] },
      { lengths: [1.9, 1.2, 0.4], flat: [], tied: [], start: [9, 6, 2] },
    ]) {
      const walk = await run(
        ([g, start]) => {
          const L = [start];
          while (L.length < 60) {
            const next = otherGrid(g, L.at(-1), 1.15);
            if (next.join() === L.at(-1).join()) break;
            L.push(next);
          }
          return L;
        },
        [{ ...c, even }, c.start],
      );
      const points = walk.map(k => k[0] * k[1] * k[2]);
      points.slice(1).forEach((n, i) => assert.ok(n < points[i], walk.join(' ')));
      assert.deepEqual(walk.at(-1), [1, 1, 1]);
      for (const k of walk.slice(1)) {
        assert.equal(new Set(c.tied.map(i => k[i])).size, c.tied.length ? 1 : 0);
        if (even)
          assert.ok(
            k.every(n => n === 1 || n % 2 === 0),
            String(k),
          );
      }
      const finer = await run(([g, k]) => otherGrid(g, k, 1 / 1.15), [{ ...c, even }, c.start]);
      assert.ok(finer[0] * finer[1] * finer[2] > points[0], String(finer));
    }

  /* names in a formula: not the e of 1e-5, not a function, not s */
  assert.deepEqual(await run(() => namesIn('1 + kappa*s^2/(1 + 1e-5*mu*s^2) - 2.5E3*exp(-a_1 * s)')), [
    'kappa',
    'mu',
    'a_1',
  ]);
  assert.deepEqual(await run(() => namesIn('e*s + .5e+2 + sqrt (β)')), ['e', 'β']);

  /* measured data: remarks and lines without numbers are left out; the scale and the background come back exactly */
  assert.deepEqual(await run(() => numberRows('# h k\n1.5 -2e-3\nangle\n3,4 % 5\n.5 6')), [
    [1.5, -0.002],
    [3, 4],
    [0.5, 6],
  ]);
  const scale = await run(() => {
    const X = [0, 1, 2, 3, 4];
    const Y = [0, 1, 4, 9, 16];
    return fitScale(
      [0.5, 1, 2.5, 4, 9],
      [0.5, 1, 6.5, 16, 0].map(v => 3 * v + 7),
      X,
      Y,
    ); // the last lies outside
  });
  assert.ok(Math.abs(scale.a - 3) < 1e-12 && Math.abs(scale.b - 7) < 1e-11);

  /* a vibration with the momentum q moves the atom at x by Re[v exp(i(q·x − t))]; the copy on the border of the cell belongs to the same wave */
  const wave = await run(() => {
    const d = {
      cell: [
        [2, 0, 0],
        [1, 3, 0],
        [0, 0, 5],
      ],
      owner: [0, 0, 1],
    };
    const vec = [
      [
        [1, 0],
        [0, 0],
        [0, 0],
      ],
      [
        [0, 0],
        [0, 1],
        [0, 0],
      ],
    ];
    const still = swinging(d, vec, [0, 0, 0], 0.5);
    const edge = swinging(d, vec, [0, 0.5, 0], 0.5);
    const long = swinging(d, vec, [0.25, 0, 0], 0.5);
    return [
      still([0, 0, 0], 0, 0)[0],
      still([1, 3, 0], 1, 0)[0] - 1,
      edge([1, 3, 0], 1, 0)[0] - 1,
      edge([2, 0, 0], 1, 0)[0] - 2,
      long([2, 0, 0], 1, Math.PI / 2)[0] - 2,
      still([0, 1, 0], 2, Math.PI / 2)[1] - 1,
    ];
  });
  [0.5, 0.5, -0.5, 0.5, 0.5, 0.5].forEach((v, i) =>
    assert.ok(Math.abs(wave[i] - v) < 1e-12, `${i}: ${wave}`),
  );

  /* several cells side by side: every pair of neighbours is joined, once, also from one cell to the next. The distances are those of
     silicon (primitive cell), of graphite and of copper */
  for (const [id, rep, far] of [
    ['cur-Si-diamond', '2', 2.36],
    ['cur-C-graphite', '3', 1.43],
    ['cur-Cu-fcc', '2', 2.57],
    ['cur-GaAs-zincblende', '3', 2.46],
  ]) {
    const [drawn, there, atoms] = await run(
      async ([material, cells, reach]) => {
        const d = await api('structure', { id: material, ops: [{ op: 'primitive' }] });
        const v = viewer(d.view, {});
        v.rep = CELLS[cells];
        v.build();
        const P = v.sph.map(s => s.p);
        let n = 0;
        P.forEach((p, i) =>
          P.slice(i + 1).forEach(q => {
            const r = V.len(V.sub(p, q));
            if (r < 0.1) throw new Error('an atom is drawn twice');
            if (r < reach) n++;
          }),
        );
        const own = v.sticks.filter(s => V.len(V.sub(s[0], s[1])) < reach / 2);
        return [own.length / 2, n, P.length];
      },
      [id, rep, far],
    );
    assert.ok(there > 0.9 * atoms, `${id}: ${there} pairs`);
    assert.equal(drawn, there, id);
  }

  /* more is blue and less is orange wherever a quantity has a sign */
  const hue = c => (c[2] > c[0] ? 'blue' : 'orange');
  const [cut, map, sheet] = await run(() => [
    [signed(1), signed(-1)],
    [twoWays(1), twoWays(-1)],
    [rgb(MORE), rgb(LESS)],
  ]);
  for (const pair of [cut, map, sheet]) assert.deepEqual(pair.map(hue), ['blue', 'orange']);

  /* tables of the guide: a line of dashes parts the head from the rows and is not printed, an empty head stays */
  const [rows, bare] = await run(() =>
    ['| a | b |\n| --- | --- |\n| 1 | 2 |', '| | |\n| x | - |'].map(t =>
      [...article(t)[0].querySelectorAll('tr')].map(r => [...r.cells].map(c => c.innerText.trim())),
    ),
  );
  assert.deepEqual(rows, [
    ['a', 'b'],
    ['1', '2'],
  ]);
  assert.deepEqual(bare.at(-1), ['x', '-']);
  const loose = await run(() =>
    ARTICLES.filter(a => {
      const text = add(document.createElement('div'), article(a.text));
      text.querySelectorAll('pre').forEach(x => x.remove());
      return /---|\*\*|`|\]\(/.test(text.textContent);
    }).map(a => a.id),
  );
  assert.deepEqual(loose, []);

  /* answers that come late: only the newest question is drawn, and a failure does not block the next one */
  const drawn = await run(async () => {
    const seen = [];
    const waiting = [];
    const f = follower(
      x => new Promise((yes, no) => waiting.push(() => (x === 'bad' ? no(new Error('broke')) : yes(x)))),
      (r, x) => seen.push([x, r.broken || r]),
    );
    const turn = () => new Promise(r => setTimeout(r));
    for (const x of ['a', 'b', 'c']) f(x);
    waiting.shift()(); // the answer to a, when c has long been asked
    await turn();
    waiting.shift()();
    await turn();
    f('bad');
    waiting.shift()();
    await turn();
    f('d');
    waiting.shift()();
    await turn();
    return [seen, waiting.length];
  });
  assert.deepEqual(drawn, [
    [
      ['c', 'c'],
      ['bad', 'broke'],
      ['d', 'd'],
    ],
    0,
  ]);

  /* compounds and the molecules of a gas get their subscripts; functionals, directions and names of numbers stay as they are */
  const set = await run(() =>
    [
      'SrSn2As2: is it stable?',
      'Against half a molecule of H2',
      'PW91 and BP86',
      'Z2 invariant, C6',
      'Face (110) of Cl2',
    ].map(t => h('p', formulas(t)).innerHTML),
  );
  assert.deepEqual(set, [
    '<span>SrSn<sub>2</sub>As<sub>2</sub></span>: is it stable?',
    'Against half a molecule of <span>H<sub>2</sub></span>',
    'PW91 and BP86',
    'Z2 invariant, C6',
    'Face (110) of <span>Cl<sub>2</sub></span>',
  ]);

  /* an address with a lone % opens like any other */
  await page.goto(`${base}/#/guide/start%`);
  await page.waitForSelector('article h1');
  assert.deepEqual(errors, []);
  await browser.close();
})().catch(e => {
  console.error(e);
  process.exit(1);
});
