/* The modules of the page keep their names to themselves. After expose(page) a test can use those that are exported, as it stands: page.evaluate(() => fmt(1)). */
const fs = require('fs');
const path = require('path');

const MODULES = fs
  .readdirSync(path.join(__dirname, '..', 'studio', 'static', 'js'))
  .filter(f => f.endsWith('.js'));

module.exports = page =>
  page.evaluate(async files => {
    for (const f of files) Object.assign(window, await import('/js/' + f));
  }, MODULES);
