/* The page of the special tools: what each of them is for. */
import { add, h } from './dom.js';
import { workplace, WORKPLACES } from './pages.js';
import { head } from './pieces.js';
import { page } from './route.js';

page('tools', box => {
  add(box, [
    head('Tools', 'For everything that goes beyond one crystal and one question.'),
    h('div.benches', WORKPLACES.map(workplace)),
  ]);
});
