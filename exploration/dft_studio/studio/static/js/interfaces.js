/* The page Interfaces: two crystals joined, or one cut open. Each kind has a builder of its own. */
import { landingBuilder } from './adsorb.js';
import { add, clear, h } from './dom.js';
import { dotBuilder } from './dotbuilder.js';
import { seg } from './fields.js';
import { junctionBuilder } from './junction.js';
import { head } from './pieces.js';
import { ribbonBuilder } from './ribbons.js';
import { page } from './route.js';
import { chooseSurface, surfaceBuilder } from './surface.js';

const KINDS = [
  ['two', 'Two crystals'],
  ['one', 'One surface'],
  ['land', 'A guest on it'],
  ['ribbon', 'A ribbon'],
  ['dot', 'Quantum dots'],
];

/* ?a=MATERIAL for a junction, ?one=, ?tip=, ?land=, ?ribbon=, ?dot= for the others */
page('interfaces', (box, { q }) => {
  if (q.one || q.tip) chooseSurface(q.one || q.tip, !!q.tip);
  const asked = ['ribbon', 'dot', 'land', 'one', 'tip'].find(key => key in q);
  const start = asked === 'tip' ? 'one' : asked || 'two';
  const build = {
    two: () => junctionBuilder(q.a),
    one: surfaceBuilder,
    land: () => landingBuilder(q.land),
    ribbon: () => ribbonBuilder(q.ribbon),
    dot: () => dotBuilder(q.dot),
  };
  const body = h('div', { style: { marginTop: '14px' } });
  const draw = kind => clear(body, build[kind]());
  add(box, [
    head(
      'Interfaces',
      'Join two materials and find out whether electrons and holes roll across or get stuck. Or cut one open: a surface against vacuum, a place for an atom or a molecule to land, a ribbon of a single layer, or a quantum dot.',
    ),
    seg(KINDS, start, draw, 'What to build'),
    body,
  ]);
  draw(start);
});
