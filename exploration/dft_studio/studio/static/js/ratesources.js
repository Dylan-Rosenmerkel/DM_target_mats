/* What can answer in the Rate Lab: finished runs, the packages of the project, and estimates for any material of the library. */
import { toast } from './dialogs.js';
import { cellOf } from './places.js';
import { allRuns, isExample, S } from './state.js';

/* which responses can this model use: electron models need a loss function, the nucleon models a run of their own */
export const OWN = { phonon: ['phonons', 'dfpt', 'heat'], migdal: ['migdal'] };
export const ELECTRONIC = {
  optics: 'optical loss function',
  tddft: 'TDDFT response',
  dfpt: 'polar phonons',
  dots: 'steps between the levels of a dot',
};
/* {runs, packages}: what a model of this channel can use */
export function sourcesFor(channel) {
  const done = allRuns().filter(j => j.status === 'done');
  const pick = goals => done.filter(j => goals.includes(j.goal));
  const named = (L, f) =>
    L.map(j => ({ id: 'job:' + j.id, name: j.name + (isExample(j.id) ? ' (example)' : ''), sub: f(j) }));
  if (OWN[channel])
    return {
      runs: named(pick(OWN[channel]), () => (channel === 'phonon' ? 'phonons' : 'Migdal effect')),
      packages: [],
    };
  return {
    runs: named(pick(Object.keys(ELECTRONIC)), j =>
      j.momenta ? 'loss function at every momentum' : ELECTRONIC[j.goal],
    ),
    packages: S.boot.packages,
  };
}

export const firstPackage = () =>
  (S.boot.packages.find(p => p.id.includes('/Si/')) || S.boot.packages[0] || {}).id;

/* a stand-in for the response of a material that nobody has calculated */
export async function estimateSource(id) {
  const d = await cellOf(id);
  const m = S.boot.materials.find(x => x.id === id) || {};
  if (m.gap_exp == null)
    toast(
      'No measured gap is stored for this material: 1 eV is assumed. Run a gap calculation for a better value.',
    );
  return {
    name: m.name || id,
    estimate: { structure: d.structure, gap: m.gap_exp ?? 1, eps_inf: m.eps_inf, name: m.name || id },
  };
}

/* x: {s: the source, d: the answer of the server} */
export const sourceName = x =>
  x.s.name ||
  (S.boot.packages.find(p => p.id === x.s.id) || {}).name ||
  x.d.name ||
  (allRuns().find(j => 'job:' + j.id === x.s.id) || {}).name ||
  '';
