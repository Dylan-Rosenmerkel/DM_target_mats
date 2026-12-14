"""Search for layer stacks that bridge a target absorber to Si as smoothly as possible.

A stack is an ordered list  target | L1 | L2 | ... | Si. For the carrier that must reach Si ('e' or 'h') every interface has a
barrier (energy the carrier must gain, ifx.align.Offset.barrier) and a drop (energy it releases). "Smooth" means no single step
is large: the primary objective is the LARGEST barrier along the path (minimax), then the summed barriers, then strain and the
number of layers. The total climb (sum of barriers minus drops) from target to Si is fixed by the end points; intermediate layers
cannot remove it, only split it into steps small enough (~ a few kT) that a modest field carries carriers over (ifx.device1d).

Constraints per interface: lattice strain (best coincidence, ifx.lattice.match) <= max_strain unless either side is van der
Waals layered or amorphous (amorphous layers break epitaxy and are flagged); both materials crystalline semiconductors with
Eg >= min_gap (except the target); optional exclusions (toxic elements, metals).

Orientation: Skipper CCDs are made on Si(100) wafers, so by default every cubic layer is (001)-oriented and hexagonal /
layered materials grow (0001) on a square net (coincidence cells); orientation=None lets every pair pick its best facets.

Search: depth-first over ordered candidate sequences with branch-and-bound on the minimax barrier (exact for <= max_layers
intermediates). Candidates are pre-filtered to those whose band edge for the carrier lies between the target's and Si's (plus a
margin): a layer outside that window can only add a barrier.
"""
from __future__ import annotations

import heapq
import math
from dataclasses import dataclass, field

from .align import offset
from .lattice import match

@dataclass(order=True)
class Stack:
    key: tuple
    layers: list = field(compare=False)
    steps: list = field(compare=False)

    def table(self):
        rows = []
        for s in self.steps:
            rows.append(f"  {s['A']:>14s} -> {s['B']:<14s} barrier {s['barrier']:+.3f} eV  drop {s['drop']:.3f} eV  "
                        f"dEc {s['dEc']:+.3f}  dEv {s['dEv']:+.3f}  strain {100 * s['strain']:.2f}% {s['facets']}  "
                        f"[{s['kind']}, {s['source']}, +-{s['unc']:.2f}]")
        return '\n'.join(rows)


def edge(m, carrier):
    return m.Ec if carrier == 'e' else m.Ev


def interface(A, B, carrier, max_strain, only=None, same_symmetry=True):
    """same_symmetry: growth-compatibility filter (see lattice.match); applies to non-vdW, crystalline pairs only."""
    o = offset(A, B)
    amorph = 'amorphous' in (A.struct, B.struct)
    vdw = A.vdw or B.vdw
    mt = None if amorph else match(A, B, only=only, same_symmetry=same_symmetry and not vdw)
    st = mt['strain'] if mt else 0.0
    ok = amorph or (vdw and mt is not None) or (mt is not None and st <= max_strain)
    return ok, dict(A=A.name, B=B.name, barrier=o.barrier(carrier), drop=o.drop(carrier), dEc=o.dEc, dEv=o.dEv,
                    strain=st, facets=(f"{mt['facetA']}/{mt['facetB']}" if mt else ('amorphous' if amorph else '')),
                    vdw=vdw, amorphous=amorph, kind=o.kind, unc=o.unc, source=o.source)


def search(mats, target='SrSn2As2', end='Si', carrier='e', max_layers=3, max_strain=0.04, min_gap=0.0, top=10,
           exclude_elements=('Hg', 'Cd', 'Tl'), allow_amorphous=False, window_margin=0.3, extra_filter=None,
           orientation='(001)', graded=False, absorber_strain=None, same_symmetry=True):
    """... graded=True: a step between two members of one alloy family can be replaced by a compositional grade, so it
    costs no abrupt barrier (its 'barrier' is kept as 'barrier_abrupt' and set to 0, 'graded' = True). Crossing a grade
    still needs a field; ifx.optimize sizes it."""
    from .materials import same_family
    by = {m.name: m for m in mats}
    T, S = by[target], by[end]
    lo, hi = sorted((edge(T, carrier), edge(S, carrier)))
    lo, hi = lo - window_margin, hi + window_margin

    def allowed(m):
        if m.name in (target, end):
            return False
        if m.struct == 'amorphous' and not allow_amorphous:
            return False
        if m.Eg < min_gap:
            return False
        if any(el in m.formula for el in exclude_elements):
            return False
        if not (lo <= edge(m, carrier) <= hi):
            return False
        return extra_filter(m) if extra_filter else True

    cands = [m for m in mats if allowed(m)]
    # growth orientation: the CCD is Si(100), so every cubic layer grows (001); hexagonal layers grow (0001) on it
    only = None if orientation is None else {orientation, '(0001)'}
    cache = {}

    def link(A, B):
        k = (A.name, B.name)
        if k not in cache:
            cap = absorber_strain if (absorber_strain is not None and A.name == target) else max_strain
            ok, st = interface(A, B, carrier, cap, only=only, same_symmetry=same_symmetry)  # absorber_strain: absorber relaxes
            st['graded'] = False
            if graded and same_family(by, A.name, B.name):
                st['barrier_abrupt'] = st['barrier']; st['barrier'] = 0.0; st['graded'] = True
                ok = True                         # a grade relaxes the misfit gradually (low threading density)
            cache[k] = (ok, st)
        return cache[k]

    best = []          # max-heap (negated keys) of the top results

    def bound():
        return -best[0][0][0] if len(best) >= top else math.inf

    def push(path, steps):
        mx = max(s['barrier'] for s in steps)
        tot = sum(s['barrier'] for s in steps)
        strain = max(s['strain'] for s in steps)
        key = (round(mx, 4), round(tot, 4), len(path), round(strain, 4))
        item = (tuple(-k for k in key), Stack(key, list(path), list(steps)))
        if len(best) < top:
            heapq.heappush(best, item)
        elif item > best[0]:
            heapq.heapreplace(best, item)

    def dfs(path, steps, cur_max):
        last = by[path[-1]]
        ok, s = link(last, S)
        if ok:
            push(path + [end], steps + [s])
        if len(path) - 1 >= max_layers:
            return
        for m in cands:
            if m.name in path:
                continue
            ok, s = link(last, m)
            if not ok:
                continue
            nm = max(cur_max, s['barrier'])
            if nm > bound() + 1e-9:
                continue
            dfs(path + [m.name], steps + [s], nm)

    dfs([target], [], 0.0)
    out = sorted((it[1] for it in best), key=lambda st: st.key)
    return out, cands
