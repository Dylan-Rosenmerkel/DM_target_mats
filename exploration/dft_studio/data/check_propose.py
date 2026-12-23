"""How often does "Add from a formula" find the true structure type?     python data/check_propose.py      (about two minutes)

Every curated compound is hidden from the shelf in turn. It counts when at least one other compound on the shelf has its structure type:
otherwise the answer cannot be found. Compounds with several known structures count as found when one of them is."""

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from studio import library, propose  # noqa: E402
from studio import structures as S  # noqa: E402


def main():
    types = {}
    for r in library.everything():
        if r.get('source') not in ('curated', 'project') or not r.get('formula'):
            continue
        t = propose._template(r['id'])
        f = S.write_formula(S.from_dict(r).get_chemical_symbols(), True)
        if t and len(propose.parse(f)) > 1:
            types.setdefault(f, set()).add(t[0])
    tried = first = among = 0
    for f, true in types.items():
        others = {
            kind
            for _, kind, at, _ in propose.templates(propose.parse(f))
            if S.write_formula(at.get_chemical_symbols(), True) != f
        }
        if not true & others:
            continue
        found = [c['type'] in true for c in propose.propose(f, 3, hide={f})]
        tried += 1
        first += found[0]
        among += any(found)
    print(
        f'{tried} compounds: first {100 * first / tried:.0f} %, among the first three {100 * among / tried:.0f} %'
    )


if __name__ == '__main__':
    main()
