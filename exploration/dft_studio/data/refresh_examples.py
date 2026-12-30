"""Works out again what the pages of the examples show and stores it with them:     python data/refresh_examples.py

Needed after a change of what is stored beside a run (berry.VERSION, analysis.PHONONS, edges.VERSION); tests/test_results.py says when."""

import os
import pathlib
import shutil
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from studio import berry, charges, config, run_pages  # noqa: E402
from studio.files import read_json, write_json  # noqa: E402


def main():
    for name in sorted(os.listdir(config.EXAMPLES)):
        new = os.path.join(config.WORK, 'examples', name)
        shutil.rmtree(new, ignore_errors=True)
        page, path = run_pages.results(name), os.path.join(config.EXAMPLES, name, 'results.json')
        if page['has_charges']:
            charges.view(os.path.join(config.EXAMPLES, name))
        r = read_json(path)
        if berry.outdated(r):
            write_json(path, {**r, 'berry': page['results']['berry']})
            print(name, 'results.json')
        for f in sorted(os.listdir(new)) if os.path.isdir(new) else ():
            shutil.move(os.path.join(new, f), os.path.join(config.EXAMPLES, name, f))
            print(name, f)


if __name__ == '__main__':
    main()
