"""Works out again what the pages of the examples show and stores it with them:     python data/refresh_examples.py

Needed after a change of what is stored beside a run (analysis.PHONONS, edges.VERSION); tests/test_results.py says when."""

import os
import pathlib
import shutil
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from studio import charges, config, run_pages  # noqa: E402


def main():
    for name in sorted(os.listdir(config.EXAMPLES)):
        new = os.path.join(config.WORK, 'examples', name)
        shutil.rmtree(new, ignore_errors=True)
        if run_pages.results(name)['has_charges']:
            charges.view(os.path.join(config.EXAMPLES, name))
        for f in sorted(os.listdir(new)) if os.path.isdir(new) else ():
            shutil.move(os.path.join(new, f), os.path.join(config.EXAMPLES, name, f))
            print(name, f)


if __name__ == '__main__':
    main()
