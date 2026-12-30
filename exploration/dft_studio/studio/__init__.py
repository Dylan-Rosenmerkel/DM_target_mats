"""DFT Studio: a local web interface for setting up, running, tracking and understanding DFT calculations.

See README.md in the folder above."""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # exploration/dft_studio
REPO = os.path.abspath(os.path.join(ROOT, '..', '..'))

# The rate engine and the empirical pseudopotentials come from the project's own package in src/.
_SRC = os.path.join(REPO, 'src')
if _SRC not in sys.path:
    sys.path.insert(0, _SRC)

# The linear algebra of the pages is many small matrices. Shared out over several threads they wait for each other as soon as a calculation keeps the
# cores busy: a page then took more than a minute instead of seven seconds. It has to be set before numpy is loaded.
for _name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_name, '1')
