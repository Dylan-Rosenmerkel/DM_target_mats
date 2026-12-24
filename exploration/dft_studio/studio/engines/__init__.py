"""One module per engine. Each has  build(job) -> {files: {name: text}, steps: [{name, label, cmd: [...], out}]}  and
collect(folder, job) -> results dict in the common format described in docs/results_format.md."""

from .. import own_hamiltonians
from . import abinit, builtin, gpaw, qe, vasp  # noqa: F401

ENGINES = {
    'gpaw': gpaw,
    'qe': qe,
    'builtin': builtin,
    'abinit': abinit,
    'vasp': vasp,
    'hamiltonian': own_hamiltonians,  # no program: the file of a person makes the model
}
