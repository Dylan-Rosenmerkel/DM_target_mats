"""One module per engine. Each has  build(job) -> {files: {name: text}, steps: [{name, label, cmd: [...], out}]}  and
collect(folder, job) -> results dict in the common format described in docs/results_format.md."""

from .. import own_calculations, own_hamiltonians
from . import abinit, builtin, gpaw, qe, vasp  # noqa: F401

ENGINES = {
    'gpaw': gpaw,
    'qe': qe,
    'builtin': builtin,
    'abinit': abinit,
    'vasp': vasp,
    # no program: the file of a person does the work
    'hamiltonian': own_hamiltonians,
    'own': own_calculations,
}
