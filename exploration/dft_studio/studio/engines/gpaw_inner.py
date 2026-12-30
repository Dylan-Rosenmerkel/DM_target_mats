"""Elements whose datasets, as they come with GPAW, freeze a shell that takes part in bonds.

Ga 3d, Li 1s and Be 1s lie only 15 to 100 eV deep and reach far enough out to feel the neighbours. With them frozen, lattices come out too large, most of
all next to small atoms: GaN by 1.4 %, Li2O by 1.2 %, LiF by 0.7 % against Quantum ESPRESSO with PseudoDojo files. GPAW holds tested recipes for
datasets that keep these shells, but not the files, so the job makes them, in one or two seconds each.

exploration/speed/results/inner_shells.json has the comparison for 70 elements. For the others the shipped files are as good (0.1 to 0.3 %), or a dataset with
more electrons does not help (V, Cr, Mn, Fe, Ni: 0.5 to 0.9 %)."""

from ..files import data

INNER = {'Li': 3, 'Be': 4, 'Ga': 13}  # element: electrons that are not frozen
SHIPPED = {'Li': 1, 'Be': 2, 'Ga': 3}  # and those of the datasets that come with GPAW

SCRIPT = """
# ---- PAW datasets: the ones that come with GPAW freeze an outer shell of {names}, which makes lattices up to 1.6 % too large.
# These keep it, made with GPAW's own recipes for the number of electrons given here.
INNER = {inner!r}


def inner_shells(folder='datasets'):
    import argparse
    import contextlib

    from gpaw import setup_paths
    from gpaw.atom import generator2
    from gpaw.mpi import broadcast_exception
    from gpaw.xc import XC as functional

    name, home = functional(XC).get_setup_name(), os.getcwd()
    with broadcast_exception(world):
        if world.rank == 0:
            os.makedirs(folder, exist_ok=True)
            os.chdir(folder)
            try:
                for element, electrons in INNER.items():
                    if os.path.exists(f'{{element}}.{{electrons}}.{{name}}'):
                        continue
                    parser = argparse.ArgumentParser()
                    generator2.CLICommand.add_arguments(parser)
                    words = [element, '-w', '-f', name, '-e', str(electrons), '-t', str(electrons)]
                    if '--scalar-relativistic' in parser.format_help():      # newer versions always are
                        words.append('--scalar-relativistic')
                    with open(f'{{element}}.txt', 'w') as log, contextlib.redirect_stdout(log):
                        generator2.main(parser.parse_args(words))
            finally:
                os.chdir(home)
    setup_paths.insert(0, os.path.abspath(folder))


inner_shells()
"""

FOUND = """from gpaw import setup_paths

setup_paths.insert(0, os.path.abspath('datasets'))                 # where calc.py put its PAW datasets
"""


def chosen(elements, f):
    """{element: electrons} for the elements of a job that need it. f: the functional; GLLB-SC works with its own files only."""
    if f.get('gpaw') == 'GLLBSC':
        return {}
    return {e: INNER[e] for e in sorted(elements) if e in INNER}


def valence(f):
    """{element: electrons that are not frozen} for a job with the functional f."""
    return {**data('valence'), **(SHIPPED if f.get('gpaw') == 'GLLBSC' else {})}


def script(inner):
    return SCRIPT.format(names=' and '.join(inner), inner=inner)
