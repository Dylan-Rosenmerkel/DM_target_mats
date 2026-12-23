"""Write cutoffs.json: the plane-wave cutoff that each PseudoDojo pseudopotential needs (PBE, standard accuracy, scalar-relativistic).

    python data/make_cutoffs.py          needs the files from the button "Get pseudopotentials" in Settings; about a minute

The measure is that of Rappe, Rabe, Kaxiras and Joannopoulos (Phys. Rev. B 41, 1227 (1990)): the kinetic energy of the free atom's electrons
that plane waves above the cutoff would carry. Its size is that of the error of the total energy: hexagonal BN at 60 Ry lies 0.07 eV per
nitrogen atom above the value at 80 Ry, and this measure gives 0.08 eV.

Each element gets two numbers, in Ry: where the error falls to 0.1 eV per atom (most of it cancels in energy differences) and to 0.01 eV.
"""

import json
import pathlib
import re
import sys

import numpy as np
from scipy.special import spherical_jn

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from studio import pseudofiles  # noqa: E402

LEVELS = (0.1, 0.01)  # eV per atom
HARTREE = 27.2114
Q = np.linspace(0, 16, 641)  # wave vectors in 1/bohr: up to 256 Ry


def missing(path):
    """Kinetic energy (eV per atom) above every cutoff Q^2 (Ry)."""
    text = path.read_text()

    def field(name):
        return np.array(re.search(rf'<{name}[^>]*>(.*?)</{name}>', text, re.S)[1].split(), float)

    r, dr = field('PP_R'), field('PP_RAB')
    x = np.clip((r / r[-1] - 0.7) / 0.3, 0, 1)
    fade = (
        np.cos(np.pi * x / 2) ** 2
    )  # the mesh ends before the outermost orbitals do; a sharp end would look like high energies
    out = np.zeros_like(Q)
    for head, body in re.findall(r'<PP_CHI\.\d+\s([^>]*)>(.*?)</PP_CHI\.\d+>', text, re.S):
        a = dict(re.findall(r'(\w+)\s*=\s*"\s*([^"]*?)\s*"', head))
        n = float(a.get('occupation') or 0)
        if n <= 0:
            continue
        orbital = np.array(body.split(), float) * fade * r * dr
        wave = np.sqrt(2 / np.pi) * np.array([orbital @ spherical_jn(int(a['l']), q * r) for q in Q])
        energy = np.cumsum(Q**4 / 2 * wave**2) * (Q[1] - Q[0])
        out += n * HARTREE * (energy[-1] - energy)
    return out


def main():
    table = {}
    for path in sorted(pathlib.Path(pseudofiles.folder()).glob('*_dojo_SR.upf')):
        left = missing(path)
        table[path.name.split('_')[0]] = [int(np.ceil(Q[np.argmax(left < x)] ** 2)) for x in LEVELS]
    if not table:
        sys.exit('No pseudopotentials found. Get them in Settings first.')
    lines = ',\n'.join(f' {json.dumps(k)}: {json.dumps(v)}' for k, v in table.items())
    (HERE / 'cutoffs.json').write_text('{\n' + lines + '\n}\n')
    print(len(table), 'elements')


if __name__ == '__main__':
    main()
