"""Pseudopotential files for tests, made from the scalar-relativistic silicon file of this repository: one with an exaggerated spin-orbit coupling, one
with a density of inner electrons. No material: they only have to be read and used in the same way by our program and by Quantum ESPRESSO."""

import os
import re

import numpy as np

SOURCE = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    '..',
    '..',
    '..',
    'dft',
    'Si_epw',
    'pseudo',
    'Si_ONCV_PBE-1.0.upf',
)


def _table(tag, x, more=''):
    rows = [' '.join(f'{v:.12E}' for v in x[i : i + 4]) for i in range(0, len(x), 4)]
    return f'<{tag} type="real" size="{len(x)}" columns="4"{more}>\n' + '\n'.join(rows) + f'\n</{tag}>\n'


def _numbers(text, tag):
    return np.array(re.search(rf'<{tag}[\s>][^>]*?>?([^<>]*)</{tag}>', text, re.S)[1].split(), float)


def write(path, coupling=None, core=False):
    """coupling x: the projectors of the p states with total angular momentum 3/2 get the strength 1 + x and those with 1/2 the strength 1 - 2x, so
    that their average stays what it was. core: with a smooth density of inner electrons."""
    with open(SOURCE, encoding='utf-8') as f:
        text = f.read()
    r = _numbers(text, 'PP_R')
    if core:
        n = 0.4 * np.exp(-((r / 0.9) ** 2))
        text = text.replace('core_correction="F"', 'core_correction="T"')
        text = text.replace('</PP_MESH>\n', '</PP_MESH>\n' + _table('PP_NLCC', n))
    if coupling is not None:
        D = _numbers(text, 'PP_DIJ').reshape(4, 4)
        beta = re.findall(r'<PP_BETA\.(\d)\s(.*?)>(.*?)</PP_BETA\.\1>', text, re.S)
        states = []  # number of the projector, j, factor on its strength
        for i, (_, head, _) in enumerate(beta):
            l = int(re.search(r'angular_momentum="\s*(\d)', head)[1])
            states += [(i, 0.5, 1.0)] if l == 0 else [(i, 0.5, 1 - 2 * coupling), (i, 1.5, 1 + coupling)]
        new = np.array([[D[a, b] * w if j == k else 0 for b, k, _ in states] for a, j, w in states])
        parts = [
            f'<PP_BETA.{n} '
            + re.sub(r'\bindex="\d+"', f'index="{n}"', beta[i][1])
            + f'>{beta[i][2]}</PP_BETA.{n}>\n'
            for n, (i, _, _) in enumerate(states, 1)
        ]
        a, b = text.index('<PP_NONLOCAL>'), text.index('</PP_NONLOCAL>')
        text = text[:a] + '<PP_NONLOCAL>\n' + ''.join(parts) + _table('PP_DIJ', new.ravel()) + text[b:]
        orbit = ''.join(
            f'<PP_RELBETA.{n} index="{n}" lll="{int(i > 1)}" jjj="{j}"/>\n'
            for n, (i, j, _) in enumerate(states, 1)
        )
        text = text.replace('</UPF>', f'<PP_SPIN_ORB>\n{orbit}</PP_SPIN_ORB>\n</UPF>')
        text = text.replace('has_so="F"', 'has_so="T"').replace(
            'number_of_proj="4"', f'number_of_proj="{len(states)}"'
        )
        text = text.replace('relativistic="scalar"', 'relativistic="full"')
    with open(path, 'w', encoding='utf-8') as f:
        f.write(text)
    return str(path)
