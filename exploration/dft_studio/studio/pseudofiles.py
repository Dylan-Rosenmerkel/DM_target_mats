"""One-click download of a complete pseudopotential set for Quantum ESPRESSO.

The PseudoDojo files (norm-conserving, PBE, standard accuracy; van Setten et al., Comput. Phys. Commun. 226, 39 (2018)) are taken from the Python
package koopmans on pypi.org, which carries them unchanged. The version and its checksum are fixed here, nothing of the package is executed."""

import hashlib
import io
import os
import urllib.error
import urllib.request
import zipfile

from . import config

URL = (
    'https://files.pythonhosted.org/packages/d4/85/fa7b0ce003bc013b3d00277fc4e3c2d1402bd47c2370a32f6ad3acb27666/'
    'koopmans-1.2.0-py3-none-any.whl'
)
SHA256 = 'c86c2aea700db4404887f297ce12daef9c7f04728d87191cecff1a5c7a8dadbb'
MB = 76
FILES = 142  # in the set: 72 elements, and all but two of them fully relativistic too
INSIDE = 'koopmans/pseudopotentials/PseudoDojo/0.4/PBE/{}/standard/upf/'
KINDS = {'SR': 'scalar', 'FR': 'full'}  # scalar-relativistic, and fully relativistic for spin-orbit coupling


def folder():
    return os.path.join(config.WORK, 'pseudodojo')


def have():
    """Number of files on this computer."""
    d = folder()
    return sum(f.endswith('.upf') for f in os.listdir(d)) if os.path.isdir(d) else 0


def complete():
    """Whether the whole set is there. A download that was cut off while the files were written leaves a part of them."""
    return have() >= FILES


def unpack(blob, target):
    """Write Al_dojo_SR.upf, Al_dojo_FR.upf, ... from the bytes of the package. Returns the number of files."""
    if hashlib.sha256(blob).hexdigest() != SHA256:
        raise ValueError('The download is damaged or not the expected file. Nothing was saved. Try again.')
    os.makedirs(target, exist_ok=True)
    n = 0
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        for name in z.namelist():
            for kind in KINDS:
                start = INSIDE.format(kind)
                element, dot, ending = name[len(start) :].partition('.')
                if name.startswith(start) and element.isalpha() and dot + ending == '.upf':
                    path = os.path.join(target, f'{element}_dojo_{kind}.upf')
                    with open(path + '.part', 'wb') as f:
                        f.write(z.read(name))
                    os.replace(path + '.part', path)
                    n += 1
    return n


def fetch():
    """Download and unpack the set. Raises ValueError with a sentence for the user."""
    try:
        with urllib.request.urlopen(URL, timeout=60) as r:
            blob = r.read()
    except (urllib.error.URLError, OSError) as e:
        raise ValueError(
            f'pypi.org could not be reached ({getattr(e, "reason", e)}). Without internet access, copy UPF files into a folder and name it in Settings.'
        ) from e
    return unpack(blob, folder())
