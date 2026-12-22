"""Takes the dielectric constant and the Born charges out of the dynamical matrix at Gamma, so that q2r.x writes plain force constants.
The long-range electric part is put back by phonopy when the vibrations are interpolated. Written by DFT Studio."""
import glob
import re

for name in glob.glob('studio.dyn*'):
    with open(name) as f:
        text = f.read()
    a = text.find('Dielectric Tensor:')
    b = text.find('Diagonalizing the dynamical matrix')
    if 0 < a < b:
        text = text[:text.rfind('\n', 0, a) + 1] + text[text.rfind('\n', 0, b) + 1:]
    with open(name.replace('studio.dyn', 'plain.dyn'), 'w') as f:
        f.write(text)
print('done')
