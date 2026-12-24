import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
import boron_films as B


def test_arsenic_share_reaches_the_target():
    ev = dict(GaAs=-0.7, InAs=-0.5, GaSb=0.0, InSb=0.1); y = B.arsenic(ev, 0.4, -0.1)
    assert abs(B.quaternary(ev, 0.4, y) + 0.1) < 1e-12 and 0 < y < 1


def test_volume_shift_brings_the_film_steps_to_the_literature():
    s = B.steps(); off = [abs(s[k] - (B.VBO[k[1]] - B.VBO[k[0]])) for k in (('GaAs', 'InAs'), ('GaAs', 'GaSb'), ('InAs', 'InSb'), ('AlSb', 'GaSb'), ('AlSb', 'InSb'), ('GaP', 'GaAs'))]
    assert max(off) < 0.11 and abs(sum(d for _, d in B.routes(s, 'GaSb', 'InSb')) / 2) < 0.1
