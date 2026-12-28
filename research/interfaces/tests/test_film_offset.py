import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
import film_offset as F


def test_shared_atom_and_neutral_stack():
    assert F.shared('GaP', 'InP') == ('P', 'Ga', 'In') and F.shared('GaP', 'GaAs') == ('Ga', 'P', 'As')
    val = dict(Al=3, Ga=3, In=3, P=5, As=5, Sb=5)
    for A, B in (('GaP', 'InP'), ('GaP', 'GaAs'), ('AlSb', 'InSb'), ('AlSb', 'GaSb')):
        c, sym, frac = F.cell(A, B, 5.469, 5.6, 6.2)
        assert len(sym) == 16 and sum(val[s] for s in sym) == 4 * 16                             # two electrons in each of the 32 bonds
        assert sym[0] == sym[8] == F.shared(A, B)[0] and abs(c[2][2] - 2 * (5.6 + 6.2)) < 1e-9   # shared planes at both contacts


def test_top_finds_the_threefold_level_with_an_s_level_on_either_side():
    assert abs(F.top([-3.0, -3.0, 0.0, 0.0, 0.0, 0.5, 2.0])) < 1e-9 and abs(F.top([-3.0, -3.0, -0.2, 0.0, 0.0, 0.0, 2.0])) < 1e-9


def test_relaxation_goes_on_from_the_last_step_after_a_reset(tmp_path):
    ideal = [(0.0, 0.0, 0.0), (0.5, 0.5, 0.25)]; wd = str(tmp_path); out = tmp_path / 'sl.out'
    assert F.start_positions(wd, ideal) == ideal                                                 # first start
    out.write_text('!\nATOMIC_POSITIONS (crystal)\nGa 0.0 0.0 0.01\nAs 0.5 0.5 0.26\n\n')
    assert F.start_positions(wd, ideal) == [(0.0, 0.0, 0.01), (0.5, 0.5, 0.26)]                  # cut off after one step
    out.write_text('iteration 1')
    assert [tuple(q) for q in F.start_positions(wd, ideal)] == [(0.0, 0.0, 0.01), (0.5, 0.5, 0.26)]      # cut off again before a new step
