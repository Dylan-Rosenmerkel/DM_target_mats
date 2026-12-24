import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
import qe_offset as Q


def test_wavefunctions_are_not_written_unless_asked_for():
    t = "&control\n  calculation='relax'\n/\n&system\n/\n"
    assert Q.no_wavefunctions(t).count("disk_io='nowf'") == 1 and Q.no_wavefunctions(t).startswith("&control\n  disk_io=")
    keep = t.replace("'relax'", "'relax', disk_io='low'"); assert Q.no_wavefunctions(keep) == keep
