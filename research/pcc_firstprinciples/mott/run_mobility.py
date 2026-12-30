"""Minority-hole mobility (transport/hole_mobility.py) with the calculated donor statistics installed.
Usage: python mott/run_mobility.py donor_mott.json _mott   -> results/hole_mobility_fp_mott.json"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', 'transport'))
import install  # noqa: E402
import hole_mobility as hm  # noqa: E402

name, tag = sys.argv[1], sys.argv[2]
install.install(hm.cm, name)
sys.argv = [sys.argv[0], '--phonon', os.path.join(HERE, '..', 'transport', 'phonon_gwsqp360k20_f1.json'), '--tag', tag]
hm.main()
