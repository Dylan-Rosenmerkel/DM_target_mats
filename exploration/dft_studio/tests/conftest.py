"""Shared fixtures. The work folder is a temporary one, so tests never touch real runs."""

import os
import sys
import tempfile

import pytest

os.environ['DFT_STUDIO_DIR'] = tempfile.mkdtemp(prefix='dft_studio_test_')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, '..'), os.path.join(HERE, '..', '..', '..', 'src')]

from ase.build import bulk, molecule  # noqa: E402


@pytest.fixture
def si():
    return bulk('Si', 'diamond', a=5.431)


@pytest.fixture
def gaas():
    return bulk('GaAs', 'zincblende', a=5.653)


@pytest.fixture
def alas():
    return bulk('AlAs', 'zincblende', a=5.661)


@pytest.fixture
def benzene():
    at = molecule('C6H6')
    at.center(vacuum=4)
    at.pbc = True
    return at


@pytest.fixture
def work(tmp_path, monkeypatch):
    """A fresh, empty work folder for one test."""
    from studio import config

    monkeypatch.setattr(config, 'WORK', str(tmp_path))
    monkeypatch.setattr(config, 'JOBS', str(tmp_path / 'jobs'))
    monkeypatch.setattr(config, 'USER', str(tmp_path / 'user_materials'))
    monkeypatch.setattr(config, 'CONFIG', str(tmp_path / 'config.json'))
    return tmp_path
