"""Every page in a real browser. Needs node with Playwright; skipped where they are missing."""

import os
import shutil
import subprocess

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, '..', '..', '..', 'dft', 'SrSn2As2', 'runs')


def browse(script, *args):
    node = shutil.which('node')
    if not node or subprocess.run([node, '-e', "require('playwright')"], capture_output=True).returncode:
        pytest.skip('needs node with playwright')
    r = subprocess.run([node, os.path.join(HERE, script), *args], capture_output=True, text=True, timeout=900)
    assert r.returncode == 0, r.stdout + r.stderr


def test_every_page_opens(base):
    browse('pages.cjs', base)


def test_small_functions_of_the_pages(base):
    browse('units.cjs', base)


def test_what_was_chosen_is_what_is_calculated(base):
    browse('choices.cjs', base)


def test_bodies_under_the_mouse(base):
    browse('bodies.cjs', base)


def test_list_next_to_the_page(base):
    browse('frame.cjs', base)


def test_first_page_and_element_filter(base):
    browse('home.cjs', base)


def test_the_way_of_a_newcomer(base):
    browse('newcomer.cjs', base)


def test_own_entries_come_and_go(base):
    browse('own.cjs', base)


def test_results_from_elsewhere(base):
    browse('open.cjs', base, *(os.path.join(RUNS, f) for f in ('scf_soc.in', 'scf_soc.out', 'fine_soc.out')))


def test_work_is_kept(base):
    browse('keep.cjs', base)
