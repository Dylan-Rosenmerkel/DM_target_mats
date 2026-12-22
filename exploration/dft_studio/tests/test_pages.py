"""Every page in a real browser. Needs node with Playwright; skipped where they are missing."""

import os
import shutil
import subprocess

import pytest

from test_server import base  # noqa: F401  (the fixture that starts a server)

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pages.cjs')


def test_every_page_opens(base):  # noqa: F811
    node = shutil.which('node')
    if not node or subprocess.run([node, '-e', "require('playwright')"], capture_output=True).returncode:
        pytest.skip('needs node with playwright')
    r = subprocess.run([node, SCRIPT, base], capture_output=True, text=True, timeout=900)
    assert r.returncode == 0, r.stdout + r.stderr
