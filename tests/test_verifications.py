"""The checks of verifications/ give the stored output."""
import subprocess, sys
from pathlib import Path

import pytest

DIR = Path(__file__).resolve().parents[1] / "verifications"


@pytest.mark.parametrize("name", ["corollary2", "ties"])
def test_verification_output(name):
    out = subprocess.run([sys.executable, DIR / f"{name}.py"], check=True, capture_output=True, text=True).stdout
    assert out == (DIR / f"{name}.txt").read_text()
