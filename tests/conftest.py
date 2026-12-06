import shutil
import sys
import uuid
from pathlib import Path

import pytest

SRC = Path(__file__).resolve().parents[1] / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

_PROJECT_ROOT = Path(__file__).resolve().parents[1]
_TMP_ROOT = _PROJECT_ROOT / ".pytest_tmp_local"


@pytest.fixture
def tmp_path():
    """Sandbox-safe replacement for pytest's builtin tmp_path.

    Two environment constraints make the builtin fixture unusable here:
    (1) the tmp_path_factory enumerates and deletes directories created by
    *previous* pytest processes, and cross-process directory deletion is
    blocked; (2) writes inside directories created with tempfile.mkdtemp
    are denied. This fixture therefore creates a uniquely named directory
    with a plain mkdir and removes it in the same process.
    """
    _TMP_ROOT.mkdir(parents=True, exist_ok=True)
    path = _TMP_ROOT / uuid.uuid4().hex[:12]
    path.mkdir(parents=True, exist_ok=False)
    yield path
    shutil.rmtree(path, ignore_errors=True)
