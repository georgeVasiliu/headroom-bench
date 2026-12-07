import os
import secrets
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from headroom.cgroup import _hierarchies  # noqa: E402
from headroom.sandbox import Sandbox  # noqa: E402

UID = 61234


@pytest.fixture(scope="session", autouse=True)
def _must_be_root():
    # A skipped sandbox test proves nothing, so refuse to skip.
    if os.geteuid() != 0 or not sys.platform.startswith("linux"):
        pytest.exit("these tests must run as root on Linux (sudo python -m pytest)", returncode=3)


def _modes():
    v1, v2 = _hierarchies()
    modes = []
    if "cpuacct" in v1:
        modes.append("v1")
    if v2:
        modes.append("v2")
    return modes


@pytest.fixture(params=_modes())
def sb(request):
    """A sandbox on each CPU-accounting backend this machine has."""
    return Sandbox(cgroup_force=request.param)


@pytest.fixture
def work(tmp_path):
    d = tmp_path / "run" / "work"
    d.mkdir(parents=True)
    os.chown(d, UID, UID)
    return str(d)


@pytest.fixture
def token():
    return "CANARY" + secrets.token_hex(16)


def py(sb, work, code, cpu_s=30, wall_s=60, **kw):
    return sb.run(["python3", "-c", code], work, cpu_s=cpu_s, wall_s=wall_s, **kw)


def sh(sb, work, cmd, cpu_s=30, wall_s=60, **kw):
    return sb.run(["/bin/bash", "-c", cmd], work, cpu_s=cpu_s, wall_s=wall_s, **kw)


def controller_available(mode, name):
    """Does this machine offer the memory/pids controller on the hierarchy
    the sandbox will use in this mode? Derived from the kernel's own files,
    not from the harness."""
    v1, v2 = _hierarchies()
    if mode == "v1":
        return name in v1
    try:
        return name in open(os.path.join(v2, "cgroup.subtree_control")).read().split()
    except OSError:
        return False
