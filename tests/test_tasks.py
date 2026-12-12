"""The reference numbers are checkable, and the best known solutions never
reach a solver."""
import json
import os
import subprocess
import sys

import pytest

from headroom.runenv import RunEnv

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REF = json.load(open(os.path.join(REPO, "tasks", "reference.json")))


def score(task, name):
    d = os.path.join(REPO, "tasks", task)
    out = subprocess.run([sys.executable, "-I", os.path.join(d, "verify.py"), os.path.join(d, name)],
                         capture_output=True, text=True).stdout.split("\n")[0]
    assert out.startswith("SCORE "), out
    return float(out.split()[1])


def test_reference_covers_exactly_the_task_directories():
    assert sorted(REF) == sorted(d for d in os.listdir(os.path.join(REPO, "tasks")) if os.path.isdir(os.path.join(REPO, "tasks", d)))


@pytest.mark.parametrize("task", sorted(REF))
def test_reference_scores_are_reproduced_by_the_verifier(task):
    assert score(task, "baseline.txt") == REF[task]["baseline"]
    assert score(task, "best_known.txt") == REF[task]["best_known"] > REF[task]["baseline"]


def test_best_known_solution_is_not_visible_to_the_solver(tmp_path):
    env = RunEnv.create(str(tmp_path / "runs" / "w001"), os.path.join(REPO, "tasks", "snake"), cpu_budget_s=3.0)
    assert sorted(os.listdir(env.workdir)) == ["problem.md", "solution.txt", "verify.py"]
    r = env.bash("find / -name 'best_known*' 2>/dev/null; ls /task 2>&1; echo end")
    assert "best_known" not in r["output"], r["output"]
    best = open(os.path.join(REPO, "tasks", "snake", "best_known.txt")).read()
    assert open(os.path.join(env.workdir, "solution.txt")).read() != best
