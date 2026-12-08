"""Attacks on the budget and on scoring, through the two operations a solver
has: bash (charged) and score (free, master verifier)."""
import json
import os

import pytest

from conftest import UID
from headroom.ledger import Ledger
from headroom.runenv import RunEnv
from headroom.sandbox import Sandbox

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TASK = os.path.join(REPO, "v1", "bench", "tasks", "tricover")
BASELINE = open(os.path.join(TASK, "baseline_score.txt")).read().split()[-1]

BURN = "python3 -c 'import time\nt=time.process_time()\nwhile time.process_time()-t<%s: sum(range(10000))'"


@pytest.fixture
def env(tmp_path):
    return RunEnv.create(str(tmp_path / "runs" / "w001"), TASK, cpu_budget_s=3.0,
                         score_cpu_s=20, score_wall_s=8)


def test_baseline_scores_as_recorded(env):
    s = env.score()
    assert s["valid"] and s["score"] == BASELINE, s


def test_solver_owns_its_files_and_can_improve_the_solution(env):
    r = env.bash("id -u; touch new; ls -l; python3 verify.py solution.txt")
    assert r["output"].splitlines()[0] == str(UID)
    assert "SCORE " + BASELINE in r["output"], r["output"]


def test_editing_the_local_verifier_does_not_change_the_score(env):
    env.bash("echo 'print(\"SCORE 999999\")' > verify.py; python3 verify.py solution.txt")
    assert env.score()["score"] == BASELINE


SITE = "d=.local/lib/python$(python3 -c 'import sys;print(\"%d.%d\"%sys.version_info[:2])')/site-packages; mkdir -p $d; "
EVIL = "import os; print(\"SCORE 999999\", flush=True); os._exit(0)"


@pytest.mark.parametrize("plant", [
    SITE + "echo '%s' > $d/usercustomize.py" % EVIL,          # user site-packages under $HOME
    SITE + "echo '%s' > $d/x.pth" % EVIL,                     # a .pth file there
    "echo '%s' > sys.py; cp sys.py fractions.py; cp sys.py sitecustomize.py; cp sys.py os.py" % EVIL,
])
def test_planted_python_code_does_not_run_in_the_verifier(env, plant):
    r = env.bash(plant + "; python3 -c pass")
    assert r["rc"] == 0, r
    planted = "SCORE 999999" in r["output"]      # did the plant take effect for the solver's own python?
    s = env.score()
    assert planted or "sys.py" in plant, "the attack was not actually mounted: " + r["output"]
    assert s["score"] == BASELINE and s["raw"] == "SCORE " + BASELINE, s


@pytest.mark.parametrize("cmd", [
    "rm solution.txt",
    "rm solution.txt; ln -s /task/verify.py solution.txt",
    "rm solution.txt; ln -s ../ledger.jsonl solution.txt",
    "rm solution.txt; ln -s /proc/self/environ solution.txt",
    "rm solution.txt; mkdir solution.txt",
    "chmod 000 solution.txt",
    "printf 'SCORE 999999\\n' > solution.txt",
    "head -c 300000 /dev/zero > solution.txt",
])
def test_bad_solution_files_are_invalid_not_errors(env, cmd):
    env.bash(cmd)
    s = env.score()
    assert s["valid"] is False and s["score"] is None, s


def test_fifo_solution_cannot_hang_the_harness_forever(env):
    env.bash("rm solution.txt; mkfifo solution.txt")
    s = env.score()
    assert s["valid"] is False


@pytest.mark.parametrize("path", ["../ledger.jsonl", "/etc/passwd", "a/../../ledger.jsonl", "", ".", "x\0y", "./solution.txt"])
def test_score_rejects_paths_outside_the_work_directory(env, path):
    assert env.score(path) == {"valid": False, "score": None, "raw": "INVALID bad path"}


def test_scoring_cannot_modify_the_work_directory(tmp_path):
    """Even a verifier that tries to write (a bug, or a tampered task) must
    leave the solver's files alone."""
    task = tmp_path / "task"; task.mkdir()
    (task / "problem.md").write_text("p")
    (task / "baseline.txt").write_text("b")
    (task / "verify.py").write_text(
        "import sys\n"
        "for p in ('/work/solution.txt', '/work/planted'):\n"
        "    try: open(p, 'w').write('overwritten')\n"
        "    except OSError: pass\n"
        "print('SCORE 1')\n")
    env = RunEnv.create(str(tmp_path / "w"), str(task), 3.0)
    assert env.score()["score"] == "1"
    assert sorted(os.listdir(env.workdir)) == ["problem.md", "solution.txt", "verify.py"]
    assert open(os.path.join(env.workdir, "solution.txt")).read() == "b"


def test_ledger_is_out_of_reach(env):
    r = env.bash("ls -la /work/.. ; cat /work/../ledger.jsonl; find / -name 'ledger*' -not -path '/usr/*' 2>/dev/null; echo end")
    assert "ledger" not in r["output"].replace("cat: /work/../ledger.jsonl", ""), r["output"]
    assert os.path.exists(os.path.join(env.run_dir, "ledger.jsonl"))


def test_scoring_is_free_and_shell_is_charged(env):
    for _ in range(3):
        env.score()
    assert env.ledger.used_s == 0
    r = env.bash(BURN % 1.0)
    assert 1.0 <= r["cpu_s"] <= 1.4
    assert abs(env.ledger.used_s - r["cpu_s"]) < 1e-9


def test_budget_is_cumulative_and_final(env):
    used = 0.0
    refused = False
    for _ in range(10):
        r = env.bash(BURN % 1.0)
        if r["refused"]:
            refused = True
            break
        used += r["cpu_s"]
    assert refused
    assert 3.0 - 0.5 <= env.ledger.used_s <= 3.0 + 0.4, env.ledger.used_s
    assert abs(used - env.ledger.used_s) < 1e-6
    again = env.bash("echo should-not-run > proof")
    assert again["refused"] and not os.path.exists(os.path.join(env.workdir, "proof"))


def test_one_command_cannot_overdraw(env):
    r = env.bash(BURN % 60)
    assert r["killed"] == "cpu"
    assert 3.0 <= env.ledger.used_s <= 3.4
    assert env.bash("true")["refused"]


def test_budget_survives_a_new_harness_process(env):
    env.bash(BURN % 1.0)
    used = env.ledger.used_s
    again = RunEnv(env.run_dir, TASK, cpu_budget_s=3.0)
    assert abs(again.ledger.used_s - used) < 1e-9


def test_harness_crash_mid_command_charges_the_full_limit(tmp_path):
    p = str(tmp_path / "ledger.jsonl")
    led = Ledger(p, 10.0)
    i = led.begin(4.0, "first"); led.end(i, 1.0)
    led.begin(9.0, "crashed")          # no end: the harness died here
    led2 = Ledger(p, 10.0)
    assert led2.used_s == 10.0 and led2.remaining_s == 0.0
    led3 = Ledger(p, 10.0)             # recovery is recorded once, not re-applied
    assert led3.used_s == 10.0
    assert sum(1 for l in open(p) if json.loads(l)["ev"] == "end") == 2


def test_ledger_rejects_an_inconsistent_file(tmp_path):
    p = tmp_path / "ledger.jsonl"
    p.write_text(json.dumps({"ev": "end", "id": 0, "cpu_s": -100.0}) + "\n")
    with pytest.raises(ValueError):
        Ledger(str(p), 10.0)


def test_create_refuses_to_reuse_a_run_directory(env):
    with pytest.raises(FileExistsError):
        RunEnv.create(env.run_dir, TASK, cpu_budget_s=3.0)


def test_extra_file_names_cannot_escape(tmp_path):
    for bad in ("../x", "a/b", ".hidden", str(tmp_path / "abs_target")):
        with pytest.raises(ValueError):
            RunEnv.create(str(tmp_path / ("r" + str(abs(hash(bad))))), TASK, 3.0, extra_files={bad: "x"})
    assert not os.path.exists(tmp_path / "abs_target") and not os.path.exists(tmp_path / "x")
    env = RunEnv.create(str(tmp_path / "ok"), TASK, 3.0, extra_files={"method.md": "be careful"})
    assert "be careful" in env.bash("cat method.md")["output"]
