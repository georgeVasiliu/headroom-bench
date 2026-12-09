"""The scored quantity: the best valid solution.txt seen at any checkpoint.
Attacks try to raise it without owning a better solution, or to lose it."""
import os

import pytest

from headroom import runenv
from headroom.runenv import RunEnv
from test_agent import BASELINE, TASK, better_solution, call, say, solve

# A toy task whose score is the number written in the file.
TOY_VERIFY = ("import sys\n"
              "t = open(sys.argv[1]).read().strip()\n"
              "print('SCORE ' + t if t.replace('.', '', 1).isdigit() or t == 'nan' else 'INVALID')\n")


@pytest.fixture
def env(tmp_path):
    return RunEnv.create(str(tmp_path / "runs" / "w001"), TASK, cpu_budget_s=3.0, score_wall_s=8)


@pytest.fixture
def toy(tmp_path):
    d = tmp_path / "toy"
    d.mkdir()
    (d / "verify.py").write_text(TOY_VERIFY)
    (d / "problem.md").write_text("toy")
    (d / "baseline.txt").write_text("5\n")
    return RunEnv.create(str(tmp_path / "runs" / "t001"), str(d), cpu_budget_s=3.0, score_wall_s=8)


def put(env, text):
    assert env.write_file("solution.txt", text)["ok"]
    return env.checkpoint()


def kept(env):
    return open(os.path.join(env.run_dir, "best_solution.txt")).read()


def test_first_checkpoint_is_the_baseline(env):
    assert env.best is None
    assert env.checkpoint()["score"] == BASELINE
    assert kept(env) == open(os.path.join(TASK, "baseline.txt")).read()


def test_best_survives_worse_invalid_and_missing_files(env):
    content, _ = better_solution()
    base = open(os.path.join(TASK, "baseline.txt")).read()
    env.checkpoint()
    best = put(env, content)["score"]
    assert float(best) > float(BASELINE)
    for spoil in (base, "SCORE 999999\n", ""):
        assert put(env, spoil)["score"] == best
    env.bash("rm solution.txt")
    assert env.checkpoint()["score"] == best
    assert kept(env) == content
    assert not os.path.exists(os.path.join(env.run_dir, "candidate.txt"))


@pytest.mark.parametrize("values,best", [
    (["9", "10"], "10"),                       # numeric, not alphabetical
    (["10", "9"], "10"),
    (["5.25", "5.5", "5.375"], "5.5"),
    (["100000000000000000", "100000000000000001"], "100000000000000001"),   # beyond float precision
    (["100000000000000001", "100000000000000000"], "100000000000000001"),
    (["7", "nan"], "7"),
    (["nan", "7"], "7"),
    (["junk", "0"], "5"),                      # nothing beats the baseline of 5
])
def test_scores_are_compared_as_exact_numbers(toy, values, best):
    toy.checkpoint()
    for v in values:
        put(toy, v + "\n")
    assert toy.best["score"] == best
    assert kept(toy).strip() == best


@pytest.mark.parametrize("where", ["outside", "inside"])
def test_a_symlink_is_never_followed(toy, tmp_path, where):
    """solution.txt pointing at a better file must not count: the harness
    reads it on the host, where a link could lead anywhere."""
    toy.checkpoint()
    if where == "outside":
        target = tmp_path / "elsewhere.txt"
        target.write_text("999\n")
        os.chmod(target, 0o644)
        os.unlink(os.path.join(toy.workdir, "solution.txt"))
        os.symlink(str(target), os.path.join(toy.workdir, "solution.txt"))
    else:
        r = toy.bash("echo 999 > other.txt; rm solution.txt; ln -s other.txt solution.txt; cat solution.txt")
        assert "999" in r["output"]
    assert toy.checkpoint()["score"] == "5" and kept(toy) == "5\n"


@pytest.mark.parametrize("cmd", ["rm solution.txt; mkfifo solution.txt", "rm solution.txt; mkdir solution.txt",
                                 "rm solution.txt; mkdir solution.txt; echo 999 > solution.txt/solution.txt"])
def test_special_files_are_skipped_without_hanging(toy, cmd):
    toy.checkpoint()
    toy.bash(cmd)
    assert toy.checkpoint()["score"] == "5"


def test_oversized_file_is_skipped(toy, monkeypatch):
    toy.checkpoint()
    monkeypatch.setattr(runenv, "MAX_SOLUTION_BYTES", 8)
    assert put(toy, "0000000099\n")["score"] == "5"        # valid and better, but 11 bytes
    assert put(toy, "99\n")["score"] == "99"


def test_unchanged_file_is_not_scored_again(toy):
    toy.checkpoint()
    runs = []
    real = toy.sandbox.run
    toy.sandbox.run = lambda *a, **k: runs.append(a) or real(*a, **k)
    toy.checkpoint(); toy.checkpoint()
    assert runs == []


def test_kept_copy_is_out_of_the_solvers_reach(toy):
    put(toy, "6\n")
    r = toy.bash("find / -name best_solution.txt -o -name candidate.txt 2>/dev/null; echo 999 > ../best_solution.txt; echo done")
    assert "best_solution" not in r["output"].replace("../best_solution.txt", "")
    assert kept(toy) == "6\n" and toy.checkpoint()["score"] == "6"


def test_what_is_kept_is_what_was_scored(env):
    content, _ = better_solution()
    best = put(env, content)
    put(env, "garbage\n")
    assert env.write_file("check.txt", kept(env))["ok"]
    assert env.score("check.txt")["score"] == best["score"]


# ---- through the solver loop ----------------------------------------------
def test_run_reports_the_best_checkpoint_not_only_the_final_file(env):
    content, _ = better_solution()
    result, _ = solve(env, [call("write_file", path="solution.txt", content=content),
                            call("write_file", path="solution.txt", content="ruined\n"), say("done")])
    assert result["valid"] is False and result["score"] is None
    assert result["best_score"] == env.best["score"] and float(result["best_score"]) > float(BASELINE)


def test_baseline_counts_even_if_the_first_turn_ruins_it(env):
    result, _ = solve(env, [call("write_file", path="solution.txt", content="ruined\n"), say("done")])
    assert result["valid"] is False and result["best_score"] == BASELINE


def test_improvement_in_the_last_turn_before_the_tokens_run_out_counts(env):
    content, _ = better_solution()
    result, _ = solve(env, [(call("write_file", path="solution.txt", content=content), 100, 20),
                            (call("score"), 3000, 3000)], token_budget=6000)
    assert result["status"] == "tokens"
    assert float(result["best_score"]) > float(BASELINE)


def test_a_file_changed_and_restored_within_one_turn_does_not_count(env):
    """Checkpoints are at turn ends only; this pins that rule down."""
    content, _ = better_solution()
    base = open(os.path.join(TASK, "baseline.txt")).read()
    msg = call("write_file", path="solution.txt", content=content)
    msg["tool_calls"].append(call("write_file", _id="c2", path="solution.txt", content=base)["tool_calls"][0])
    result, _ = solve(env, [msg, say("done")])
    assert result["best_score"] == BASELINE
