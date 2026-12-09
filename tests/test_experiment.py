"""The orchestrator: blinding, balance, resumption, void handling."""
import collections
import json
import os
import threading

import pytest

from headroom import experiment
from headroom.models import Completion, InfraError

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TASKS = os.path.join(REPO, "tasks")
SKILL = os.path.join(REPO, "skills", "kill-loop.md")
ROWS = "\n".join(" ".join(str((i + 2 * j + i * j) % 3) for j in range(16)) for i in range(31)) + "\n"


def spec(**over):
    s = {"phase": "t1", "seed": 7, "tasks_dir": TASKS, "tasks": ["tricover", "snake"],
         "arms": {"P": {}, "N": {"extra": "N"}, "S2": {"skill": SKILL}}, "reps": 2,
         "cpu_s": 3, "tokens": 20000, "max_turns": 6,
         "model": {"base_url": "http://unused", "model": "fake/m"}}
    s.update(over)
    return s


class FakeModel:
    """Finishes at once. Records the prompt it was given. Can fail on demand."""
    seen = []
    fail = collections.Counter()
    lock = threading.Lock()

    def complete(self, messages, tools, max_tokens):
        prompt = messages[1]["content"]
        with FakeModel.lock:
            FakeModel.seen.append(prompt)
            if FakeModel.fail["n"] > 0:
                FakeModel.fail["n"] -= 1
                raise InfraError("service down")
        return Completion({"role": "assistant", "content": "done"}, 100, 5, "fake/m", "stop")


@pytest.fixture(autouse=True)
def _reset():
    FakeModel.seen.clear()
    FakeModel.fail.clear()


def go(root, **kw):
    return experiment.run(str(root), "t1", "key", model_factory=FakeModel, log=lambda *_: None, **kw)


def test_plan_is_balanced_blocked_and_reproducible(tmp_path):
    a = experiment.plan(spec(), str(tmp_path / "a"))
    b = experiment.plan(spec(), str(tmp_path / "b"))
    c = experiment.plan(spec(seed=8), str(tmp_path / "c"))
    assert a == b and a["order"] != c["order"]
    cells = [(v["task"], v["arm"], v["rep"]) for v in a["map"].values()]
    assert len(cells) == len(set(cells)) == 2 * 3 * 2
    # consecutive triples in the run order are whole blocks: one task, one rep, every arm
    for i in range(0, 12, 3):
        block = [a["map"][w] for w in a["order"][i:i + 3]]
        assert len({(x["task"], x["rep"]) for x in block}) == 1
        assert sorted(x["arm"] for x in block) == ["N", "P", "S2"]


def test_run_names_do_not_reveal_arm_or_order():
    """Over many seeds, no arm may be tied to a position in the name order."""
    import tempfile
    first_arm = collections.Counter()
    pos_of_name = collections.Counter()
    for seed in range(60):
        with tempfile.TemporaryDirectory() as d:
            p = experiment.plan(spec(seed=seed), d)
        first_arm[p["map"]["w001"]["arm"]] += 1
        pos_of_name[p["order"].index("w001") // 3] += 1
    assert set(first_arm) == {"P", "N", "S2"} and max(first_arm.values()) < 40
    assert len(pos_of_name) == 4 and max(pos_of_name.values()) < 35


def test_arm_order_within_a_block_is_random():
    """No arm may always go first: time-of-day or service drift would then
    be confounded with the arm."""
    import tempfile
    first = collections.Counter()
    for seed in range(60):
        with tempfile.TemporaryDirectory() as d:
            p = experiment.plan(spec(seed=seed), d)
        for i in range(0, 12, 3):
            first[p["map"][p["order"][i]]["arm"]] += 1
    assert set(first) == {"P", "N", "S2"} and max(first.values()) < 120 and min(first.values()) > 50, first


def test_plan_refuses_to_overwrite_and_validates(tmp_path):
    experiment.plan(spec(), str(tmp_path))
    with pytest.raises(FileExistsError):
        experiment.plan(spec(), str(tmp_path))
    for bad in (spec(phase="../x"), spec(tasks=[]), spec(tasks=["tricover", "tricover"]), spec(arms={}),
                spec(arms={"X": {"extra": "Q"}}), spec(arms={"X": {"skill": "/nonexistent"}}),
                spec(arms={"X": {"extra": "N", "skill": SKILL}}), spec(tasks=["nosuchtask"]), spec(reps=0),
                spec(surprise=1)):
        with pytest.raises(ValueError):
            experiment.plan(bad, str(tmp_path / "v"))
    assert not os.path.exists(tmp_path / "v")


def test_all_runs_execute_and_nothing_in_runs_names_the_arm(tmp_path):
    experiment.plan(spec(), str(tmp_path))
    assert go(tmp_path, jobs=3) == 12
    runs = tmp_path / "runs" / "t1"
    assert sorted(os.listdir(runs)) == ["w%03d" % i for i in range(1, 13)]
    blob = ""
    for d, _, files in os.walk(runs):
        for f in files:
            if f not in ("transcript.jsonl", "method.md", "problem.md", "verify.py", "solution.txt"):
                blob += open(os.path.join(d, f), errors="replace").read()
    for label in ('"arm"', "S2", "kill-loop", '"N"', '"P"'):
        assert label not in blob, label
    rows = experiment.collect(str(tmp_path), "t1")
    assert len(rows) == 12 and all(r["status"] == "finished" and r["attempts"] == 1 for r in rows)
    assert collections.Counter((r["task"], r["arm"]) for r in rows) == {
        (t, a): 2 for t in ("tricover", "snake") for a in ("P", "N", "S2")}
    scores = {r["task"]: r["score"] for r in rows}
    assert scores == {"tricover": "560", "snake": "8"}     # untouched baselines, scored per task
    assert {r["task"]: r["best_score"] for r in rows} == scores


def test_each_arm_gets_its_own_prompt_and_file(tmp_path):
    experiment.plan(spec(), str(tmp_path))
    go(tmp_path)
    m = json.load(open(tmp_path / "hidden" / "t1" / "map.json"))["map"]
    for name, cell in m.items():
        work = tmp_path / "runs" / "t1" / name / "work"
        prompt = json.loads(open(tmp_path / "runs" / "t1" / name / "transcript.jsonl").readline().replace("\n", "")) and \
            [json.loads(l) for l in open(tmp_path / "runs" / "t1" / name / "transcript.jsonl")][1]["message"]["content"]
        assert ("restricted family" in prompt) == (cell["arm"] == "N")
        assert ("/work/method.md" in prompt) == (cell["arm"] == "S2")
        assert os.path.exists(work / "method.md") == (cell["arm"] == "S2")
        assert cell["task"] in open(work / "problem.md").read().split("\n")[0]


def test_stopping_and_resuming_never_repeats_or_skips(tmp_path):
    experiment.plan(spec(), str(tmp_path))
    assert go(tmp_path, limit=4) == 4
    assert go(tmp_path, limit=3) == 3
    assert go(tmp_path) == 5
    assert go(tmp_path) == 0
    rows = experiment.collect(str(tmp_path), "t1")
    assert all(r["attempts"] == 1 and r["status"] == "finished" for r in rows)
    assert len(FakeModel.seen) == 12


def test_partial_run_stops_on_a_block_boundary_when_limit_is_a_block(tmp_path):
    experiment.plan(spec(), str(tmp_path))
    go(tmp_path, limit=6, jobs=3)
    rows = [r for r in experiment.collect(str(tmp_path), "t1") if r["status"] != "pending"]
    by_block = collections.Counter((r["task"], r["rep"]) for r in rows)
    assert sorted(by_block.values()) == [3, 3]
    assert collections.Counter(r["arm"] for r in rows) == {"P": 2, "N": 2, "S2": 2}


def test_void_runs_are_repeated_in_a_new_directory_and_counted(tmp_path):
    experiment.plan(spec(tasks=["tricover"], reps=1, arms={"P": {}}), str(tmp_path))
    FakeModel.fail["n"] = 2
    go(tmp_path)
    assert sorted(os.listdir(tmp_path / "runs" / "t1")) == ["w001", "w001b", "w001c"]
    row = experiment.collect(str(tmp_path), "t1")[0]
    assert (row["status"], row["attempts"], row["score"]) == ("finished", 3, "560")
    void = json.load(open(tmp_path / "runs" / "t1" / "w001" / "result.json"))
    assert void["status"] == "void" and "score" not in void


def test_void_retries_are_bounded_and_a_voided_cell_has_no_score(tmp_path):
    experiment.plan(spec(tasks=["tricover"], reps=1, arms={"P": {}}, void_retries=1), str(tmp_path))
    FakeModel.fail["n"] = 99
    go(tmp_path)
    assert sorted(os.listdir(tmp_path / "runs" / "t1")) == ["w001", "w001b"]
    row = experiment.collect(str(tmp_path), "t1")[0]
    assert (row["status"], row["attempts"], row["score"], row["valid"]) == ("void", 2, "", "")
    assert go(tmp_path) == 0          # it does not keep trying on later invocations


def test_an_attempt_the_harness_died_in_is_void_not_reused(tmp_path):
    experiment.plan(spec(tasks=["tricover"], reps=1, arms={"P": {}}), str(tmp_path))
    os.makedirs(tmp_path / "runs" / "t1" / "w001" / "work")   # left behind by a crash
    go(tmp_path)
    row = experiment.collect(str(tmp_path), "t1")[0]
    assert (row["status"], row["attempts"]) == ("finished", 2)
    assert os.path.exists(tmp_path / "runs" / "t1" / "w001b" / "result.json")


def test_changing_the_spec_after_planning_is_detected(tmp_path):
    experiment.plan(spec(), str(tmp_path))
    p = tmp_path / "hidden" / "t1" / "spec.json"
    s = json.load(open(p)); s["tokens"] = 10 ** 9
    json.dump(s, open(p, "w"))
    with pytest.raises(ValueError):
        go(tmp_path)
    with pytest.raises(ValueError):
        experiment.collect(str(tmp_path), "t1")


def test_skill_text_is_frozen_at_planning_time(tmp_path):
    skill = tmp_path / "S.md"
    skill.write_text("ORIGINAL SKILL")
    experiment.plan(spec(tasks=["tricover"], reps=1, arms={"S": {"skill": str(skill)}}), str(tmp_path / "x"))
    skill.write_text("EDITED AFTER PLANNING")
    experiment.run(str(tmp_path / "x"), "t1", "key", model_factory=FakeModel, log=lambda *_: None)
    assert open(tmp_path / "x" / "runs" / "t1" / "w001" / "work" / "method.md").read() == "ORIGINAL SKILL"
