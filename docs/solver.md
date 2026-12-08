# The solver loop

One model, three tools, two budgets. Code: `headroom/agent.py`, `headroom/models.py`, `headroom/prompts.py`, `headroom/solve.py`.

## What the model sees

Exactly this, and nothing else:

1. One fixed system line, the same for every arm.
2. The task prompt (`headroom/prompts.py`). Every arm gets the same text; an arm adds at most one paragraph, and a skill arm also gets its skill as `/work/method.md`.
3. Three tool definitions: `bash` (charged to the CPU budget), `write_file` and `score` (both free).
4. What its own tool calls returned, each ending with a line showing how much of both budgets is used.

No host paths, no environment, no memory, no vendor system prompt. v1's solvers ran inside a coding assistant and inherited its context; this loop talks to the model API directly.

## Budgets

| Budget | Counts | Enforced by |
|---|---|---|
| CPU | every process and thread started by `bash` | the sandbox's cgroup; the command is killed at the limit and later commands are refused |
| Tokens | each token once: everything the model writes, reasoning included, and everything it reads for the first time | the loop refuses a call whose new input would not fit, and caps each reply at what is left |
| Turns | model calls | a plain counter, as a backstop |
| Billed tokens (optional) | everything the provider bills, re-reads included | a cost backstop, off unless set |

Why count each token once: an agent re-sends the whole conversation on every call, so a count of billed tokens grows with the square of the number of calls. The first live run showed it: 150,000 billed tokens bought 10 calls. Under that rule the budget mostly measures how the work is cut into calls, not how much the model read and thought. Counting each token once is independent of that, and it still charges a longer instruction and longer deliberation for what they add. Billed tokens are recorded for every run.

First-time prompt tokens are derived from the provider's counts: a call's prompt tokens minus the previous call's prompt and reply. Replies are hard-capped. New input is known exactly only after a call, so the loop estimates it beforehand on the high side; any overshoot is at most one turn's estimation error and shows in the record.

Token counts are the provider's. A response without usable counts is rejected, because a budget on guessed numbers is not a budget.

## How a run ends

- `finished`: the model replied without a tool call.
- `tokens`, `turns` or `billed`: a budget ran out.
- `void`: the model service or the sandbox failed. This is not a result and carries no score.

The recorded score is always the harness's own scoring of `/work/solution.txt` after the loop ends. What the model says its score is appears in the transcript and nowhere else.

## Running one

```
sudo env "PATH=$PATH" HEADROOM_API_KEY=... python3 -m headroom.solve \
    --task v1/bench/tasks/tricover --run-dir runs/w001 \
    --base-url https://openrouter.ai/api/v1 --model VENDOR/MODEL --arm N
```

The run directory gets `work/`, `ledger.jsonl`, `transcript.jsonl` and `result.json`. The arm is not written into it; give the directory a neutral name.

## Running many

`headroom/experiment.py` plans, runs and collects a set of runs from one JSON spec (see the module's docstring for the fields).

```
python3 -m headroom.experiment plan spec.json ROOT
sudo env "PATH=$PATH" HEADROOM_API_KEY=... python3 -m headroom.experiment run PHASE ROOT --jobs 4
python3 -m headroom.experiment collect PHASE ROOT > results.csv
```

- **Blinding.** Run directories are named `w001`, `w002`, ... in an order unrelated to arm or position. The map from run to task, arm and repetition lives in `ROOT/hidden/PHASE/`, which solvers cannot reach.
- **Balance.** Runs are ordered in blocks, one repetition of one task with every arm in random order, so stopping early leaves the arms balanced.
- **Frozen spec.** The spec and every skill's text are copied at planning time and hashed; a later edit is detected and refused.
- **Void runs.** A run that fails because the model service or the sandbox failed carries no score and is repeated in a new directory, up to a fixed number of times. Every attempt is logged.
- **Resumable.** `run` skips what is finished; it can be stopped and started again.

## Not done yet

- Provider-specific fields (reasoning tokens, provider pinning) are only lightly exercised against a live service.
- No analysis code yet: the pre-registered test and its power analysis come after the task pool.
