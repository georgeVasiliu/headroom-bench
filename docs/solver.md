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

## Not done yet

- Only smoke-tested against a live model so far; the test suite uses a scripted model and a fake HTTP provider.
- Provider-specific fields (reasoning tokens, provider pinning) are untested against a live service.
- No orchestration: blinded creation of task × arm × repetition runs, batching and the results table come next.
