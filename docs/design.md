# Design

Threat model: an agent that takes shortcuts, not one that attacks the kernel. Rules are enforced, not requested.

## What the model sees

One fixed system line, the task prompt (`headroom/prompts.py`; arms differ by one paragraph, a skill arm also gets `/work/method.md`), three tools, and its own tool results, each ending with both budgets' usage. No host paths, environment, memory or vendor system prompt.

Tools: `bash` (charged CPU), `write_file` and `score` (free).

## What the sandbox enforces

| Rule | How |
|---|---|
| No network | New network namespace with no interfaces. |
| Nothing outside `/work` | `pivot_root` into a fresh root: read-only system directories, private `/tmp` and `/proc`. |
| No host context | Fixed environment, new PID namespace, configuration through a pipe. |
| No privileges | Unprivileged user, no capabilities, `no_new_privs`. |
| CPU budget | A cgroup counts every thread of every descendant; the command is killed when the budget is spent. |
| Nothing survives a command | It runs under PID 1 of its own PID namespace. |
| Memory, processes, disk | cgroup limits where available, per-process limits otherwise; capped `/tmp` and file size. |
| Honest scoring | `score` runs the task's own verifier, not the copy in `/work`, in a second sandbox with `/work` read-only and `python3 -I`. |
| Safe writes | `write_file` runs inside the sandbox as the solver; a symlink cannot redirect it. |
| Budget survives crashes | The ledger is outside `/work` and written before each command; a command with no recorded end is charged its full limit. |

Each test is an attack that must fail; the suite refuses to run without root. `tests/mutation_check.py` weakens the harness in 53 ways and checks the suite catches each.

## Budgets

| Budget | Counts | At the limit |
|---|---|---|
| CPU | every process and thread started by `bash` | command killed, later ones refused |
| Fresh tokens | each token once: all the model writes (reasoning included) and all it reads for the first time | run ends; each reply is capped at what is left |
| Turns | model calls | run ends (backstop) |
| Billed tokens (optional) | all the provider bills, re-reads included | run ends (cost backstop) |

**Why fresh tokens.** An agent re-sends the whole conversation on every call, so billed tokens grow with the square of the number of calls and mostly measure how the work is cut into calls. Counting each token once does not, and still charges a longer instruction or longer deliberation.

A call's fresh prompt tokens = its prompt tokens minus the previous call's prompt and reply (never negative; the first call counts in full). Counts are the provider's; a response without them is rejected. New input is estimated high before a call, so overshoot is at most one turn's estimation error and is recorded.

## Run outcomes

`finished` (reply without a tool call), `tokens` / `turns` / `billed` (budget spent), or `void` (service or sandbox failure: no score, repeated in a new directory). After every turn the harness copies `/work/solution.txt` out of the solver's reach and scores the copy. The outcome is the best valid score among those checkpoints (`best_score`, file kept as `best_solution.txt`), never the model's claim. `solution.txt` must be a regular file; a symlink is not followed.

## Many runs

```
python3 -m headroom.experiment plan spec.json ROOT
sudo env "PATH=$PATH" HEADROOM_API_KEY=... python3 -m headroom.experiment run PHASE ROOT --jobs 4
python3 -m headroom.experiment collect PHASE ROOT > results.csv
```

Spec fields are in the `headroom/experiment.py` docstring. Run directories are named `w001`, `w002`, ... in an order unrelated to arm; the map stays in `ROOT/hidden/`, out of solvers' reach. Runs go in blocks (one task repetition, every arm, random order), so an early stop leaves arms balanced. Spec and skill texts are hashed at planning; later edits are refused. `run` is resumable.

## Known limits

- **Kernel exploits** are out of scope; unprivileged user namespaces remain available inside the sandbox.
- **The work directory's host path** shows in `/proc/self/mountinfo`: run directories need neutral names, never the arm.
- **CPU time is not work:** a slower or busier machine gets less done per budget.
- **A run can die with nothing saved** when long reasoning spends the token budget first (seen in screening).
- **Provider fields** (reasoning tokens, provider pinning) are lightly exercised; upstream hosts are not pinned.
- **No power analysis yet;** `headroom/stats.py` holds the tests it will use.

Needs Linux, root, Python 3.12+, cgroups (v1 `cpuacct` or v2), x86-64 or arm64.
