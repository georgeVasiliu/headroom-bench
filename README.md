# headroom-bench

A harness for honest experiments on AI coding agents: equal enforced budgets, tamper-proof scoring, blinded runs, analysis fixed in advance.

## Experiments

| Experiment | Question | Result |
|---|---|---|
| [process-skills](experiments/process-skills/README.md) | Does telling an agent how to think (brainstorm, a one-sentence nudge, three written methods) make it find better solutions? | No arm beat the plain agent (480 runs, one model). |

Next: the same experiment on a stronger model; then software-workflow skills.

## How a run works

One model gets one task from `tasks/`: improve `solution.txt`, scored by the task's verifier. Arms differ by one paragraph of prompt or one method file; everything else is identical.

- **Budgets** are enforced, not requested: CPU-seconds over all processes, and tokens counted once each.
- **Score** is the best valid solution the run had after any turn, checked by the harness outside the agent's reach.
- **Blinding:** run folders are named `w001`, `w002`, ...; the arm map is hidden from the agent.

Details and known limits: [`docs/design.md`](docs/design.md).

## Layout

| Path | What |
|---|---|
| `headroom/` | The harness. Standard library only. |
| `tasks/` | 12 construction puzzles, each with a verifier, a starting solution and a best-known solution |
| `skills/` | Method files given to skill arms |
| `analysis/` | `confirm.py` (each arm against plain), `power.py`, `export.py` |
| `experiments/<name>/` | One experiment: plan, spec, data, result |
| `tests/` | Attack tests and a mutation check |

## Run

Linux, root, Python 3.12+, cgroups. Replicating an experiment: [`REPLICATION_INDICATIONS.md`](REPLICATION_INDICATIONS.md).

```
sudo env "PATH=$PATH" python3 -m pytest
sudo env "PATH=$PATH" HEADROOM_API_KEY=... python3 -m headroom.solve \
    --task tasks/tricover --run-dir /tmp/runs/w001 \
    --base-url https://openrouter.ai/api/v1 --model VENDOR/MODEL --arm N
```

## Add an experiment

1. Write `experiments/<name>/spec.json` (fields: `headroom/experiment.py` docstring) and `PREREG.md`. Commit both before any run.
2. Plan, run, collect, export (commands in `REPLICATION_INDICATIONS.md`).
3. Write the result as `experiments/<name>/README.md` and add a row to the table above.
