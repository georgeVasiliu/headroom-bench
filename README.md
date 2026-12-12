# headroom-bench

Does a written "process skill" make an AI coding agent find better solutions than the same agent with no method, a brainstorm instruction, or one sentence of advice?

**Status: confirmatory experiment done. No instruction beat the plain agent** ([result](confirmatory/RESULTS.md)). Replication on a stronger model is next.

## How it is measured

Each run gives one model one construction task (`tasks/`), scored by the task's own verifier. Arms differ by one paragraph of prompt; everything else is identical.

| Arm | Adds |
|---|---|
| P plain | nothing |
| B brainstorm | "write 10 approaches, pick one" |
| N nudge | one sentence of advice |
| skill | a method file from `skills/` (`disposition`, `kill-loop`, `reformulate`) |

Budgets are enforced and equal across arms: CPU-seconds over all processes, and tokens counted once each (written, or read for the first time). The outcome is the best valid `solution.txt` the run had at the end of any turn, scored by the harness.

## What is built

`headroom/`, standard library only: sandbox (no network, private filesystem, cgroup CPU meter, tamper-proof scoring), agent loop over any OpenAI-compatible API, orchestrator (blinded run names, randomised blocks, frozen spec, void retries), exact paired sign-flip test with Holm correction. Design and known limits: [`docs/design.md`](docs/design.md).

## Findings so far (plain arm only)

- [Screening](pilots/2026-12-08-screen-dsflash/README.md), 12 tasks x 3 runs: several "headroom" labels came from runs that spent the token budget before saving anything. The outcome is now the best checkpoint.
- [Variance pilot and power](pilots/2026-12-09-variance-dsflash/README.md), 10 tasks x 6 runs: 5 tasks qualify. The planned experiment can detect large effects only.
- [Open-model pilot](pilots/2026-12-08-open-models/README.md), 6 models x 2 tasks: the harness works live; a billed-token cap spoiled half the runs.

## Run

Linux, root, Python 3.12+, cgroups.

```
sudo env "PATH=$PATH" python3 -m pytest
sudo env "PATH=$PATH" HEADROOM_API_KEY=... python3 -m headroom.solve \
    --task tasks/tricover --run-dir runs/w001 \
    --base-url https://openrouter.ai/api/v1 --model VENDOR/MODEL --arm N
```

## Next

Confirmatory experiment, 480 runs: [plan](confirmatory/PREREG.md), [result](confirmatory/RESULTS.md). Later: the same harness for software-workflow skills.
