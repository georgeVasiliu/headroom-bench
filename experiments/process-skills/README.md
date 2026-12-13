# Experiment: process skills

**Question.** Does telling an AI coding agent *how to think* make it find better solutions?

**Answer. No arm beat the plain agent.** 480 runs, DeepSeek V4.1 Flash, 12 December 2026,
analysed once as registered in [`PREREG.md`](PREREG.md).
Reproduce: `python3 analysis/confirm.py experiments/process-skills/data/results.csv`
(full steps: [`REPLICATION_INDICATIONS.md`](../../REPLICATION_INDICATIONS.md)).

| arm | pairs | wins | losses | ties | mean d | p (sign) | Holm p | beats plain |
|---|---|---|---|---|---|---|---|---|
| B brainstorm 10 approaches | 80 | 29 | 42 | 9 | -0.037 | 0.952 | 1.00 | no |
| N one-sentence nudge | 80 | 37 | 33 | 10 | -0.031 | 0.360 | 1.00 | no |
| S1 disposition skill | 80 | 36 | 38 | 6 | -0.018 | 0.636 | 1.00 | no |
| S2 kill-loop skill | 80 | 31 | 37 | 12 | -0.002 | 0.802 | 1.00 | no |
| S3 reformulate skill | 80 | 27 | 43 | 10 | -0.055 | 0.979 | 1.00 | no |

d = normalised score of the arm minus plain, same task and repetition
(0 = starting solution, 1 = best known).

## What this does and does not show

- Shows: on these 5 puzzles, with this model and this budget (100k tokens, 240 CPU-s), none of the
  five instructions gave a large improvement. The design had 0.92 power to detect an instruction
  that lifts 40% of runs to best-known level, 0.65 for 30%.
- Does not show: that the instructions have no effect. Small effects (power 0.29 at 20%) and
  effects on other models, tasks or budgets are untested.
- Every mean d is at or below zero. The test was one-sided, so "the instructions hurt" is
  not a tested claim.

## Data quality

- 480 of 480 runs valid on the first attempt; no voids, no missing pairs.
- Stop reason: 370 finished, 109 token budget, 1 turn limit.
- Frozen files match the registered hashes. No deviation from the registered design.
- Three runs scored above the best known on `apdisc` (w137 S2 268600, w141 S1 255950,
  w409 B 263782; best known 255689). Re-verified by hand: valid solutions. Kept, as registered.
  The "best known" was the best of our earlier runs, not a proven optimum.

## Exploratory (not registered, no claims)

Median normalised score per task:

| task | P | B | N | S1 | S2 | S3 |
|---|---|---|---|---|---|---|
| acorr | 0.864 | 0.859 | 0.866 | 0.863 | 0.875 | 0.842 |
| apdisc | 0.557 | 0.546 | 0.586 | 0.682 | 0.624 | 0.545 |
| intercal | 0.714 | 0.714 | 0.714 | 0.714 | 0.714 | 0.714 |
| polypack | 0.955 | 0.908 | 0.943 | 0.940 | 0.946 | 0.955 |
| snake | 0.889 | 0.880 | 0.884 | 0.884 | 0.880 | 0.827 |

- Runs that never left the starting solution (n <= 0.05): P 11, B 13, N 12, S1 12, S2 10, S3 12
  of 80 each. The instructions did not reduce dead runs.
- `intercal` medians are identical in every arm: the model lands on the same solution whatever
  it is told. That task carried almost no information.
- Largest single cells, wins-losses against plain: S1 on `apdisc` 12-4; B on `polypack` 3-12;
  S3 on `snake` 3-13. With 25 cells, a few this lopsided are expected by chance.

## Files

| Path | What |
|---|---|
| `PREREG.md` | Plan, written before the runs |
| `spec.json` | Exact run configuration (frozen) |
| `data/results.csv` | One row per run |
| `data/runs/wNNN/` | Each run: transcript, best solution, CPU ledger, work directory |
| `data/hidden/` | Which run was which arm; attempt log |
| `pilots/` | Plain-arm runs that chose the tasks and sized the experiment |

## Pilots (plain arm only)

- [Open models](pilots/2026-12-08-open-models/README.md), 6 models x 2 tasks: the harness works live.
- [Screening](pilots/2026-12-08-screen-dsflash/README.md), 12 tasks x 3 runs: led to scoring the best checkpoint instead of the final file.
- [Variance and power](pilots/2026-12-09-variance-dsflash/README.md), 10 tasks x 6 runs: 5 tasks qualify; only large effects are detectable.
