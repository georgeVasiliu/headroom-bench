# Plain-arm variance pilot and power analysis (9 December 2026)

60 runs: 10 tasks x 6 plain-arm runs on `deepseek/deepseek-v4.1-flash-1017`, 8-bit hosts only (DeepInfra first). Budgets: 240 CPU-seconds, 100,000 tokens, 60 turns. Outcome: best valid checkpoint. Rule committed before the first run: `RULE.md`. Four runs were cut off by a harness restart and repeated; none was void for any other reason.

## Task pool

`n = (best_score - baseline) / (best_known - baseline)`, six runs per task, sorted.

| Task | n | Median | Runs with n <= 0.05 | Pool |
|---|---|---|---|---|
| `acorr` | 0.228, 0.829, 0.839, 0.864, 0.870, 0.908 | 0.852 | 0 | yes |
| `apdisc` | 0.049, 0.539, 0.540, 0.939, 1.000, 1.038 | 0.740 | 1 | yes |
| `intercal` | 0.714 x 6 | 0.714 | 0 | yes |
| `polypack` | 0.718, 0.748, 0.906, 0.923, 0.953, 0.970 | 0.914 | 0 | yes |
| `snake` | 0.832, 0.845, 0.855, 0.918, 0.918, 0.941 | 0.886 | 0 | yes |
| `c45free` | 0.944 x 3, 0.957, 1.000, 1.019 | 0.951 | 0 | no (median) |
| `trisect` | 0.884, 0.902, 0.946, 0.982, 1.000, 1.000 | 0.964 | 0 | no (median) |
| `sumprod` | 1.000 x 6 | 1.000 | 0 | no (saturated) |
| `tricover` | 0.000 x 2, 0.999, 1.000 x 3 | 1.000 | 2 | no |
| `zdet` | 0.000 x 2, 0.671, 0.678, 0.681, 0.684 | 0.675 | 2 | no (dead runs) |

Read with care:

- **The picture moved since the screening.** `sumprod` went from 0.58-1.00 to 1.00 six times; `zdet` and `tricover` each had two runs that never improved the starting solution. Prompt, outcome and hosts all changed at once, so the cause is not identified.
- **`c45free` misses the pool by 0.001.** The rule was fixed in advance; it stays out.
- **`intercal` is the cleanest task:** every run finds the same construction (1,100) and none finds the known better one (1,500).
- Six runs per task. Tails are understated.

## Power

`analysis/power.py` resamples these runs. Effect size f = mean share of the remaining gap to n = 1 that the treated arm closes, either in every run (shift) or by a share f of runs reaching n = 1 (jump). m = hypotheses in the family, 2 planned looks, alpha 0.05 split over both. Outputs: `power/`.

Power of the sign test (sum of sign(d)), 5 pool tasks, 2 looks:

| Runs per cell | m | jump f=0.3 | jump f=0.5 | shift f=0.1 | shift f=0.3 |
|---|---|---|---|---|---|
| 8 | 2 | 0.37 | 0.85 | 0.56 | 0.84 |
| 12 | 2 | 0.58 | 0.96 | 0.77 | 0.97 |
| 16 | 2 | 0.72 | 0.99 | 0.92 | 1.00 |
| 8 | 8 | 0.18 | 0.65 | 0.32 | 0.64 |
| 12 | 8 | 0.35 | 0.90 | 0.64 | 0.87 |
| 16 | 8 | 0.52 | 0.98 | 0.80 | 0.98 |

- **Sign test over sum of differences.** The sum is dominated by the two noisy tasks (`apdisc`, `acorr`); the sign test is as good or better wherever either test has power above 0.3.
- **False-positive rate** in simulation: at nominal or below, within simulation noise (largest 0.06 against 0.05, for the sum).
- **Only large effects are detectable.** With 8 hypotheses and 12 runs per cell, an effect must make about half of the runs reach the best known score to be found with 90% power.
- The shift columns are optimistic: they assume every single run improves.
