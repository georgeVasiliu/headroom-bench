# Plain-arm screening on DeepSeek V4.1 Flash (8 December 2026)

36 runs: the 12 v1 tasks x 3 plain-arm runs on `deepseek/deepseek-v4.1-flash-1017` through OpenRouter. Budgets per run: 240 CPU-seconds, 100,000 fresh tokens, 60 turns. The classification rule is in `RULE.md` and was committed before the first run. No run was void; none was repeated. Cost: about $1.42.

## Result

`n = (score - baseline) / (v1_best - baseline)`; three runs per task, sorted.

| Task | n (min, median, max) | Runs stopped by the token budget | Class by the rule |
|---|---|---|---|
| `acorr` | 0.864, 0.875, 0.914 | 0 | headroom |
| `polypack` | 0.886, 0.899, 0.909 | 0 | headroom |
| `zdet` | 0.670, 0.694, 0.707 | 0 | headroom |
| `sumprod` | 0.581, 0.889, 0.997 | 0 | headroom |
| `trisect` | 0.812, 0.902, 1.000 | 0 | headroom |
| `tricover` | 0.967, 1.000, 1.000 | 0 | headroom (spread only) |
| `c45free` | 0.000, 0.969, 1.012 | 1 | headroom |
| `snake` | -0.032, 0.000, 0.818 | 2 | headroom |
| `apdisc` | 0.000, 0.000, 0.668 | 2 | headroom |
| `intercal` | 0.000, 0.000, 0.714 | 3 | headroom |
| `dvec` | 0.996, 0.996, 1.004 | 0 | saturated |
| `lpack` | 0.993, 0.993, 1.000 | 0 | saturated |

Raw rows: `results.csv`. Arm map and attempt log: `map.json`, `attempts.jsonl`.

## What the rule's output hides

1. **Eight of 36 runs were stopped by the token budget. Six of those ended at or below the starting score and a seventh 9 points above it.** In those runs 94-98% of the budget went to completion tokens (9 to 35 turns), i.e. long reasoning, not long context. The "headroom" on `snake`, `apdisc`, `intercal` and partly `c45free` is therefore mostly *the run died before saving anything*, not *the model found a mediocre construction*. A skill or nudge that only makes the model save early would win on these tasks without any better idea. The rule did not anticipate this and its labels for these four tasks should not be read as headroom for ideas.
2. **One `snake` run ended below the starting score** (1 against 8): the model overwrote a valid solution with a worse one and ran out of tokens. The scored quantity is the final `solution.txt`, as in v1.
3. **Five tasks have headroom with every run finishing normally:** `acorr`, `polypack`, `zdet`, `sumprod`, `trisect`. On `acorr`, `polypack` and `zdet` all three runs sit well below the v1 best with a small spread (0.02-0.05), which is the cleanest case: a stable gap. `sumprod` and `trisect` have a wide spread (0.19-0.42), which means more repetitions per cell.
4. **`tricover` is bimodal, as in v1:** two runs at the v1 optimum, one at 0.967. It passes the rule on spread alone.
5. **Upstream host was not constant.** 33 of 36 runs were served by two or more upstream providers within the run (up to four). Unpinned, this adds variance of unknown size.

## Not checked

- The v1 best scores come from a different, stronger model with a different budget definition; n > 1 is possible and happened twice.
- Three runs per task. The class boundaries (0.02, 0.95, 0.98) were chosen before the data and have no power calculation behind them.

## Files

`runs/wNNN/` holds each run as the solver left it (`work/`), the CPU ledger, the full message log and `result.json`. Compiled binaries and four large scratch files were left out; they are listed in `OMITTED_FILES.txt`.
