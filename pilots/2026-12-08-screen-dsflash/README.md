# Plain-arm screening, DeepSeek V4.1 Flash (8 December 2026)

12 tasks x 3 plain-arm runs on `deepseek/deepseek-v4.1-flash-1017` via OpenRouter. Per run: 240 CPU-seconds, 100,000 fresh tokens, 60 turns. Classes follow `RULE.md`, committed before the first run. No run was void or repeated.

`n = (score - baseline) / (best_known - baseline)`, reference values in `tasks/reference.json`.

| Task | n (min, median, max) | Runs killed by token budget | Rule's class | Read as |
|---|---|---|---|---|
| `acorr` | 0.864, 0.875, 0.914 | 0 | headroom | clean, stable gap |
| `polypack` | 0.886, 0.899, 0.909 | 0 | headroom | clean, stable gap |
| `zdet` | 0.670, 0.694, 0.707 | 0 | headroom | clean, stable gap |
| `sumprod` | 0.581, 0.889, 0.997 | 0 | headroom | clean, wide spread |
| `trisect` | 0.812, 0.902, 1.000 | 0 | headroom | clean, wide spread |
| `tricover` | 0.967, 1.000, 1.000 | 0 | headroom | bimodal; passes on spread alone |
| `c45free` | 0.000, 0.969, 1.012 | 1 | headroom | contaminated |
| `snake` | -0.032, 0.000, 0.818 | 2 | headroom | contaminated |
| `apdisc` | 0.000, 0.000, 0.668 | 2 | headroom | contaminated |
| `intercal` | 0.000, 0.000, 0.714 | 3 | headroom | contaminated |
| `dvec` | 0.996, 0.996, 1.004 | 0 | saturated | saturated |
| `lpack` | 0.993, 0.993, 1.000 | 0 | saturated | saturated |

## Caveats

- **"Contaminated" is not headroom for ideas.** 8 of 36 runs hit the token budget; 6 ended at or below the starting score and a 7th 9 points above it. They spent 94-98% of the budget on completion tokens (long reasoning) and died before saving a better solution. An arm that only makes the model save early would win on these four tasks. The rule did not anticipate this.
- **A run can end below baseline.** One `snake` run overwrote a valid solution with a worse one (1 against 8); the final `solution.txt` is what is scored.
- **Wide spread means more repetitions.** `sumprod` and `trisect` spread 0.42 and 0.19; `acorr`, `polypack`, `zdet` 0.02-0.05.
- **Upstream host not pinned.** 33 of 36 runs were served by two or more providers (up to four): extra variance of unknown size.
- **Reference scores are not a ceiling.** The best known scores come from a stronger model under a different budget definition; n > 1 happened twice.
- **Three runs per task.** The thresholds (0.02, 0.95, 0.98) were fixed before the data and have no power calculation behind them.

## Files

`results.csv` (one row per run), `spec.json`, `map.json`, `attempts.jsonl`, and `runs/wNNN/` (work directory, CPU ledger, transcript, `result.json`). Compiled binaries and four large scratch files are left out; see `OMITTED_FILES.txt`.
