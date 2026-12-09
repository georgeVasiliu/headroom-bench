# Open-weight models, plain arm (8 December 2026)

**Says nothing about skills.** One plain-arm run per cell on `tricover` and `snake`, to see where six open-weight models land and whether the harness works against a live service.

Per run: 240 CPU-seconds, 100,000 fresh tokens, 60 turns, cost backstop of 800,000 billed tokens. OpenRouter, default sampling, no seed.

Higher is better. Baseline / best known: `tricover` 560 / 13,154; `snake` 8 / 228.

| Model | `tricover` | `snake` | Cost of both runs |
|---|---|---|---|
| qwen/qwen4-35b-a3b | 12,640 | 8 (token budget spent, nothing saved) | $0.07 |
| deepseek/deepseek-v4.1-flash-1017 | 13,150 † | 204 † | $0.03 |
| z-ai/glm-5.4 | 13,147 † | 193 | $0.71 |
| moonshotai/kimi-k3.1-pro | 13,147 | 206 | $1.02 |
| deepseek/deepseek-v4-pro-0813 | 10,586 † | 8 † | $0.87 |
| qwen/qwen3.8-2.4t-a95b | 13,151 | 166 † | $1.48 |

† Stopped by the cost backstop, not by the model or its token budget.

## How to read it

- **`tricover` is near its ceiling:** four of six models reached 13,147-13,151 unprompted, one for under two cents.
- **`snake` has spread and room:** 166-206 among models that saved a solution, all below 228.
- **The cost backstop spoiled 6 of 12 runs.** Three of them had used only 66, 39 and 21 of 240 CPU-seconds, so those cells measure the backstop, not the model. Billed tokens were 8-17 times the fresh-token count.
- **Cost per run varies about 50-fold** ($0.016 to $0.85) with no matching difference in score.
- **Not a model ranking:** one run per cell, and `tricover` is bimodal (see the screening pilot).

`results.csv` has every run; `runs/` has each transcript, CPU ledger, result and final solution.
