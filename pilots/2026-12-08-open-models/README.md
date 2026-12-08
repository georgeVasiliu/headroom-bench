# Pilot: open-weight models, plain arm (8 December 2026)

**Not evidence for or against any skill.** One run per cell, plain arm only, run to see where open-weight models land on two v1 tasks and whether the harness works against a live service.

## Setup

- Tasks: `tricover` and `snake` from v1.
- Arm: plain (no method text).
- Budgets per run: 240 CPU-seconds, 100,000 tokens (each token counted once), 60 turns, and a cost backstop of 800,000 billed tokens.
- Models served through OpenRouter, default sampling settings, no seed.
- Harness at the commit that adds this folder.

## Results

Higher is better. v1 reference, plain arm with the model v1 used: `tricover` 12,608 to 13,147 (builder's best 13,150); `snake` 211 to 226 (builder's best 221). Baselines: 560 and 8.

| Model | `tricover` | `snake` | Cost of the two runs |
|---|---|---|---|
| qwen/qwen4-35b-a3b | 12,640 | 8 (never saved a solution) | $0.07 |
| deepseek/deepseek-v4.1-flash-1017 | 13,150 † | 204 † | $0.03 |
| z-ai/glm-5.4 | 13,147 † | 193 | $0.71 |
| moonshotai/kimi-k3.1-pro | 13,147 | 206 | $1.02 |
| deepseek/deepseek-v4-pro-0813 | 10,586 † | 8 † | $0.87 |
| qwen/qwen3.8-2.4t-a95b | 13,151 | 166 † | $1.48 |

† Stopped by the cost backstop, not by the model or its token budget.

`results.csv` has every run; `runs/` has each run's transcript, CPU ledger, result and final solution. Every saved solution re-scores to its recorded value with the v1 verifier.

## What it shows

- **`tricover` is near its ceiling for open-weight models too.** Four of six reached 13,147 to 13,151 unprompted, including a run that cost under two cents. The two outcomes seen in v1 (about 12,600 or about 13,150) appear again.
- **`snake` has spread and no ceiling.** Scores run from 166 to 206, all below v1's 211 to 226.
- **The cost backstop spoiled five of twelve runs.** Three of them stopped with most of their CPU budget unused (39, 21 and 202 of 240 seconds), so those cells measure the backstop, not the model. Billed tokens ran 9 to 17 times the token budget's count.
- **Cost per run differs by a factor of about 50** between the cheapest and the dearest model here, with no matching difference in score.

## What it does not show

- Anything about skills, nudges or brainstorming: only the plain arm ran.
- A ranking of these models: one run per cell, and `tricover` alone moved by about 540 points between two identical runs in v1.
