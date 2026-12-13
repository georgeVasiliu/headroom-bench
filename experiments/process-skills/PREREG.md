# Pre-registration: confirmatory experiment

Written 12 December 2026, before any confirmatory run. Changes after this commit are deviations and will be listed as such. Paths below were updated on 13 December 2026 when the repository was reorganised; file contents and hashes are unchanged.

## Question

Does a method instruction make an AI coding agent reach better solutions to open construction problems than the same agent with no method?

## Design

- **Arms (6):** P plain; B brainstorm 10 approaches then pick; N one-sentence nudge; S1 `disposition`, S2 `kill-loop`, S3 `reformulate` (skill files). Texts: `headroom/prompts.py`, `skills/`.
- **Tasks (5):** `acorr`, `apdisc`, `intercal`, `polypack`, `snake`, chosen by a plain-arm-only rule fixed in advance (`pilots/2026-12-09-variance-dsflash/`, in this folder).
- **Runs:** 16 per task and arm = 480. One block = one task repetition with all six arms in random order. Run folders carry no arm label.
- **Model:** `deepseek/deepseek-v4.1-flash-1017` through OpenRouter, 8-bit hosts only, DeepInfra first.
- **Budgets per run:** 240 CPU-seconds, 100,000 tokens (each counted once), 60 turns. Enforced by the harness.
- Everything above is in `spec.json`.

## Outcome

Per run: n = (best_score - baseline) / (best_known - baseline), where best_score is the best valid `solution.txt` at the end of any turn, scored by the harness (`tasks/reference.json` for the other two; each task folder holds the solutions that score them). It cannot fall below 0. The test uses only which run of a pair scored higher, so it does not depend on best_known.

## Hypotheses and test

Five hypotheses: each of B, N, S1, S2, S3 reaches higher n than P.

- One pair per block: d = n(arm) - n(P).
- One-sided exact sign test on the signs of d; ties are dropped.
- Holm correction over the five tests. **"Beats plain" = adjusted p <= 0.05 and mean d > 0** (so a few collapses cannot hide behind many small wins).
- One analysis, after all 80 blocks. No interim look.
- Code: `analysis/confirm.py`, written and tested before the runs.

## Missing data

- A run that fails for service or sandbox reasons is repeated up to twice in a new folder. If still void, its pair is left out; if the plain run is void, the block is left out for every arm.
- No run, task or arm is dropped for its score.
- If the experiment cannot be finished, completed blocks are analysed the same way and the result is labelled incomplete.

## Power (simulated from the pilot, `analysis/power.py`)

Chance of detecting a method that lifts a share f of runs to the best known score: f = 0.3: 0.65; f = 0.4: 0.92; f = 0.5: about 1.00. False-positive rate: 0.01.

A result of "no arm beats plain" will therefore rule out large effects only.

## Reported without a claim

Every run scoring above the best known solution is listed and inspected by hand (better construction, or a hole in the verifier), and kept either way. Per arm and task: wins, losses, ties, mean d; arm against arm; tokens and CPU used; share of runs stopped by a budget. Whatever the direction.

## Limits known now

One model, one budget, five tasks of one kind, three skills written by the experimenter. Pilot runs are excluded, as is a six-run check on `tricover` that every arm receives its instruction. The pilot had six runs per task, so the power figures are rough.

## Frozen files (sha256, first 16 hex digits)

- `skills/disposition.md` `d9ff502c643d0b63`
- `skills/kill-loop.md` `443e0548c036d19d`
- `skills/reformulate.md` `796b0836248a6d34`
- `headroom/prompts.py` `eb0a8e684703c499`
- `experiments/process-skills/spec.json` `c00d697b5568acae`
- `analysis/confirm.py` `4688554e676f9511`
- `tasks/reference.json` `198e36b85e1fa184`
