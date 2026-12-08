# Screening rule (written and committed before any run of this phase)

Phase `screen-dsflash`: all 12 v1 tasks, plain arm only, 3 runs each, on `deepseek/deepseek-v4.1-flash-1017`. Budgets per run: 240 CPU-seconds, 100,000 tokens (each counted once), 60 turns, no cost backstop. Spec: `spec.json`.

Purpose: find which existing tasks leave this model room to improve. No skill arm runs, so nothing here can favour a skill.

For each run, the normalised score is

    n = (score - baseline) / (v1_best - baseline)

with `baseline` and `v1_best` from `v1_reference.json` (the task's starting score, and the best valid score any completed v1 run recorded). An invalid final solution or a void cell counts as n = 0.

A task is classed from its three values of n:

- **headroom**: max(n) - min(n) >= 0.02, or median(n) <= 0.95.
- **saturated**: all three n >= 0.98.
- **unclear**: anything else.

Only "headroom" tasks are candidates for the confirmatory pool. This rule decides candidacy, not the final selection, which will be pre-registered with the power analysis.
