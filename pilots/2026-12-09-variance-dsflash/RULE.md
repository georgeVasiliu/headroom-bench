# Variance pilot: rule (committed before any run of this phase)

Phase `variance-dsflash`: 10 tasks (the 12 minus the two the screening classed as saturated), plain arm only, 6 runs each, on `deepseek/deepseek-v4.1-flash-1017`. Budgets per run: 240 CPU-seconds, 100,000 tokens, 60 turns. Spec: `spec.json`.

Two things differ from the screening, and will stay fixed for the confirmatory runs:

- **Outcome:** the best valid `solution.txt` at the end of any turn (`best_score`), not the final file. The prompt says so.
- **Upstream:** requests are restricted to full-precision-8-bit (`fp8`) hosts, DeepInfra first.

Purpose: per-task spread of the plain arm, as input to the power analysis, and the confirmatory task pool. No skill arm runs.

    n = (best_score - baseline) / (best_known - baseline)      (tasks/reference.json)

A task enters the confirmatory pool if both hold over its six runs:

- median n <= 0.95 (room above the plain agent), and
- at most one run has n <= 0.05 (the agent usually gets somewhere).

A void cell counts as n = 0. These runs are never used as confirmatory data.
