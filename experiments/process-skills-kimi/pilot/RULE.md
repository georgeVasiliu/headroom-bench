# Kimi pilot: rule (committed before any run of this phase)

20 plain-arm runs on `moonshotai/kimi-k3.1-pro` (full-precision hosts, DeepInfra first): the 5 tasks of
`experiments/process-skills`, 4 runs each, same budgets. Spec: `spec.json`.

Purpose: cost per run, and whether these tasks still leave room on a stronger model. No other arm runs.
These runs are never used as confirmatory data.

    n = (best_score - baseline) / (best_known - baseline)      (tasks/reference.json)

A task stays in the pool for the replication if, over its four runs, the median n is at most 0.95
and at most one run has n <= 0.05. Same rule as the first experiment's pilot.

If fewer than 3 tasks stay, the replication does not run on this task set.
