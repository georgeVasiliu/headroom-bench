---
name: "innovation-eval"
description: "Run a pre-registered, budget-matched experiment testing whether innovation-generate/innovation-select beat a plain agent on verifier-scored problems, ending in adopt/reject."
---

# Innovation: evaluate

This skill decides whether the innovation skills earn their cost. The only acceptable evidence is a verified outcome on a new problem, against the strongest simple alternative, at matched budget. Three kinds of evidence don't count:
- **Model judgments of idea quality.** LLM ideas that reviewers rated more novel lost that edge after 100+ hours of expert execution (Si, Hashimoto & Yang 2025).
- **Historical breakthroughs.** Claude recognized 173 of 175 anonymized historical cases, so rediscovering them tests memory.
- **Comparisons at unequal budgets.** These measure compute, not method.

**Kill criterion, fixed in advance:** a component (the full pipeline, or either skill alone) is adopted only if it beats a plain agent given the same budget, tools and verifier access, on the primary verified metrics, where "beats" is defined in step 3.

**Cost:** arms × tasks × repetitions × budget per run. For example, 5 arms × 3 tasks × 3 repetitions × 1.5M tokens ≈ 68M tokens; the primary comparison alone (A4 and P) is about 27M. State the total and get the user's acceptance before the first run.

## Roles

The main session is the orchestrator. It never generates, selects, rates or implements ideas. It only writes files, dispatches fresh subagents, meters budgets, runs verifiers and analyzes results. It dispatches every stage of every arm directly, so the protocol works whether or not subagents can spawn their own. Each stage runs in its own fresh subagent, which receives only that stage's inputs.

## 1. Tasks

**Primary tasks** need all of these:
- an automated verifier that returns a number;
- a held-out split;
- a baseline score;
- no recallable answer. Use a private problem, or shift a public one (new instance distribution, new parameters). In a test of this protocol, the planner recognized a published bin-packing setup from a one-sentence description.

Use at least 3 primary tasks for an adoption decision. Examples:
- a statistic that predicts a solver's verdict, scored by held-out AUC;
- heuristic design on a private or shifted instance distribution;
- performance work scored by a benchmark.

**Secondary tasks** may use model or human scoring, so they never decide adoption. An architecture hindcast is one:
- freeze the documentation as it stood at decision time;
- write down the realized outcomes first;
- have a fresh subagent score proposals blind to which arm made them.

**Attack the verifier before pre-registering.** List ways an arm could score well without doing the intended thing, and add an enforced rule against each. Common exploits:
- solving the instance inside a "statistic" (complete or local search, calling a solver);
- seeing future inputs in an online task;
- fitting many free constants to the dev split;
- reading test labels;
- exploiting generator quirks;
- runtime blow-ups.

Common enforced rules:
- per-instance time caps;
- a process-isolated interface that hands over inputs one at a time;
- banned operations and imports;
- a cap on fitted parameters;
- instance transformations that remove generator artifacts.

Then have a second, fresh subagent attack the rules themselves. In both test runs of this protocol the planner found loopholes in the stated verifier, and one plan left a loophole open even after attacking it.

**Custody of the test set.**
- The user generates the test-set seed offline and puts only its hash in the pre-registration.
- With a user-held seed, nothing an arm can read contains the seed.
- If the user isn't available, the orchestrator generates the seed with a script, writes it to a file outside the project that no arm is told about, and records only the hash. This custody is weaker, because subagents can read any file the session can. Say so in the report.
- The test set is generated only after every run has finished.

## 2. Arms

All arms get the same model, the same tools and the same total token budget per run.

| arm | what runs |
|---|---|
| **P plain agent** (primary comparator) | One agent with the task, the full budget, the tools and the dev-split verifier. It iterates freely. This is what the user would get without the skills. |
| A1 verbalized sampling | A fresh subagent writes N approaches, each with the probability a typical expert would propose it. A fresh rater subagent picks one from the list alone, then hands it to the implementer. |
| A2 generate only | `innovation-generate` steps 1–3: a framer subagent, the move subagents, and an assembler subagent that runs step 3 with a script for ids and shuffling. Then a fresh rater picks one and hands it to the implementer. |
| A3 select only | A1's candidates go to `innovation-select` in a fresh subagent, then to the implementer. |
| A4 full | A2's framer, move and assembler stages (no rater), then `innovation-select` in a fresh subagent, then the implementer. |

- **Implementer.** In A1–A4 it is a fresh subagent with the same prompt, tools and dev-verifier access in every arm, and it gets the arm's remaining budget. Only the idea, or the order of ideas, differs.
- **Budget metering.**
  - Put an explicit token cap in every stage prompt, including P's single prompt.
  - After each stage, read the usage the harness reports. Stop dispatching an arm's remaining stages once its cumulative usage reaches the cap, and score what it has.
  - A stage can't be stopped at an exact token count. Where the harness supports it, cap each stage's turns, or stop a stage that overruns. Runs can still overshoot. Any run whose total exceeds the budget by more than 10% is scored and flagged, and the primary analysis is repeated with flagged runs excluded.
  - If an arm finishes far under budget, let its implementer use the rest.
- **Minimum budget.** In testing, the six move subagents plus the selector cost about 0.67M tokens at 5 candidates per move. That figure excludes the framer and assembler, and the default is 8 per move. Measure real stage costs with one dry run on an unrelated toy problem. Then set a budget that leaves A4's implementer a meaningful share; that will likely be 1.5M tokens per run or more.

Optional ablations of A4:
- no M5;
- no isolation (all moves in one context);
- no rival or divergent-observable step.

## 3. Pre-register → `eval/PREREG.md`, before any run

Record:
- tasks and verifier commands;
- the anti-gaming rules and the result of the red-team pass on them;
- the dev and test splits, and the test-seed hash;
- arms, prompts and budgets;
- **per task:** the primary metric, its direction, and the smallest effect that counts (SESOI) in that metric's units (e.g., +0.02 AUC, −1 bin, −5% runtime).
- **standardized difference:** for each paired run, d = (arm − comparator) ÷ that task's SESOI, signed so positive means better. Tasks use different metrics, so all pooled statistics use d, never raw differences. d = 1 is an effect that counts.
- **"beats":** pooled one-sided exact sign-flip p below its threshold (0.05 for the primary, Holm-adjusted for secondaries) and mean d ≥ 1.
- **repetitions per arm per task.** LLM runs can't be seeded, so these are independent runs. The pooled tests use every task × repetition pair, so with n pairs in total the smallest one-sided exact sign-flip p is 2⁻ⁿ. That must be below your smallest Holm threshold: with 6 secondary tests it is about 0.008, so n ≥ 7 pairs, e.g. 3 tasks × 3 repetitions = 9. That is a floor, not enough power. If the dry run shows high run-to-run variance, add repetitions.
- the analysis plan;
- the kill criterion, verbatim.

Changes after the first run are appended as dated amendments, with reasons.

## 4. Run

For each task × repetition × arm:
1. Dispatch the stages.
2. Run the verifier yourself, not in any arm's subagent.
3. Log one row to `eval/results.csv`:
   `task,arm,rep,tokens_used,wall_s,primary_metric,secondary_metrics,chosen_candidate_id,chosen_move,dead_end_rate,notes`

Rules for every run:
- No model grades a primary metric.
- Crashes are logged as failures, with their cost. Never rerun one silently.
- `chosen_move` is read from `gen/provenance.csv` after scoring.
- The test set is generated only after every run has finished.

## 5. Analyze → `eval/REPORT.md`, failures first

**Primary:** A4 vs P, paired by task and repetition. Report:
- per task: the mean raw difference in that task's units, with its range;
- pooled: the mean standardized difference d, a 95% bootstrap CI that resamples repetitions within each task, and the one-sided exact sign-flip p over all pairs;
- the decision under the pre-registered definition of "beats";
- any task where A4 is worse than P by at least its SESOI. A pooled win carried by one task must be stated as such.

**Secondary hypothesis tests**, Holm-corrected:
- A3 vs P and A2 vs P, which can each justify adopting one skill alone;
- A4 vs A1, which asks whether the value lies in the ideas;
- each ablation vs A4.

**Descriptive only**, with no p-values:
- dead-end re-proposal rate by arm;
- tokens per unit of improvement;
- which moves produced the winning candidates.

Report effect sizes, not just p-values. Below the pre-registered repetitions, every result is a pilot. A cheap exact verifier plausibly favors plain iteration, since an agent can try many variants. Say which kind each task was, and don't generalize a null result to tasks without such verifiers.

## 6. Decide

Exactly one of these applies:
1. **A4 beats P:** adopt the pipeline. Report the effect, its CI, the cost per unit of gain, and the Holm-corrected secondaries that show which part earns it.
2. **A4 does not beat P, but A3 or A2 does (Holm-corrected):** adopt only that component. If both do, adopt the one with the larger effect. Adopting generate alone means running `innovation-generate` in generation-only mode, then having a fresh rater subagent choose from `handoff/candidates.md`, as in arm A2. Say which one was adopted.
3. **Nothing beats P:** adopt nothing. Record the result in the dead-end registry, with the conditions under which a retest would be worth it.

## Evidence status

**External evidence**
- The ideation–execution gap (Si, Hashimoto & Yang 2025).
- Evaluator-driven discovery (AlphaEvolve, Novikov et al. 2025).
- Verbalized sampling (Zhang et al. 2025).

**From a historical re-coding and from testing these skills**
- Model coders recognize anonymized historical cases.
- An effect found with same-coder labeling did not replicate under independent coding.
- An earlier version of this protocol omitted the plain-agent comparator.
- Planners left verifier loopholes open.

**Not yet known:** whether A4 beats P. Finding that out is this skill's purpose.