# Do "innovation skills" beat brainstorming? — replication archive

**Result: not shown.** No skill was demonstrated to beat plain brainstorming. The experiment was stopped by the experimenter after 12 of 72 pre-registered confirmatory runs, so the pre-registered test was never computed. Everything below is descriptive, from 48 completed and independently re-scored runs.

This archive holds what a third party needs to check that statement and to rerun the experiment.

## 1. What was done

The project asked whether short instruction files ("skills") given to an AI coding agent make it more innovative than (a) the same agent with no instructions and (b) the same agent told to brainstorm.

It ran in two phases.

**Phase 1 (September–October 2026): historical dataset.** A dataset of historical breakthroughs was coded for the mental operation behind each one, by two independent passes. The aim was to derive skills from what the data showed. Outcome:

- Operation labels were not reliable enough to use (agreement κ = 0.52); the label for "contradicts a held belief" was (κ = 0.81, n = 75).
- The main hypothesis did not replicate: pass A p = 0.0009, pass B p = 1, consensus p ≈ 0.096.
- Blinding of the coder failed in 173 of 175 cases (the coder recognised the breakthrough).
- Three skills came out of it (`innovation-generate`, `innovation-select`, `innovation-eval`; see `installed_skills/`). In small tests, the first two did not beat plain prompting at equal token cost.

Only the packets in `phase1/` survive; the intermediate working files were lost when the cloud container was replaced. Phase 1 can be audited from those packets but not fully rerun from this archive.

**Phase 2 (26 November 2026): benchmark.** "Innovation" was defined operationally: a verified score above what the obvious approach reaches, on open mathematical construction problems with exact script-checked scores and no recallable answer. Three new, much shorter candidate skills were written before any task existed, then compared against the two baselines under a fixed compute budget. This is the phase the archive lets you rerun.

## 2. Phase 2 design

**Arms**

| Code | Arm | What the solver is told beyond the common task text |
|---|---|---|
| P | plain | nothing |
| B | brainstorm | write 10 approaches to `brainstorm.md`, pick the most promising, pursue it |
| N | nudge | one sentence: ask what restricted family of solutions could be searched exhaustively (added after the dry run) |
| S1 | eliminative-stance | follow `bench/skills/disposition/SKILL.md` |
| S2 | kill-loop | follow `bench/skills/kill-loop/SKILL.md` |
| S3 | reformulate-first | follow `bench/skills/reformulate/SKILL.md` |

The exact prompt text is in `bench/harness/setup.py`, and the prompt each run received is saved as `TASK.md` in its run folder.

**Solver.** Each run is one sub-agent of a Claude coding session, configured model `claude-fable-5-2` (the model that served a given turn can differ from the configured one; the logs record only the configured id). It gets a private folder with `problem.md`, `verify.py`, and a weak valid `solution.txt`.

**Budget.** 240 CPU-seconds in total per run, enforced by `bench/harness/run.py` (cumulative ledger, per-process CPU limit, 2 GB memory limit, one run at a time). Scoring with `verify.py` is free. Solvers were told: no web, nothing outside the folder, about 40 tool calls. Token use was recorded but not capped (roughly 60k–125k per run).

**Blinding.** Run folders have neutral names (`w001`…); the arm is only in `hidden/map_<phase>.json`. Skill arms see the skill as `method.md`.

**Stages**

1. *Dry run*: 4 tasks × 5 arms × 1 run (no N arm yet). Purpose: cost and headroom. Excluded from any confirmatory claim.
2. *Screening*: 8 new tasks × 2 plain-arm runs. A task was kept if at least one plain run fell short of the best known score by ≥ 25% of (builder's best − builder's local search). Rule fixed before any screening score was seen. Skill arms played no part.
3. *Confirmatory*: 3 kept tasks × 6 arms × 4 repetitions = 72 runs, pre-registered in `hidden/prereg.md`. Only the first batch (12 runs: one repetition of `tricover` and of `snake`) completed.

## 3. Results

All scores were re-computed with the master verifiers (`results/all_runs.csv`). Higher is better.

**Dry run** (one run per cell)

| Task | P | B | S1 | S2 | S3 |
|---|---|---|---|---|---|
| `lpack` | 4.39533 | 4.39587 | 4.39587 | 4.39617 | 4.39617 |
| `c45free` | 238 | 238 | 238 | 238 | 238 |
| `trisect` | 112 | 121 | 121 | 121 | 118 |
| `zdet` (×10¹⁵) | 1.424 | 1.477 | 2.148 | 2.148 | 2.148 |

**Screening** (two plain runs per task)

| Task | Plain 1 | Plain 2 | Builder's best | Outcome |
|---|---|---|---|---|
| `tricover` | 12,608 | 13,147 | 13,150 | kept |
| `acorr` | 6,896,821 | 6,620,142 | 6,304,019 | kept |
| `snake` | 226 | 211 | 221 | kept |
| `apdisc` | 231,107 | 255,689 | 254,906 | dropped by the rule |
| `dvec` | 520 | 518 | 522 | dropped |
| `intercal` | 1,500 | 1,500 | 1,100 | dropped (tie) |
| `sumprod` | 8,551 | 8,551 | 8,551 | dropped (tie) |
| `polypack` | 299 | 299 | 294 | dropped (tie) |

**Confirmatory, batch 1 of 6** (one run per cell)

| Task | P | B | N | S1 | S2 | S3 |
|---|---|---|---|---|---|---|
| `tricover` | 12,626 | 12,610 | 13,151 | 13,154 | 13,140 | 13,151 |
| `snake` | 218 | 223 | 228 | 213 | 209 | 215 |

**What this supports, descriptively**

- Headroom was rare: on 7 of 12 tasks every arm, or both plain runs, reached the same score. The plain agent found most structural constructions unprompted.
- Skills against brainstorming over the six full-arm blocks: two large wins (`zdet`, `tricover`), one loss (`snake`), three ties.
- The three skills never separated from each other.
- The one-sentence nudge matched or beat every skill in both blocks where it ran.

**What it does not support:** any claim that a skill beats brainstorming. Almost every cell is a single run, and `tricover` alone varies by about 540 points between two plain runs.

## 4. Known flaws and deviations

Read these before relying on any number.

1. **Stopped early.** 12 of 72 confirmatory runs. No `acorr` confirmatory data. The 12 runs of batch 2 were cancelled mid-run; their folders are included and marked `cancelled_mid_run` in `results/all_runs.csv`, and must not be scored as results.
2. **Solver context was contaminated, equally across arms.** Every sub-agent, including the plain arm, received a block of the experimenter's personal memory in its context. That block mentioned his research programme ("Intelligence = Elimination"). It may have primed all arms toward elimination-style thinking and so narrowed the gap between arms. The block is redacted in `transcripts/`; a replication should run solvers without it.
3. **The runner was patched three times during the experiment.**
   - After dry-run batch 1: a run stopped from outside is now charged; concurrent runs in one folder are refused.
   - Before screening: a 2 GB memory limit was added.
   - After confirmatory batch 1: CPU used by sub-processes of a stopped run is now charged; the wall-clock cap was loosened.
   Runs affected by the unpatched holes reported the uncharged time themselves (under 30 s each). `bench/harness/run.py` is the final version; earlier versions were not kept.
4. **`zdet` and `trisect` were retained knowing skill-arm results**, so they are secondary only. By the plain-arm-only rule neither would have qualified.
5. **The screening rule misfired on `apdisc`.** Its two plain runs used different methods and landed 10% apart, which is the spread the test needs, but the threshold was inflated by a very weak builder baseline. It was dropped anyway because the rule was fixed in advance.
6. **Rule compliance was on trust.** Web and off-budget compute were forbidden by prompt only. A post-hoc audit of the logs (`results/tool_audit.csv`) found no web or memory calls by any solver, and 8 solver runs with one Python invocation outside the runner or verifier (the ones inspected were empty heredocs that ran no code). The audit is a pattern match, not a proof.
7. **Scorers were reviewed by reading**, by the same session that ran the experiment, plus the builders' own fuzz tests. No independent red-team was run.
8. **Machine contention.** 2 cores shared by 10–12 concurrent runs. The budget is CPU time, so this should not bias scores, but wall time was 4× CPU time or worse.
9. **Solvers compiled C** from inside budgeted scripts. This was allowed for every arm; a replication machine needs `gcc`.
10. **One domain, one model, one budget.** Discrete construction problems, 240 CPU-seconds.

## 5. What is in the archive

| Path | Contents |
|---|---|
| `bench/tasks/<task>/` | The 12 tasks as solvers saw them: `problem.md`, `verify.py`, `baseline.txt`, `baseline_score.txt` |
| `bench/skills/` | The three candidate skills (S1, S2, S3) |
| `bench/harness/run.py` | Budgeted runner |
| `bench/harness/setup.py` | Creates blinded run folders and prompts |
| `bench/harness/rescore.py` | Re-scores every run; regenerates `results/all_runs.csv` |
| `bench/runs/{dry,screen,conf}/wNNN/` | Every run folder as the solver left it: prompt, scripts, logs, final `solution.txt`, CPU ledger |
| `hidden/` | Material solvers never saw: arm maps, `prereg.md`, `batches_conf.json`, task builders' notes, calibration scripts and reference solutions, verifier generators and tests, two rejected task candidates |
| `results/all_runs.csv` | One row per run: phase, task, arm, status, re-verified score, CPU charged |
| `results/tool_audit.csv` | Tool-call counts per sub-agent log |
| `transcripts/` | Full logs of all 62 sub-agents (2 task builders, 20 dry, 16 screening, 24 confirmatory), personal memory block redacted; `INDEX.csv` maps files to runs |
| `installed_skills/` | The three Phase 1 skills |
| `phase1/` | Phase 1 packets: review packet, second-coder packet, pass-B results, two skill review pages |

Not included: the main session transcript, because it contains the experimenter's personal data. The run folders, maps and sub-agent logs are the primary record.

Absolute paths inside `hidden/map_*.json`, `TASK.md` files and transcripts point at the original machine (`/tmp/claude-0/.../scratchpad/bench/...`). The scripts in `bench/harness/` do not depend on them.

## 6. How to replicate

**Environment used:** Linux, 2 cores, 7 GB RAM, Python 3.13.18, numpy 2.5.3, scipy 1.18.1, networkx 3.7, gcc 13.3.

**Check the reported scores** (no agent needed):

```
python3 bench/harness/rescore.py > /tmp/rescored.csv
diff /tmp/rescored.csv results/all_runs.csv
```

**Rerun the experiment**

1. Create run folders. Seeds used: dry 101, screening 202, confirmatory 303.
   ```
   ARMS=P,B,S1,S2,S3 python3 bench/harness/setup.py dry2 1 101 c45free lpack trisect zdet
   ARMS=P python3 bench/harness/setup.py screen2 2 202 sumprod intercal snake tricover acorr apdisc polypack dvec
   python3 bench/harness/setup.py conf2 4 303 tricover acorr snake
   ```
   `setup.py` refuses to overwrite an existing phase folder, so use new phase names. It writes the arm map to `hidden/map_<phase>.json`. (The original dry run used an earlier prompt without the memory-limit sentence; the exact text is in `hidden/map_dry.json`.)
2. For each run folder, start one fresh agent with this prompt and nothing else: *"Read the file `<folder>/TASK.md` and carry out exactly what it says, obeying all of its rules. It is your complete assignment."* The agent needs file read/write and a shell. Do not give it web access or any user context.
3. Run arm-balanced batches. The original batches (two task-repetition blocks, 12 runs each) are in `hidden/batches_conf.json`. Keep concurrency low enough that wall time stays under 12× CPU time, or the runner's wall cap will kill runs.
4. Score with `rescore.py` (adapt the phase names), then apply `hidden/prereg.md`: per-task smallest difference of interest (124.5 `tricover`, 249,204 `acorr`, 8.5 `snake`), standardized difference per pair, one-sided exact sign-flip test over 12 pairs, Holm correction over 8 tests, "beats" = adjusted p < 0.05 and mean standardized difference ≥ 1.

**If you extend it,** the three changes most worth making are: more tasks with real headroom (most of ours saturated), at least 4 repetitions per cell, and an enforced sandbox instead of prompt-level rules.
