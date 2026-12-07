---
name: "innovation-generate"
description: "Generate a wide set of non-obvious candidate approaches or hypotheses for a hard technical or research problem via isolated subagents (belief deletion, move bans, distant mechanisms, anomalies), with no judging."
---

# Innovation: generate

Your job is to widen the space of candidate approaches, not to judge them. Judging happens later, in a different context (`innovation-select`).

Principle: generation widens the space by eliminating assumptions; selection narrows it by eliminating candidates against tests declared in advance. Keep the two apart. A generator that discards ideas for sounding implausible or unfamiliar drifts toward the most typical answer. Aligned language models already lean that way: preference data favors familiar text, and post-training sharpens that preference into mode collapse (Zhang et al. 2025).

**Cost:** about 7 subagents (six moves and a selector), each with a large fixed overhead. Unless the user already asked for a thorough multi-agent run, state the expected cost (several hundred thousand tokens) and proceed only once they accept.

In one test on a CI-pipeline problem (run with 5 candidates per move and only exact-duplicate merging):
- the skill's 30 ideas contained 5–6 distinct mechanisms that appeared in no other set;
- each of three plain 30-idea lists contained 3–4 such mechanisms;
- generation cost at least 5–6× the tokens of one plain list (move subagents only; framing and assembly weren't metered);
- per token, another plain list found new ideas faster.

Whether the skill's extra ideas are better ideas is unknown. `innovation-eval` measures that.

## 0. Inputs

Collect from the conversation and project files:
- the problem;
- a success criterion, preferably a number;
- hard constraints;
- the verifier, if any (tests, benchmark, metric script, proof checker, recorded outcomes);
- the dead-end registry, if any. Look for files named like `dead-end*`, `dead_end*`, `rejected*` or `graveyard*`. Approaches the user says they already tried count as dead ends.

If the success criterion is missing, ask once. If you can't ask, for example because you are running as a subagent, write your best guess and mark it `ASSUMED`.

Work in `innovate/<short-slug>/` with two subfolders:
- `gen/`: generation internals. The selector never sees these.
- `handoff/`: only what the selector gets.

## 1. Frame the incumbent → `gen/frame.md`

1. **Brief.** The problem, success criterion, hard constraints and known facts. Facts are measurements everyone agrees on, without their interpretation.
2. **Incumbent approaches.** 3–7 approaches people use or would try first, each with where it fails.
3. **Belief ledger.** 5–15 beliefs practitioners treat as fixed, each as one falsifiable sentence. Cover:
   - the problem's cause;
   - the shape of a solution;
   - the allowed resources;
   - the goal;
   - how success is measured.

   Only beliefs people actually hold count; an open question is not a belief. Hard constraints are not beliefs, so leave them out.

   Why phrase beliefs this way: whether an idea contradicts a held belief was a judgment two independent Claude coding passes reproduced (κ 0.81 over 75 doubly coded historical cases). Labels like "transformational" fell below the pre-registered reliability bar (κ 0.52 vs 0.6).
4. **Anomalies.** Raw observations the incumbent explanation fits badly, with no explanation attached. A fact that fits the incumbent belongs in the brief.
5. **Conventional base.** The 3–5 most proven components a good new idea would probably keep.
6. **Dead ends.** One line each, or "none".

## 2. Run the moves in isolated subagents → `gen/moves/<move>.md`

Spawn one fresh subagent per move, all in the same turn. Give each one only:
- the brief;
- the dead ends;
- its move's **Gets**;
- its prompt;
- the shared output format;
- the file path to write to.

Never pass a subagent other moves' output, your own favorite solution, or the incumbent's explanation of the anomalies. Why: shown examples cause fixation in human designers (Wadinambiarachchi et al., CHI 2024), and a shared idea source made human writers' stories more alike (Doshi & Hauser 2024). Applying either finding to model subagents is an analogy.

Default: 8 candidates per move. Overhead is per subagent, so on a tight budget run fewer moves rather than fewer candidates.

**Shared output format** (append to every move prompt):
> Return N candidates. Candidates that violate a hard constraint are wasted. Repeating a dead end is wasted unless you say what differs from the recorded failure.
>
> For each candidate, write:
> - **claim:** one sentence.
> - **mechanism:** at most 80 concrete words on how it works.
> - **assumes:** what must be true.
> - **replaces:** which current element it replaces, or "adds".
> - **p_typical:** your estimate of the probability that a typical expert in this field would propose it.
>
> Refer to beliefs, approaches and facts in words, never by list numbers. Don't rank, filter or evaluate, and don't write about how promising an idea is. Describe mechanisms, not significance.

**Tail requirement.** For moves M1–M5 only, add: "At least half your candidates must have p_typical below 0.10." This is adapted from verbalized sampling, which recovers diversity by having the model state probabilities for its candidate outputs; a probability threshold tunes how far into the tail it goes (Zhang et al. 2025). p_typical is a self-estimate. It steers sampling; it doesn't measure anything.

### M1 Delete a belief
- **Gets:** conventional base, belief ledger.
- **Prompt:** "For the beliefs below, assume each one in turn is false. What solutions become possible that the belief excluded? Spread your candidates across different beliefs. Keep everything not needed for the deletion conventional."

### M2 Ban a move
- **Gets:** incumbent approaches.
- **Prompt:** "Forbid the central technique or resource that the incumbent approaches share, and solve the problem anyway. Then do the same with a different ban. Say what you banned for each candidate."

### M3 Distant mechanism on a conventional base
- **Gets:** conventional base.
- **Prompt:** "Find fields far from this one that solve a structurally similar problem. For each candidate, explain in the mechanism which mechanism you took and how it maps onto this problem. Keep the conventional base, except for the one element the imported mechanism replaces."
- Why: in 17.9M papers, the highest-impact work combined highly conventional reference pairings with an intrusion of unusual ones (Uzzi et al. 2013). Applying this to design components is an analogy.

### M4 New channel
- **Gets:** nothing beyond the brief.
- **Prompt:** "Which quantity, if it could be observed, measured or computed cheaply, would make this problem easy? For each, give a concrete way to obtain it and what the solution looks like once you have it."

### M5 Anomaly without explanation
Skip this move if there are no anomalies.
- **Gets:** the raw anomalies.
- **Prompt:** "Here are observations the current understanding explains badly. Without reaching for the usual explanation, what would have to be true for all of them to happen? For each such hypothesis, give the solution that follows."

### M6 Extend (control)
- **Gets:** incumbent approaches, conventional base.
- **Prompt:** "Give the strongest conventional next steps: refinements, scaling, better engineering of what already works."
- Why: the selector needs strong conventional options to compare against; without them, unconventional ideas win by default.

**If you cannot spawn subagents:**
- Run the moves one at a time. Finish each move completely before you read the next move's prompt.
- Don't sketch ideas for several moves up front; that turns six moves into one brainstorm with six labels.
- Write each move's output to its file before starting the next, and don't consult earlier move files.
- Mark the run `isolation: degraded`.

## 3. Assemble without judging quality → `handoff/candidates.md`, `handoff/brief.md`, `gen/provenance.csv`

1. **Merge same-mechanism candidates.** Moves converge: in testing, 30 candidates held only 20–21 distinct mechanisms. When two candidates share a core mechanism (implementing one essentially implements the other), keep the version with the most concrete mechanism text. That is a choice about detail, not merit. Candidates that share a goal but differ in mechanism stay separate.
2. **Ids and order.** Use a script, not your own choice. For example, Python's `random` can assign each candidate a random 3-letter id and shuffle the order.
3. **`handoff/candidates.md`.** Each entry gets id, claim, mechanism, assumes and replaces. Remove:
   - move names, p_typical values and frame-number references;
   - promotional words: revolutionary, breakthrough, paradigm, novel, innovative, transformative, disruptive, elegant, radical, unprecedented, game-changing, groundbreaking.

   This is a precaution. In the historical re-coding, Claude's "transformational" labels correlated with the originator's fame in every coding pass (the direction is unresolved and the effect wasn't significant after correction). Whether promotional words sway a selector wasn't tested.
4. **Registry matches.** Mark a candidate that matches a dead-end registry entry with `[registry: <entry>]`. Don't delete it.
5. **`handoff/brief.md`.** Copy the brief and the dead ends from `gen/frame.md`, and nothing else.
6. **`gen/provenance.csv`.** Columns: `id,move,p_typical,merged_count`.

## 4. Hand off to selection in a fresh context

Spawn a fresh subagent with:
> "Use the innovation-select skill. Read only `innovate/<slug>/handoff/candidates.md`, `innovate/<slug>/handoff/brief.md` and the dead-end registry at <path, or `innovate/dead-ends.md`>, which you may append to. Success criterion: <…>. Verifier: <… or none>. Budget: <…>."

Add no opinions about candidates.

Why a fresh context: in the historical re-coding, an effect found when one coder labeled both predictor and outcome (p=0.0009) disappeared under independent coding (pass B p=1; adjudicated consensus p≈0.1). Separating producer and judge is a precaution against that kind of contamination.

If you cannot spawn subagents, stop. Deliver `handoff/candidates.md` marked `UNSELECTED`, and tell the user to run `innovation-select` on `handoff/` in a new session.

**Generation-only mode.** If the user asks for generation only, or an evaluation protocol asks for it, stop after step 3. Deliver `handoff/candidates.md` marked `UNSELECTED`, and say who should choose.

## 5. Report

Give the user the path to `handoff/`, the candidate counts before and after merging, and the selector's result. Add no ranking of your own.

## Evidence status

**External evidence**
- Typicality bias and verbalized sampling (Zhang et al. 2025).
- Conventional base plus atypical intrusion (Uzzi et al. 2013).
- Fixation in human designers (Wadinambiarachchi et al. 2024).
- Homogenization of human writing (Doshi & Hauser 2024).

**From a 175-case historical re-coding** (random draws from Wikipedia timelines; all coders were Claude; 173/175 cases recognized despite redaction)
- Operator categories fell below the reliability bar, so the moves here are generation tools, not validated types.
- "Contradicts a held belief" was reproducible.
- An effect found with same-coder labeling did not replicate under independent coding.

**From testing this skill (one problem)**
- It produced more mechanisms absent from plain lists, at a higher token cost per new mechanism.
- That test can't rank the moves.

**Untested:** whether the skill, or any move, yields better verified outcomes. `innovation-eval` tests this.