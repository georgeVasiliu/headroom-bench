---
name: "innovation-select"
description: "Adversarially choose among substantial candidate approaches: pre-declared kill criteria, strongest rival and cheapest decisive test per survivor, cheap tests run, eliminations recorded, no credit for novelty."
---

# Innovation: select

Your job:
- eliminate candidates that fail;
- recommend the ones with the highest expected verified value;
- order the tests that would settle it.

Be the hostile reviewer, not the advocate. A candidate survives because its mechanism holds up and a cheap test could show it wrong, not because it sounds new.

**Cost:** in testing, earlier versions of this skill used 1.4–1.8× the tokens of plain Claude on the same task and 1.8–8.5× the wall time, and reached the same top recommendation each time. This version runs a cheap test for every testable candidate, so expect at least that.

## 0. Preconditions

**You must not have generated these candidates.** If they were produced earlier in this conversation, by you or by subagents you briefed:
- Stop, and hand this skill and the candidate file to a fresh subagent.
- If you can't, tell the user to run this skill in a new session.

Separating producer and judge is a precaution. In a historical re-coding, an effect found when one coder labeled both predictor and outcome (p=0.0009) disappeared under independent coding (pass B p=1; adjudicated consensus p≈0.1).

**Read only what you were handed:** the candidates file, the brief and the registry path. Don't browse sibling folders for generation notes or provenance. Don't try to work out which method, person or model produced a candidate. If provenance leaked anyway (move labels, author names, "AI-generated", confidence values), say so and give it no weight.

**Inputs:**
- candidates;
- brief (facts and constraints);
- success criterion;
- verifier, if any;
- dead-end registry path;
- budget.

If no registry path was given, write eliminations to `dead-ends.md` next to the candidates and say so. If the success criterion is missing, ask once. If you can't ask (for example, you are a subagent), write your best guess and mark it `ASSUMED`.

Write `selection.md` next to the candidates file.

## 1. Pre-register, before evaluating any candidate

Write a `Pre-registration` section that fixes:
- **Success criterion and verifier.**
- **Units.**
  - `value`: improvement toward the success criterion if the candidate fully works, on a 0–10 scale, where 10 means the criterion is met. Say what 10 means here.
  - `cost`: engineer-hours, or tokens/compute, for its decisive test.
- **Evidence budget per candidate,** the same for all. Example: "≤3 searches, ≤15 minutes of proxy testing". In the historical re-coding, adjudicators sided 254 to 39 with the only coding pass that came with sources, so evidence and merit could not be separated. Equal budgets reduce that confound.
- **Global kill criteria.** Examples: violates a verified fact or proof; violates a stated hard constraint.

After screening starts, change these only by appending an amendment with its reason.

## 2. Screen

Give each candidate exactly one decision.

**Eliminate**, only for one of these:
- It contradicts a verified fact or proof (cite it).
- It violates a stated hard constraint.
- It matches a dead-end registry entry without saying what differs from the recorded failure. If it does say what differs, it advances, with the entry attached.

**Park:** no test within the budget could decide it, or it describes no testable mechanism. Parked is not eliminated.

**Advance:** everything else.

These are not grounds for elimination:
- unfamiliar;
- contrary to standard practice;
- contrary to expert consensus without a verified counter-fact;
- "seems unlikely";
- odd framing.

In a random sample of 168 historical innovations, at least 16% contradicted the dominant view of their time. The sample holds only innovations that succeeded, so it shows that a familiarity filter loses some winners, not how many losers it catches.

## 3. For each advanced candidate, design the test that could kill it

- **prediction:** what it predicts that differs from the incumbent or best alternative.
- **strongest rival:** usually the incumbent, or the best conventional candidate in the list.
- **divergent observable:** the measurement where the candidate and its rival differ most. Prefer a distribution difference to a mean difference when that is sharper; Luria and Delbrück separated two theories by the variance of mutant counts.
- **cheapest decisive test:** the smallest prototype, benchmark, calculation, proof sketch, query or experiment that could kill it, with its cost.
- **kill criterion:** the exact result on the real verifier that eliminates it, written before any test runs.
- **proxy demotion criterion:** if a proxy will be used, the proxy result that would demote it.
- **contradicts which held belief?** From the brief and your knowledge of the field, name the belief practitioners hold that this candidate contradicts, or "none". This is descriptive, not a score.

## 4. Score

For each advanced candidate:
- **P(pass):** the probability it passes its decisive test, judged on mechanism and evidence.
- **value:** in the pre-registered units.
- **EV** = P(pass) × value.

Give no credit for novelty, elegance, ambition, paradigm-shift language, or resemblance to famous breakthroughs. In the historical re-coding, Claude's "transformational" labels correlated with the originator's fame in every pass. The direction is unresolved, but the risk of rewarding status is real.

Popularity, adoption and endorsements are not evidence of efficacy either. Sapolsky's 1972 history of the Polaris program found that the celebrated PERT method served as much to shield the program from outside interference as to manage it.

## 5. Run cheap decisive tests

If a decisive test can run here within the evidence budget, run it before finalizing. It can run on the real data, or on a synthetic or scaled-down proxy that exercises the same mechanism. Measurements beat estimates. In testing, proxy runs turned predicted risks into numbers; for example, one plausible-sounding candidate measured 4–5× slower than the incumbent.

- **Equal chances.** Give every advanced candidate the same chance at a cheap test. Where a candidate can't be tested cheaply, mark its score as an estimate. Don't compare estimated scores with measured ones as equals.
- **Label proxy results as proxy.**
- **Proxy results never eliminate.** A proxy differs from the real system in scale, data and environment. A failed proxy test only demotes a candidate to `proxy-failed`, lowers its P(pass) and moves it down the test order. It never goes in the dead-end registry. In testing, a selector eliminated a valid option and recorded it as a dead end after one scaled-down proxy run whose outcome depended on the proxy's setup.
- **What eliminates.** Only these:
  - a verified fact or proof;
  - a hard-constraint violation;
  - an unchanged registry repeat;
  - a failed decisive test on the real verifier.

  Apply real-verifier kill criteria literally, even to your favorite, and never reinterpret a result after seeing it.
- **Costly tests.** Before anything that costs money, touches production or shared systems, or takes hours, ask first. If you can't ask, don't run it: list it as a proposed test.
- **Save the evidence.** Save every test's script and raw output under `tests/` next to `selection.md`, including fixture builds and one-off checks, so every reported number traces to a file. Never report a test you didn't run.

## 6. Recommend and order

- **Recommendation:** the top 3 by EV. A candidate with a tiny P(pass) doesn't belong here just because its test is cheap. Mark each EV as measured or estimated. Where an estimated candidate outranks a measured one, say that its rank rests on an estimate.
- **Test order:** order the recommended candidates' tests by EV ÷ cost, so cheap high-EV tests come first.
- **Belief-contradicting survivor:** separately name the best surviving candidate that contradicts a held belief, if it isn't already recommended. This is for visibility, not a quota: it keeps such a candidate in view even when it ranks low.
- **Interpretation:** for the top candidate, write one paragraph on how it maps onto current practice and what it replaces.

## 7. Output

`selection.md` contains:
1. **Pre-registration,** with any amendments.
2. **Screen table:** `id | decision | reason | evidence`.
3. **One block per advanced candidate:** the step-3 fields plus P(pass), value, EV, cost, and status (untested, proxy-passed, proxy-failed, passed or failed).
4. **Tests run:** procedure, result and verdict, each pointing to its file in `tests/`.
5. **Recommendation, test order, belief-contradicting survivor, interpretation.**
6. **Registry entries appended.**

Append every eliminated candidate to the dead-end registry with:
- date;
- claim;
- the kill criterion or fact that eliminated it;
- the evidence;
- what would have to differ to revive it.

Ideas eliminated without a record get re-proposed.

Report to the user:
- the recommendation, with its tests in order;
- eliminations, one line each;
- anything parked;
- the tests you ran.

## Evidence status

**External evidence**
- LLM-generated research ideas lost more reviewer score than human ideas did after 100+ hours of expert execution (Si, Hashimoto & Yang 2025). So judge by tests, not by how ideas read.
- Evaluator-driven search produced verifiable discoveries (AlphaEvolve, Novikov et al. 2025).
- PERT and Polaris (Sapolsky 1972).

**From a 175-case historical re-coding** (random draws from Wikipedia timelines; all coders were Claude)
- An effect from same-coder labeling did not replicate.
- "Transformational" labels correlated with fame.
- Adjudication split 254 to 39 toward the only pass with sources.
- Claude recognized 173 of 175 anonymized cases, so redaction does not blind a model judge. This skill relies on stripped provenance instead, which is untested.

**From testing this skill against plain Claude (two trap sets)**
- Plain Claude caught every planted trap: an impossible algorithm or index, a registry dead end, a constraint violation and a leaked "AI confidence" label. It reached the same top recommendation as the skill.
- Plain Claude did better twice. It kept a cheap, unlikely candidate out of its recommendation, and it didn't eliminate a valid option on proxy evidence. In one set, it was the only run that executed tests.
- Both failures were addressed. On the held-out set, revised versions kept the analogous cheap, unlikely candidate out of the recommendation, and after a further fix they stopped eliminating on proxy evidence. The current text itself has not been re-run.
- What the skill added was pre-registered kill criteria, a decisive test per candidate, and registry records.

**Untested:** whether this skill picks better winners than plain Claude. `innovation-eval` measures that.