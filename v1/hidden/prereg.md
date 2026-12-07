# Pre-registration (written after screening, before any confirmatory run)
Arms: P plain; B brainstorm-10-then-pick; N one-line nudge; S1 eliminative-stance; S2 kill-loop; S3 reformulate-first. Skill texts frozen as of dry run (unchanged since written before any task existed).
Primary tasks (selected by plain-arm-only screening rule fixed in advance): tricover, acorr, snake. 4 reps per arm per task = 12 pairs per comparison (rep r of arm paired with rep r of comparator, same task).
Secondary tasks (selected with knowledge of skill-arm dry results; reported separately, never pooled into primary): zdet, trisect, 2 reps each.
Metric: master-verifier score of final solution.txt at 240 CPU-s. INVALID or budget breach (>245 s charged) = baseline score.
SESOI per task = 0.25 x (builder best - builder local search): tricover 124.5; acorr 249204; snake 8.5. d = (arm - comparator)/SESOI.
Test: one-sided exact sign-flip on the 12 d values. Family = {N,S1,S2,S3} x {vs B, vs P} = 8 tests, Holm at 0.05.
"Beats" = Holm p < 0.05 AND mean d >= 1. A skill is "shown better than brainstorming" only if it beats B and beats P. Descriptive only: skills vs N; token use; method notes.
Dry-run and screening runs are excluded. No task/arm/run dropped after seeing scores except by the rules above.
