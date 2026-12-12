# Ledger

B1 (supported): Single-flip tabu (full neighborhood, O(n^2)/step, ~120k steps/s) reaches
  E=2697 in the first 8 CPU-seconds. Kill condition (E>4000 at 10s) not met.
B2 (killed): Hoped for F=n^2/(2E) >= 6-8. Best achieved F = 31684/(2*2697) = 5.87 after
  ~230 CPU-s of search; 23-s runs plateau at E ~ 2760-2860. So F~5.9 is what this budget buys.
B3 (supported): Tabu beats plain descent; random tie-breaking among equal deltas + aspiration
  on the run best was kept.
B4 (killed): Long stall budgets are not better. stall=20k-300k with cold restarts beat
  stall=300k single long runs at equal time (2s test: stall 300k gave 2780-2950).
B5 (killed): ILS from the incumbent with 1-20 flips did not beat cold random restarts at equal
  time (2761/2785 vs 2697 found by cold restarts); incumbent basin is too narrow to exploit.
B6 (supported): Tabu tenure must be small: 2-6 and 4-12 clearly beat 20-50, 40-80, 60-120
  (2-3s tests: 2777-2905 vs 3017-3273).
Final: E=2697, score 5873934.
