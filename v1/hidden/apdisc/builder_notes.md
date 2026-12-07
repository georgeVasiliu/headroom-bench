# apdisc — builder notes (do not show to solvers)
Instance: x in {+-1}^650, E = sum over d,m (m*d<=650) of (x_d + x_2d + ... + x_md)^2 (4321 terms);
score = floor(1e9 / E).

(a) Greedy: baseline +-+-...: score 72. Sequential greedy (choose x_i to minimise the energy added by the sums ending
    at i): E=9435, **score 105988**.
(b) Single-flip SA with incremental prefix sums, 240 s (42.8M moves): E=21455, **score 46609**. Worse than greedy:
    a flip shifts all later partial sums, the landscape is terrible for local moves.
    SA over completely multiplicative sequences (flip the sign at one prime), random start, 240 s: E=14067, score 71088
    (60 s runs: 10379, 14231).
(c) Cleverer:
    - known structure: completely multiplicative x with x_p = (p|3) for p != 3 and x_3 = -1: E=4331, score 230893;
      prime-sign SA from it: E=4295, score 232828. Flip-SA from it: no gain. (x_3 = +1 gives 12367.)
    - beam search over x_1, x_2, ... (state = all running sums; beam.py): width 50 -> 5547 (0.1 s), 1000 -> 4575
      (0.7 s), 20000 -> **E=3923, score 254906** (47 CPU-s, ~1 GB RAM at this width). best.txt = 254906.
(d) Upper bound: every S(d,m) with m odd is odd, so E >= 2383 and score <= 419638.
(e) Judgment: best task of the batch. Five clearly separated method tiers (46k / 71k / 106k / 232k / 255k), the
    recallable multiplicative construction is NOT the best known answer, beam width/implementation gives a continuum,
    and there is room up to 419k. Low tie risk. Memory note: wide beams with numpy need care (150k width ~ 2-3 GB).
(f) Untabulated: Erdos-discrepancy literature tabulates max length for discrepancy 1/2/3, not this energy; nothing
    found for the sum-of-squares objective.
