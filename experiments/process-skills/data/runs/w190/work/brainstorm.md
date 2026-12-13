# brainstorm: max intercalates in a Latin square of order 20

Facts used:
* I(L) = sum over row pairs {r1,r2} of (#2-cycles of p = tau_{r1}^{-1} tau_{r2}),
  where tau_r(s)=column of symbol s in row r. Each row pair contributes <= n/2.
  So I <= C(n,2)*n/2 = 1900 for n=20.
* Equality would need every pair's p to be a fixed-point-free involution; that forces
  the rows to be an elementary-abelian-2-group acting regularly, so n must be a 2-power.
  Hence 1900 is unreachable for n=20 (20 does not divide a power of 2).
* Isotopy (row/col/symbol permutations) preserves I exactly.

Approaches considered
1. Baseline: cyclic Z_20 square -> 100 intercalates.
2. Group tables. For an abelian group G, I = (|G[2]|-1)*(|G|/2)^2.
   Z_20 -> 100, Z_2 x Z_10 (=Z_2 x Z_2 x Z_5) -> 3*100 = 300. Best group table: 300.
3. Lift / semidirect construction  L[(a,i)][(b,j)] = (a+b+phi(i,j), Q(i,j))
   with a,b in H (group of order h, H a 2-group) and Q a Latin square of order m, hm=20.
   Always Latin.  I(L) = h^2*(#degenerate) + h^3 * #{intercalates of Q with even phi-parity}.
   * h=4 (Z_2^2), m=5: 300 + 64*I(Q5)  -> 300+640 = 940 if I(Q5)=10 (max).
   * h=2, m=10: 100 + 8*I(Q10) -> needs the max for order 10.
   This is the most promising structured family: cheap, provably Latin, big count.
4. Inflation of a Latin square of order 10 with a Z_2 twist
   L[(i,a)][(j,b)] = (Q(i,j), a+b+g(i,j)): same 100 + 8*I(Q10).
5. Direct product of Latin squares of orders 4 and 5: I = I1*I2 + I1*n2 + n1*I2 <= 220. Bad.
6. Local search (simulated annealing) on Latin squares of order 20 with
   Latin-preserving moves = 2-row (and 2-column) cycle trades; incremental evaluation
   O(n^2) per move. Can improve on any starting square; run from the best construction.
7. Local search on order 10 to determine f(10) (max intercalates), then lift with h=2.
8. Recursive lifts: f(10) >= 25 + 8*f(5) = 105 if f(5)=10, so the h=2,m=10 family
   also gives >= 940; if f(10) > 105 the h=2 lift beats 940.
9. Trade/switch analysis: 2-row trades only replace a cycle of p by its inverse, so the
   intercalates between the two touched rows are invariant; moves act on other pairs.
   Hence a 3-row or longer trade set may be needed for full exploration.
10. Random restart hill climbing from randomized isotopies of the best square, then SA.

Chosen plan: (a) compute f(5) by enumeration, (b) SA search for order 10 to get a good Q,
(c) build the h=2 and h=4 lifts, (d) SA local search directly on order 20 starting from the
best construction, keeping the best square on disk at all times.
