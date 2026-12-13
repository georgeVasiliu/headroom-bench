# Ledger (final)

1. Alternating +- is near-optimal — KILLED. It scored 72 (E=1.39e7): even-d APs are constant,
   so E is dominated by d=2 (sum m^2 ~ 1.1e7).
2. Random balanced sequence gives E~350k-900k (score ~1000-3000) — supported in spirit by the
   identity E[E]=sum_d L_d(L_d+1)/2 = 347929; far too noisy/bad to be competitive.
3. Periodicity / x_n=(-1)^n f(n) kills the AP with d = period — KILLED as an approach
   (period-4 pattern gives d=4 constant, E~1.4e6).
4. KEY: completely multiplicative x_n=f(n) makes S(d,m)=f(d)P(m) for EVERY d, so
   E = sum_{m=1}^{650} P(m)^2 * floor(650/m). Supported: verified by construction.
5. Best hand-computable f: f(p)=Legendre(p|3) for p!=3 and f(3)=-1, i.e.
   f(n)=(-1)^{v3(n)}*chi3(n/3^{v3(n)}). Then P(3M+r) = -P(M)+C_r with C=(0,1,0), so
   P(m) = (alternating sum of base-3 digits equal to 1), |P|<=3 for m<=650.
   RESULT: E = 5955, SCORE = 167926 (verified). Lower bound from parity is ~2106,
   so at most ~2.8x theoretical room left (would need an EDP discrepancy-2 sequence).
