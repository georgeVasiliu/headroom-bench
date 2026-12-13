# Ledger — intercalates in Latin square of order 20

Beliefs (falsifiable):

B1. `ic = sum over row pairs of #2-cycles(pi_{ab})`, pi_ab = pos_b o L[a]. Max per pair = n/2 = 10,
    achieved iff pi is a fixed-point-free involution. Therefore ic <= C(20,2)*10 = 1900. status: supported
B2. Bound 1900 is unreachable: all-pairs-involution would need 20 pairwise commuting fpf involutions
    whose group acts on 20 points with all orbits of size |V|; |V| must divide 20 so |V|<=4.
    status: open (to be tested by attempt/argument)
B3. Direct product / inflation of Latin squares multiplies nothing useful (ic(S x Z2) = m*C(m,2)*... +
    amplification). Conjecture: ic(S x Z2) = m*C(2,2)*(m*2/2) + 8*ic(S) = m^2/2 + 8 ic(S) for |A|=2.
    status: open — test on S=Z2 (expect 12) and S=D10 (expect 1100)
B4. Group tables: ic = (#involutions) * (n/2)^2. D_10 (order 20, 11 involutions) gives 1100.
    status: open — test
B5. A local search with row/column cycle switches can beat the best algebraic construction.
    status: open
