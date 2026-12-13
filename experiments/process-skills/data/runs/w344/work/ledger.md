# Ledger

B1: Random/alternating sequences are near-optimal. -> will test by computing E for alternating and for a completely multiplicative ansatz.
B2: A completely multiplicative x_i=f(i) (f(p)=+-1) reduces the problem exactly to E = sum_m floor(650/m) * S(1,m)^2, so all d collapse to d=1. If true, huge win.
B3: The multiplicative optimum (over prime sign choices) can be beaten by local search on the full 650-bit sequence.
B4: E can get near the trivial lower bound sum_d ceil(n_d/2) (~2000ish).
B5: The weighted objective is dominated by small m, so S(1,m) small for small m matters most.
