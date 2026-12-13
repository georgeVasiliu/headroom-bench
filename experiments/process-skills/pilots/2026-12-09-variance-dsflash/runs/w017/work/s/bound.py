n=77
import math
best_overall=0
for D in range(6,77):
    # constraint: sum_u d_u(d_u-1) <= sum_v C(d_v),  C(d)= D*(n-1-d)/(d-2+D) + 2*(d//2)
    def C(d):
        return D*(n-1-d)/(d-2+D) + 2*(d//2)
    # maximize sum d_x*d  s.t. sum x_d = n, sum x_d (d(d-1)-C(d)) <= 0, 1<=d<=D
    # greedy: use the degree with best "d per unit deficit" plus surplus d for free (g(d)<0)
    cand=[(d, d*(d-1)-C(d)) for d in range(1,D+1)]
    # LP: maximize sum d*x_d ; constraint sum x=n ; sum g*x<=0
    # optimal has at most 2 nonzero (plus possibly 1 free). Enumerate pairs.
    bestv=-1;bestpair=None
    for i in range(len(cand)):
        for j in range(len(cand)):
            d1,g1=cand[i]; d2,g2=cand[j]
            # x1+x2=n, x1*g1+x2*g2<=0 -> x1*(g1-g2) <= -n*g2
            if abs(g1-g2)<1e-12: continue
            # solve x1
            x1 = -n*g2/(g1-g2)
            x1 = max(0.0,min(float(n),x1))
            x2 = n-x1
            val = d1*x1+d2*x2
            if val>bestv: bestv=val; bestpair=(d1,d2,x1,x2,g1,g2)
    if bestv/2>best_overall:
        best_overall=bestv/2
        print("D=",D,"E<=",bestv/2, bestpair)
print("overall bound",best_overall)
