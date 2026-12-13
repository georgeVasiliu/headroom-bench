#define main oldmain
#include "/work/pairs.cpp"
#undef main
int main(){RNG r(1);for(int z=0;z<100;z++){State s;for(int i=0;i<N;i++)s.a[i]=(r.next()&1)?1:-1;s.calc();for(int q=0;q<100;q++){int j=r.idx(N),l=r.idx(N);if(j==l)continue;int e=s.e,d=s.delta(j);State t=s;t.flip(j);if(t.e-e!=d){printf("single bad z%d q%d j%d old%d new%d d%d actual%d\n",z,q,j,e,t.e,d,t.e-e);return 1;}int dp=s.pairDelta(j,l);t=s;t.flip(j);t.flip(l);if(t.e-e!=dp){printf("pair bad z%d q%d j%d l%d old%d new%d dp%d actual%d d1%d\n",z,q,j,l,e,t.e,dp,t.e-e,d);return 1;}}}puts("OK");}
