#define main disabled_main
#include "labs2.c"
#undef main
int chk(void){
  /* direct recompute of C, Es, R,Q,G,delta,E */
  long E2=0; int C2[N];
  for(int k=1;k<N;k++){ long c=0; for(int i=0;i<N-k;i++) c+=(long)a[i]*a[i+k]; C2[k]=(int)c; E2+=c*c; }
  if(E2!=E){ printf("E mismatch %ld %ld\n",E2,E); return 1; }
  for(int k=1;k<N;k++) if(C2[k]!=C[k]){ printf("C mismatch k=%d %d %d\n",k,C2[k],C[k]); return 1; }
  for(int l=0;l<NS;l++){ int s=0; for(int m=0;m<N;m++){ int t=l-m; if(t>=0&&t<N) s+=a[m]*a[t]; } if(s!=Es[l]){ printf("Es mismatch l=%d %d %d\n",l,s,Es[l]); return 1; } }
  for(int j=0;j<N;j++){
    int mj = j<N-1-j?j:N-1-j; int r=0; for(int k=1;k<=mj;k++) r+=a[j-k]*a[j+k];
    if(r!=R[j]){ printf("R mismatch j=%d %d %d\n",j,r,R[j]); return 1; }
    if(Q[j]!=4*(N-1+2*r)){ printf("Q mismatch\n"); return 1; }
    int g=0; for(int k=1;k<N;k++) g+=(AA(j-k)+AA(j+k))*C[k];
    if(g!=G[j]){ printf("G mismatch j=%d %d %d\n",j,g,G[j]); return 1; }
    /* delta check: direct energy after flip */
    long ee=0; for(int k=1;k<N;k++){ long c=0; for(int i=0;i<N-k;i++){ int x=(i==j?-a[i]:a[i]); int y=(i+k==j?-a[i+k]:a[i+k]); c+=(long)x*y; } ee+=c*c; }
    if(ee-E!=delta[j]){ printf("delta mismatch j=%d %ld %d\n",j,ee-E,delta[j]); return 1; }
  }
  return 0;
}
int main(){
  for(int t=0;t<40;t++){
    for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
    full_init();
    if(chk()) return 1;
    for(int s=0;s<25;s++){
      int p=rnd()%N;
      E+=delta[p];
      do_flip(p);
      if(chk()) return 1;
    }
  }
  printf("ALL OK\n");
  return 0;
}
