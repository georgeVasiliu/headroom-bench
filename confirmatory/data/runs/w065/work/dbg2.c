#define main oldmain
#include "sa.c"
#undef main
int main(){
  setup();
  rs=12345;
  for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
  rebuild();
  long long E2=E;
  for(int s=0;s<200000;s++){
    int j=1+(int)(rnd()%(unsigned)N);
    long long d=deltaE(j);
    applyFlip(j); E2+=d;
    long long fe=fullEnergy(x);
    if(fe!=E2){ printf("MISMATCH at step %d j=%d d=%lld E2=%lld full=%lld\n",s,j,d,E2,fe);
      /* check individual d contributions */
      for(int t=0;t<ndiv[j];t++){int dd=divs[j][t];int k=j/dd;int idx=off[dd]+k-1;printf("  d=%d k=%d suf=%lld len=%d\n",dd,k,suf[idx],Ld[dd]-k+1);}
      return 1; }
  }
  printf("all ok\n");
  return 0;
}
