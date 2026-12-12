#define main oldmain
#include "sa.c"
#undef main
int main(){
  setup();
  rs=12345;
  for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
  rebuild();
  long long E2=E;
  for(int s=0;s<10;s++){
    int j=1+(int)(rnd()%(unsigned)N);
    long long d=deltaE(j);
    long long pre=fullEnergy(x);
    printf("step %d j=%d x[j]=%d d=%lld\n",s,j,x[j],d);
    for(int t=0;t<ndiv[j];t++){int dd=divs[j][t];int k=j/dd;int idx=off[dd]+k-1;
      long long s1=0; for(int m=k;m<=Ld[dd];m++) s1+=A[off[dd]+m-1];
      printf("   d=%d k=%d suf_arr=%lld suf_recomp=%lld len=%d\n",dd,k,suf[idx],s1,Ld[dd]-k+1);}
    applyFlip(j); E2+=d;
    long long fe=fullEnergy(x);
    printf("   -> actual change %lld, predicted %lld, E2=%lld full=%lld\n",fe-pre,d,E2,fe);
    if(fe!=E2) break;
  }
  return 0;
}
