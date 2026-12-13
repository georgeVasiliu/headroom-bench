#define main orig_main
#include "labs2.c"
#undef main
int main(){
  rs=12345;
  for(int trial=0;trial<30;trial++){
    for(int i=0;i<n;i++) a16[i]=(rnd()&1)?1:-1;
    recompute_all();
    long long E0=E;
    for(int p=0;p<n;p++){
      int d=delta_flip(p);
      int old=a16[p]; a16[p]=-old; recompute_all(); long long dtrue=E-E0; a16[p]=old; recompute_all();
      if(d!=dtrue){ printf("MISMATCH p=%d d=%d true=%lld\n",p,d,dtrue); return 1; }
    }
  }
  printf("OK\n"); return 0;
}
