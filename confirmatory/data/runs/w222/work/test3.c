#define main orig_main
#include "labs2.c"
#undef main
int main(){
  rs=12345;
  for(int i=0;i<n;i++) a16[i]=(rnd()&1)?1:-1;
  recompute_all();
  long long E0=E;
  for(int p=0;p<3;p++){
    int d=delta_flip(p);
    int old=a16[p]; a16[p]=-old; recompute_all(); a16[p]=old;
    printf("p=%d d=%d true=%lld  a[p]=%d\n",p,d,E-E0,old);
  }
  return 0;
}
