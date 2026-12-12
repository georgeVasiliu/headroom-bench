#define main oldmain
#include "sa.c"
#undef main
int main(){
  setup();
  for(int i=1;i<=N;i++) x[i]=(i%3)?1:-1;
  rebuild();
  printf("E=%lld full=%lld\n",E,fullEnergy(x));
  for(int t=0;t<5;t++){
    int j=1+t*37;
    long long d=deltaE(j);
    applyFlip(j); E+=d;
    printf("flip %d d=%lld E=%lld full=%lld\n",j,d,E,fullEnergy(x));
  }
  return 0;
}
