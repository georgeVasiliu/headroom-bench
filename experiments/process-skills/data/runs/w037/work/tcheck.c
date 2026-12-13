#define main disabled_main
#include "fast.c"
#undef main
int main(){
  int bad=0;
  for(int t=0;t<300;t++){
    for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
    sync_pad(); recompute();
    for(int step=0;step<15;step++){
      compute_deltas();
      int j=rnd()%N;
      long pred=E+delta[j];
      apply_flip(j);
      long e=0; for(int k=1;k<N;k++){long c=0;for(int i=0;i<N-k;i++)c+=(long)a[i]*a[i+k];e+=c*c;}
      if(e!=pred||e!=E){ printf("MISMATCH j=%d pred=%ld real=%ld E=%ld\n",j,pred,e,E); bad=1; goto out; }
    }
  }
out:
  if(!bad) printf("OK deltas\n");
  return bad;
}
