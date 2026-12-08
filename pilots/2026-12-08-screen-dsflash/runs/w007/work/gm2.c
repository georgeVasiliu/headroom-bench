#include <stdio.h>
int main(){
  int M=4;
  for(long long mask=0;mask<(1LL<<M);mask++){
    int y[24]; for(int i=0;i<M;i++) y[i]=((mask>>i)&1)?1:-1;
    int cur[24]; int len=M; for(int i=0;i<M;i++) cur[i]=y[i];
    int tot=0; int lev=0;
    while(len>=1){ int t=0,w=0; for(int i=0;i<len;i++){t+=cur[i];w+=t*t;} tot+=w;
      printf("  lev%d len%d w=%d\n",lev,len,w);
      int nl=len/2; for(int i=0;i<nl;i++) cur[i]=cur[2*i+1]; len=nl; lev++; }
    printf("mask %lld y=%d%d%d%d tot=%d\n",mask,y[0],y[1],y[2],y[3],tot);
  }
  return 0;
}
