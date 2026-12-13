#include <stdio.h>
int main(){
  for(int M=1;M<=22;M++){
    int bestG=1<<30,bestJ=1<<30; long long besty=0;
    for(long long mask=0;mask<(1LL<<M);mask++){
      int y[24]; for(int i=0;i<M;i++) y[i]=((mask>>i)&1)?1:-1;
      int tot=0, jsum=0;
      int cur[24]; int len=M;
      for(int i=0;i<M;i++) cur[i]=y[i];
      int lev=0;
      while(len>=1){
        int t=0,w=0;
        for(int i=0;i<len;i++){t+=cur[i];w+=t*t;}
        tot+=w;
        if(lev==0) jsum=w;
        if(lev==1) jsum+=w;
        int nl=len/2; for(int i=0;i<nl;i++) cur[i]=cur[2*i+1];
        len=nl; lev++;
      }
      if(tot<bestG){bestG=tot;besty=mask;}
      if(jsum<bestJ) bestJ=jsum;
    }
    printf("M=%d G=%d (%.3f M) J=%d (%.3f M)\n",M,bestG,(double)bestG/M,bestJ,(double)bestJ/M);
  }
  return 0;
}
