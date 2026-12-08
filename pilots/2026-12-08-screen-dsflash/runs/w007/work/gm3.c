#include <stdio.h>
int main(){
  for(int M=1;M<=14;M++){
    int bestG=1<<30; long long besty=-1;
    for(long long mask=0;mask<(1LL<<M);mask++){
      int cur[24]; int len=M;
      for(int i=0;i<M;i++) cur[i]=((mask>>i)&1)?1:-1;
      int tot=0,lev=0;
      while(len>=1){ int t=0,w=0; for(int i=0;i<len;i++){t+=cur[i];w+=t*t;} tot+=w;
        int nl=len/2; for(int i=0;i<nl;i++) cur[i]=cur[2*i+1]; len=nl; lev++; }
      if(tot<bestG){bestG=tot;besty=mask;}
    }
    printf("M=%d G=%d ratio %.3f y=",M,bestG,(double)bestG/M);
    for(int i=0;i<M;i++) printf("%c",((besty>>i)&1)?'+':'-');
    printf("\n");
  }
  return 0;
}
