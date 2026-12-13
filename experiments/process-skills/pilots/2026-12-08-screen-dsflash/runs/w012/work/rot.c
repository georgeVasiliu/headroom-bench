#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define Q 37
#define NN 36
static int best=0,bestp[33];
static void consider(int *pp){
  static uint64_t bs[34]; memset(bs,0,sizeof(bs)); int c=0;
  for(int i=0;i<33;i++)for(int j=i+1;j<33;j++){
    int di=j-i, dj=pp[j]-pp[i]+32;
    int idx=di*65+dj; uint64_t m=1ULL<<(idx&63);
    if(!(bs[idx>>6]&m)){bs[idx>>6]|=m;c++;}
  }
  if(c>best){best=c;memcpy(bestp,pp,sizeof(bestp));printf("best %d\n",c);fflush(stdout);}
}
int main(){
  clock_t c0=clock();
  int pr[64],np=0;
  for(int g=2;g<Q;g++){int x=1,ok=1;for(int k=1;k<Q-1;k++){x=x*g%Q;if(x==1){ok=0;break;}}if(ok)pr[np++]=g;}
  int seq[NN];
  for(int t=0;t<np;t++){
    int x=1; for(int i=0;i<NN;i++){x=x*pr[t]%Q;seq[i]=x;}
    for(int c=0;c<NN;c++){
      int a[NN]; for(int i=0;i<NN;i++)a[i]=seq[(i+c)%NN];
      for(int d1=0;d1<NN;d1++)for(int d2=d1+1;d2<NN;d2++)for(int d3=d2+1;d3<NN;d3++){
        int del[3]={a[d1],a[d2],a[d3]};
        int rank[Q+1];
        for(int v=1;v<Q;v++){int r=v;for(int u=0;u<3;u++)if(del[u]<v)r--;rank[v]=r;}
        int pp[33],m=0;
        for(int i=0;i<NN;i++){ if(i==d1||i==d2||i==d3)continue; pp[m++]=rank[a[i]]; }
        consider(pp);
      }
      if((double)(clock()-c0)/CLOCKS_PER_SEC>25.0){printf("timeout best %d\n",best);goto done;}
    }
  }
done:
  printf("BEST %d\n",best);
  FILE*f=fopen("rotbest.txt","w");for(int i=0;i<33;i++)fprintf(f,"%d ",bestp[i]);fprintf(f,"\n");fclose(f);
  for(int i=0;i<33;i++)printf("%d ",bestp[i]);printf("\n");
  return 0;
}
