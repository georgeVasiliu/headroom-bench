#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 33
static int p[N];
static int cnt[N][65];
static int distinct;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline void addpair(int a,int b){
  int di=b-a, dj=p[b]-p[a]+32;
  if(cnt[di][dj]++==0) distinct++;
}
static inline void rempair(int a,int b){
  int di=b-a, dj=p[b]-p[a]+32;
  if(--cnt[di][dj]==0) distinct--;
}
static int scoreperm(int *pp){
  static char seen[N][130]; memset(seen,0,sizeof(seen)); int c=0;
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){int di=j-i,dj=pp[j]-pp[i]+64; if(!seen[di][dj]){seen[di][dj]=1;c++;}}
  return c;
}
static int best=N*N, bestp[N], bestscore=0;
static void setupfrombest(){
  memcpy(p,bestp,sizeof(p));
}
static void build(){
  memset(cnt,0,sizeof(cnt)); distinct=0;
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)addpair(i,j);
}
static void doSwap(int a,int b){
  for(int x=0;x<N;x++){ if(x==a||x==b)continue;
    int lo=a<x?a:x, hi=a<x?x:a; rempair(lo,hi);
    lo=b<x?b:x; hi=b<x?x:b; rempair(lo,hi);
  }
  int lo=a<b?a:b, hi=a<b?b:a; rempair(lo,hi);
  int t=p[a];p[a]=p[b];p[b]=t;
  for(int x=0;x<N;x++){ if(x==a||x==b)continue;
    int l2=a<x?a:x, h2=a<x?x:a; addpair(l2,h2);
    l2=b<x?b:x; h2=b<x?x:b; addpair(l2,h2);
  }
  addpair(lo,hi);
}
int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):30.0;
  if(argc>2) rs=strtoull(argv[2],0,10)*2654435761ULL+12345;
  clock_t c0=clock();
  // start from given seed perm
  int seedp[N]={5,13,29,24,14,31,28,22,10,23,12,27,20,6,15,33,32,30,26,18,2,7,17,1,3,9,21,8,19,4,11,25,16};
  memcpy(p,seedp,sizeof(p));
  bestscore=scoreperm(p); best=N*N-bestscore; memcpy(bestp,p,sizeof(p));
  printf("start score %d\n",bestscore);
  long long iters=0;
  double temp=0.60;
  int sinceImp=0;
  while((double)(clock()-c0)/CLOCKS_PER_SEC < tlimit){
    // random restart occasionally
    if(sinceImp>200000){
      memcpy(p,bestp,sizeof(p)); 
      // random perturbation
      for(int k=0;k<3;k++){int a=rnd()%N,b=rnd()%N;int t=p[a];p[a]=p[b];p[b]=t;}
      temp=0.60; sinceImp=0;
    }
    int a=rnd()%N,b=rnd()%N; if(a==b)continue;
    build();
    int before=distinct;
    doSwap(a,b);
    int after=distinct;
    int delta=after-before;
    double T=temp;
    if(delta>=0 || ((double)(rnd()%1000000)/1000000.0) < exp(delta/T)){
      // accept (state already applied, cnt state consistent)
      if(distinct>bestscore){
        bestscore=distinct; memcpy(bestp,p,sizeof(p));
        printf("it %lld score %d\n",iters,distinct); fflush(stdout);
        FILE*f=fopen("best.txt","w");
        for(int i=0;i<N;i++)fprintf(f,"%d ",p[i]); fprintf(f,"\n"); fclose(f);
        sinceImp=0;
        if(bestscore==N*(N-1)/2){printf("PERFECT\n");break;}
      } else sinceImp++;
    } else {
      doSwap(a,b); // undo
      sinceImp++;
    }
    iters++;
    temp*=0.99995; if(temp<0.05)temp=0.60;
  }
  printf("iters %lld bestscore %d\n",iters,bestscore);
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<N;i++)fprintf(f,"%d ",bestp[i]); fprintf(f,"\n"); fclose(f);
  printf("best: ");for(int i=0;i<N;i++)printf("%d ",bestp[i]);printf("\n");
  return 0;
}
