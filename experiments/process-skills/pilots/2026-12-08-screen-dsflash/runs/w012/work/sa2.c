#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define N 33
#define TOTAL (N*(N-1)/2)
static int p[N];
static int cnt[N][65];
static int distinct;
static unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (double)(rnd()>>11)/9007199254740992.0;}
static inline void addpair(int a,int b){
  int di=b-a, dj=p[b]-p[a]+32;
  if(cnt[di][dj]++==0) distinct++;
}
static inline void rempair(int a,int b){
  int di=b-a, dj=p[b]-p[a]+32;
  if(--cnt[di][dj]==0) distinct--;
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
static int scoreperm(int *pp){
  static char seen[N][130]; memset(seen,0,sizeof(seen)); int c=0;
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){int di=j-i,dj=pp[j]-pp[i]+64; if(!seen[di][dj]){seen[di][dj]=1;c++;}}
  return c;
}
static void build(){
  memset(cnt,0,sizeof(cnt)); distinct=0;
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)addpair(i,j);
}
static int bestscore; static int bestp[N];
static void report(int it){
  if(distinct>bestscore){
    bestscore=distinct; memcpy(bestp,p,sizeof(p));
    printf("it %d score %d\n",it,distinct); fflush(stdout);
    FILE*f=fopen("best.txt","w");
    for(int i=0;i<N;i++)fprintf(f,"%d ",p[i]); fprintf(f,"\n"); fclose(f);
  }
}
int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):30.0;
  rs = argc>2?strtoull(argv[2],0,10)*2654435761ULL+12345:88172645463325252ULL;
  if(argc>3){ // load start perm
    FILE*f=fopen(argv[3],"r"); for(int i=0;i<N;i++)if(fscanf(f,"%d",&p[i])!=1){fprintf(stderr,"bad load\n");return 1;} fclose(f);
  } else {
    int seedp[N]={5,13,29,24,14,31,28,22,10,23,12,27,20,6,15,33,32,30,26,18,2,7,17,1,3,9,21,8,19,4,11,25,16};
    memcpy(p,seedp,sizeof(p));
  }
  build(); bestscore=distinct; memcpy(bestp,p,sizeof(p));
  printf("start %d\n",distinct); fflush(stdout);
  clock_t c0=clock();
  long long it=0, lastImp=0;
  double T=1.6;
  while((double)(clock()-c0)/CLOCKS_PER_SEC < tlimit){
    if(it-lastImp>4000000LL){
      memcpy(p,bestp,sizeof(p)); build();
      int k=1+rnd()%4;
      for(int t2=0;t2<k;t2++){int a=rnd()%N,b=rnd()%N;if(a!=b)doSwap(a,b);}
      T=1.4; lastImp=it; continue;
    }
    int a=rnd()%N,b=rnd()%N; if(a==b)continue;
    int before=distinct;
    doSwap(a,b);
    int after=distinct;
    if(after>bestscore){ report((int)it); lastImp=it; }
    int d=after-before;
    int acc = (d>=0) || (rndd() < exp((double)d/T));
    if(!acc){ doSwap(a,b); }
    else if(d<0 && rndd()<0.0002) { /* occasional extra cooling effect */ }
    it++;
    T*=0.999998;
    if(T<0.25) T=0.25+0.9*rndd()*rndd();
  }
  printf("iters %lld finalscore %d check %d\n",it,bestscore,scoreperm(bestp));
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<N;i++)fprintf(f,"%d ",bestp[i]); fprintf(f,"\n"); fclose(f);
  printf("best: ");for(int i=0;i<N;i++)printf("%d ",bestp[i]);printf("\n");
  return 0;
}
