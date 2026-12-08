#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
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
    rempair(a<x?a:x, a<x?x:a);
    rempair(b<x?b:x, b<x?x:b);
  }
  rempair(a<b?a:b,a<b?b:a);
  int t=p[a];p[a]=p[b];p[b]=t;
  for(int x=0;x<N;x++){ if(x==a||x==b)continue;
    addpair(a<x?a:x, a<x?x:a);
    addpair(b<x?b:x, b<x?x:b);
  }
  addpair(a<b?a:b,a<b?b:a);
}
static void build(){ memset(cnt,0,sizeof(cnt)); distinct=0; for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)addpair(i,j); }
static int scoreperm(int *pp){
  static char seen[N][130]; memset(seen,0,sizeof(seen)); int c=0;
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){int di=j-i,dj=pp[j]-pp[i]+64;if(!seen[di][dj]){seen[di][dj]=1;c++;}}
  return c;
}
static int bestscore; static int bestp[N];
static void save(){
  FILE*f=fopen("best.txt","w"); for(int i=0;i<N;i++)fprintf(f,"%d ",bestp[i]); fprintf(f,"\n"); fclose(f);
}
int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):30.0;
  rs = argc>2?strtoull(argv[2],0,10)*2654435761ULL+12345:88172645463325252ULL;
  FILE*f0=fopen(argc>3?argv[3]:"cand.txt","r");
  for(int i=0;i<N;i++) if(fscanf(f0,"%d",&p[i])!=1) return 1;
  fclose(f0);
  build(); bestscore=distinct; memcpy(bestp,p,sizeof(p));
  printf("start %d\n",distinct);
  int tabu[N]; memset(tabu,0,sizeof(tabu));
  clock_t c0=clock(); long long it=0; int noimp=0;
  int pairs[N][N][2]; // not used
  while((double)(clock()-c0)/CLOCKS_PER_SEC < tlimit){
    if(distinct==TOTAL){printf("PERFECT at it %lld\n",it); break;}
    // find a random conflicting pair
    int i=-1,j=-1;
    int start=(int)(rnd()%TOTAL);
    int idx=0;
    for(int a=0;a<N&&i<0;a++)for(int b=a+1;b<N;b++){
      if(idx++<start)continue;
      int di=b-a, dj=p[b]-p[a]+32;
      if(cnt[di][dj]>1 && tabu[a]<it && tabu[b]<it){i=a;j=b;goto found;}
    }
    if(i<0){ for(int a=0;a<N&&i<0;a++)for(int b=a+1;b<N;b++){int di=b-a,dj=p[b]-p[a]+32;if(cnt[di][dj]>1){i=a;j=b;goto found;}} }
    found:;
    if(i<0){ // no conflict detected by random scan; full check
      build();
      if(distinct==TOTAL){printf("PERFECT\n");break;}
      i=0;j=1;
    }
    // find partner pair with same displacement
    int di=j-i, dj=p[j]-p[i];
    int k=-1,l=-1;
    for(int a=0;a<N&&k<0;a++)for(int b=a+1;b<N;b++){
      if((a==i&&b==j))continue;
      if(b-a==di && p[b]-p[a]==dj){k=a;l=b;break;}
    }
    if(k<0){continue;}
    int cand[4]={i,j,k,l};
    int bd=-1000, ba=-1, bb=-1;
    for(int t1=0;t1<4;t1++)for(int y=0;y<N;y++){
      int a=cand[t1]; if(a==y)continue;
      int before=distinct;
      doSwap(a,y);
      int after=distinct;
      int d=after-before;
      if(tabu[a]>=it||tabu[y]>=it) d-=0; // tabu handled below
      if((tabu[a]<it&&tabu[y]<it)){ if(d>bd || (d==bd && (rnd()&1))){bd=d;ba=a;bb=y;} }
      doSwap(a,y);
    }
    if(ba<0){ // all tabu: random move
      int a=rnd()%N,b=rnd()%N; if(a!=b) doSwap(a,b);
      it++; continue;
    }
    doSwap(ba,bb);
    tabu[ba]=it+4+(int)(rnd()%6);
    tabu[bb]=it+4+(int)(rnd()%6);
    if(distinct>bestscore){bestscore=distinct;memcpy(bestp,p,sizeof(p));printf("it %lld score %d\n",it,distinct);fflush(stdout);save();noimp=0; if(bestscore==TOTAL)break;}
    else {noimp++; if(noimp>3000){ memcpy(p,bestp,sizeof(p)); build(); noimp=0; memset(tabu,0,sizeof(tabu)); for(int t=0;t<2;t++){int a=rnd()%N,b=rnd()%N;if(a!=b)doSwap(a,b);} }}
    it++;
    if((it&1023)==0){ // consistency check occasionally
    }
  }
  printf("iters %lld best %d check %d\n",it,bestscore,scoreperm(bestp));
  save();
  for(int i=0;i<N;i++)printf("%d ",bestp[i]);printf("\n");
  return 0;
}
