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
static inline void addpair(int a,int b){int di=b-a,dj=p[b]-p[a]+32;if(cnt[di][dj]++==0)distinct++;}
static inline void rempair(int a,int b){int di=b-a,dj=p[b]-p[a]+32;if(--cnt[di][dj]==0)distinct--;}
static void build(){memset(cnt,0,sizeof(cnt));distinct=0;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)addpair(i,j);}
static int scoreperm(int*pp){static char seen[N][130];memset(seen,0,sizeof(seen));int c=0;
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){int di=j-i,dj=pp[j]-pp[i]+64;if(!seen[di][dj]){seen[di][dj]=1;c++;}}return c;}
static int bestscore;static int bestp[N];
static void save(){FILE*f=fopen("best.txt","w");for(int i=0;i<N;i++)fprintf(f,"%d ",bestp[i]);fprintf(f,"\n");fclose(f);}
// LNS state
static int S[N],isInS[N],k,assign[N]; // assign[depth]=value given to S[depth]
static int freev[N],nf;
static int bestAssign[N]; static int bestDist; static int pairsAdded;
static void dfs(int depth){
  if(distinct + (TOTAL-pairsAdded) <= bestDist) return;
  if(depth==k){ if(distinct>bestDist){bestDist=distinct;memcpy(bestAssign,assign,sizeof(assign));} return; }
  int r=S[depth];
  for(int t=0;t<nf;t++){
    int v=freev[t];
    if(v<0) continue;
    // assign
    freev[t]=-1; p[r]=v;
    int added=0; int before=distinct;
    for(int x=0;x<N;x++){
      if(x==r) continue;
      if(isInS[x] && assign[x]<0) continue; // not yet assigned
      // add pair
      int a=r<x?r:x,b=r<x?x:r; addpair(a,b); added++;
    }
    int save_assign=assign[depth]; assign[depth]=v;
    pairsAdded+=added;
    if(distinct>bestDist && depth==k-1){}
    dfs(depth+1);
    pairsAdded-=added;
    assign[depth]=save_assign;
    // undo pairs
    for(int x=0;x<N;x++){
      if(x==r) continue;
      if(isInS[x] && assign[x]<0) continue;
      int a=r<x?r:x,b=r<x?x:r; rempair(a,b);
    }
    (void)before;
    freev[t]=v;
  }
}
int main(int argc,char**argv){
  double tlimit=argc>1?atof(argv[1]):30.0;
  rs=argc>2?strtoull(argv[2],0,10)*2654435761ULL+12345:88172645463325252ULL;
  FILE*f0=fopen(argc>3?argv[3]:"cand.txt","r");
  for(int i=0;i<N;i++) if(fscanf(f0,"%d",&p[i])!=1) return 1;
  fclose(f0);
  build(); bestscore=distinct; memcpy(bestp,p,sizeof(p));
  printf("start %d\n",distinct); fflush(stdout);
  clock_t c0=clock(); long long it=0;
  while((double)(clock()-c0)/CLOCKS_PER_SEC<tlimit){
    if(bestscore==TOTAL) break;
    k=4+rnd()%3; // 4..6
    // choose S: pick a conflicting pair
    int i=-1,j=-1;
    int tries=0;
    while(i<0 && tries<3000){
      int a=rnd()%N,b=rnd()%N; tries++;
      int lo=a<b?a:b,hi=a<b?b:a; if(a==b)continue;
      int di=hi-lo,dj=p[hi]-p[lo]+32; if(cnt[di][dj]>1){i=lo;j=hi;}
    }
    memset(isInS,0,sizeof(isInS));
    for(int t=0;t<N;t++)S[t]=t,assign[t]=-1;
    // S: first entries
    int cntS=0;
    if(i<0){ // random rows
      while(cntS<k){int a=rnd()%N;if(!isInS[a]){isInS[a]=1;S[cntS++]=a;}}
    } else {
      S[cntS++]=i;isInS[i]=1; if(!isInS[j]){S[cntS++]=j;isInS[j]=1;}
      while(cntS<k){int a=rnd()%N;if(!isInS[a]){isInS[a]=1;S[cntS++]=a;}}
    }
    // free values = values of rows in S
    nf=0; for(int t=0;t<k;t++) freev[nf++]=p[S[t]];
    // shuffle freev
    for(int t=nf-1;t>0;t--){int u=rnd()%(t+1);int tmp=freev[t];freev[t]=freev[u];freev[u]=tmp;}
    // shuffle S order too
    for(int t=k-1;t>0;t--){int u=rnd()%(t+1);int tmp=S[t];S[t]=S[u];S[u]=tmp;}
    // build cnt with only pairs not touching S
    memset(cnt,0,sizeof(cnt)); distinct=0;
    for(int a=0;a<N;a++)for(int b=a+1;b<N;b++) if(!isInS[a]&&!isInS[b]) addpair(a,b);
    for(int t=0;t<k;t++) assign[t]=-1;
    // p[S] still old values; but pairs touching S are excluded, so p values of S don't matter
    for(int t=0;t<k;t++) p[S[t]]=-1; // mark unknown so no stale use
    bestDist=distinct; pairsAdded=0;
    for(int t=0;t<k;t++) bestAssign[t]=0;
    dfs(0);
    // apply best: note bestAssign indexed by depth order matching S order used in dfs
    for(int t=0;t<k;t++) p[S[t]]=bestAssign[t];
    build();
    if(distinct>bestscore){bestscore=distinct;memcpy(bestp,p,sizeof(p));printf("it %lld score %d\n",it,distinct);fflush(stdout);save();}
    it++;
  }
  printf("iters %lld best %d check %d\n",it,bestscore,scoreperm(bestp));
  save();
  for(int i=0;i<N;i++)printf("%d ",bestp[i]);printf("\n");
  return 0;
}
