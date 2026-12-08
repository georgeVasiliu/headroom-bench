#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 33
#define TOTAL (N*(N-1)/2)
static int p[N],cnt[N][65],distinct;
static unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline void addpair(int a,int b){int di=b-a,dj=p[b]-p[a]+32;if(cnt[di][dj]++==0)distinct++;}
static inline void rempair(int a,int b){int di=b-a,dj=p[b]-p[a]+32;if(--cnt[di][dj]==0)distinct--;}
static void build(){memset(cnt,0,sizeof(cnt));distinct=0;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)addpair(i,j);}
static int scoreperm(int*pp){static char seen[N][130];memset(seen,0,sizeof(seen));int c=0;
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){int di=j-i,dj=pp[j]-pp[i]+64;if(!seen[di][dj]){seen[di][dj]=1;c++;}}return c;}
static int bestscore,bestp[N];
static void save(){FILE*f=fopen("best.txt","w");for(int i=0;i<N;i++)fprintf(f,"%d ",bestp[i]);fprintf(f,"\n");fclose(f);}
static int S[N],isInS[N],k,assign[N],freev[N],nf,bestAssign[N],bestDist,pairsAdded,nodes,nodeCap;
static void dfs(int depth){
  if(++nodes>nodeCap)return;
  if(distinct+(TOTAL-pairsAdded)<bestDist)return;
  if(depth==k){ if(distinct>bestDist){bestDist=distinct;memcpy(bestAssign,assign,sizeof(assign));} return; }
  int r=S[depth];
  for(int t=0;t<nf;t++){
    int v=freev[t]; if(v<0)continue;
    freev[t]=-1;p[r]=v;int added=0;
    for(int x=0;x<N;x++){if(x==r)continue;if(isInS[x]&&assign[x]<0)continue;addpair(r<x?r:x,r<x?x:r);added++;}
    assign[depth]=v;pairsAdded+=added;
    dfs(depth+1);
    pairsAdded-=added;assign[depth]=-1;
    for(int x=0;x<N;x++){if(x==r)continue;if(isInS[x]&&assign[x]<0)continue;rempair(r<x?r:x,r<x?x:r);}
    freev[t]=v;
  }
}
int main(int argc,char**argv){
  double tlimit=argc>1?atof(argv[1]):25.0;
  rs=argc>2?strtoull(argv[2],0,10)*2654435761ULL+12345:88172645463325252ULL;
  FILE*f0=fopen(argc>3?argv[3]:"cand.txt","r");
  for(int i=0;i<N;i++)if(fscanf(f0,"%d",&p[i])!=1)return 1;
  fclose(f0);
  build();bestscore=distinct;memcpy(bestp,p,sizeof(p));
  printf("start %d\n",distinct);fflush(stdout);
  clock_t c0=clock();long long it=0;int stag=0;
  while((double)(clock()-c0)/CLOCKS_PER_SEC<tlimit){
    if(bestscore==TOTAL)break;
    int curFull=distinct;
    k=4+rnd()%4;
    int i=-1,j=-1,tries=0;
    while(i<0&&tries<2000){int a=rnd()%N,b=rnd()%N;tries++;if(a==b)continue;int lo=a<b?a:b,hi=a<b?b:a;int di=hi-lo,dj=p[hi]-p[lo]+32;if(cnt[di][dj]>1){i=lo;j=hi;}}
    int cS=0;memset(isInS,0,sizeof(isInS));
    if(i>=0){S[cS++]=i;isInS[i]=1;S[cS++]=j;isInS[j]=1;}
    while(cS<k){int a=rnd()%N;if(!isInS[a]){isInS[a]=1;S[cS++]=a;}}
    nf=0;for(int t=0;t<k;t++)freev[nf++]=p[S[t]];
    for(int t=nf-1;t>0;t--){int u=rnd()%(t+1);int tmp=freev[t];freev[t]=freev[u];freev[u]=tmp;}
    for(int t=k-1;t>0;t--){int u=rnd()%(t+1);int tmp=S[t];S[t]=S[u];S[u]=tmp;}
    memset(cnt,0,sizeof(cnt));distinct=0;
    for(int a=0;a<N;a++)for(int b=a+1;b<N;b++)if(!isInS[a]&&!isInS[b])addpair(a,b);
    for(int t=0;t<k;t++){assign[t]=-1;p[S[t]]=-1;}
    bestDist=curFull;pairsAdded=0;nodes=0;nodeCap=6000+rnd()%20000;
    dfs(0);
    for(int t=0;t<k;t++)p[S[t]]=bestAssign[t];
    build();
    if(distinct>bestscore){bestscore=distinct;memcpy(bestp,p,sizeof(p));printf("it %lld score %d\n",it,distinct);fflush(stdout);save();stag=0;}
    else stag++;
    if(stag>25){ // perturb from best or current
      if((rnd()%2)==0) memcpy(p,bestp,sizeof(p));
      int m=2+rnd()%4;
      for(int t=0;t<m;t++){int a=rnd()%N,b=rnd()%N;if(a!=b){int tmp=p[a];p[a]=p[b];p[b]=tmp;}}
      build();stag=0;
    }
    it++;
  }
  printf("iters %lld best %d check %d\n",it,bestscore,scoreperm(bestp));
  save();
  for(int i=0;i<N;i++)printf("%d ",bestp[i]);printf("\n");
  return 0;
}
