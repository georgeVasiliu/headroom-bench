#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504

static int nb[N][6];
static unsigned char inS[N];
static int cnt[N];
static int path[N], bestPath[N], best;
static int zeroCount;
static long long nodes, nodeLimit;
static double tlimit;
static clock_t t0;
static unsigned long long rs;
static int timeout, budgetHit;
static char outfile[256] = "best.txt";

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void build(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%NX,y,z);
    nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z);
    nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ);
    nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
}

static void savebest(void){
  FILE*f=fopen(outfile,"w");
  for(int i=0;i<best;i++){
    int v=bestPath[i];
    fprintf(f,"%d %d %d\n", v/(NY*NZ), (v/NZ)%NY, v%NZ);
  }
  fclose(f);
}

static void push(int v){
  if(cnt[v]==0) zeroCount--;
  inS[v]=1;
  for(int i=0;i<6;i++){ int u=nb[v][i]; cnt[u]++; if(!inS[u]&&cnt[u]==1) zeroCount--; }
}
static void pop(int v){
  for(int i=0;i<6;i++){ int u=nb[v][i]; if(!inS[u]&&cnt[u]==1) zeroCount++; cnt[u]--; }
  inS[v]=0;
  if(cnt[v]==0) zeroCount++;
}

static void dfs(int s){
  if(timeout||budgetHit) return;
  if(++nodes>nodeLimit){ budgetHit=1; return; }
  if((nodes&65535)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlimit){timeout=1;return;} }
  if(s>best){ best=s; memcpy(bestPath,path,s*sizeof(int)); savebest();
    printf("best %d  nodes %lld  t %.1f\n",best,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout); }
  int cur=path[s-1];
  int cand[6], nc=0;
  for(int i=0;i<6;i++){ int w=nb[cur][i]; if(!inS[w]&&cnt[w]==1) cand[nc++]=w; }
  if(nc==0) return;
  if(s+zeroCount+nc-1 <= best) return;
  int opt[6];
  for(int i=0;i<nc;i++){
    int w=cand[i],o=0;
    for(int j=0;j<6;j++){ int u=nb[w][j]; if(u!=cur&&!inS[u]&&cnt[u]==0) o++; }
    opt[i]=o*16 + (int)(xr()%16);
  }
  for(int i=1;i<nc;i++){ int k=cand[i],ko=opt[i],j=i-1;
    while(j>=0&&opt[j]>ko){cand[j+1]=cand[j];opt[j+1]=opt[j];j--;}
    cand[j+1]=k;opt[j+1]=ko; }
  for(int i=0;i<nc;i++){
    int w=cand[i];
    push(w); path[s]=w; dfs(s+1); pop(w);
    if(timeout||budgetHit) return;
  }
}

int main(int argc,char**argv){
  double tlim = argc>1? atof(argv[1]) : 10.0;
  long long nl = argc>2? atoll(argv[2]) : 1000000;
  if(argc>3) strncpy(outfile,argv[3],255);
  rs = argc>4? strtoull(argv[4],0,10) : 88172645463325252ULL;
  if(!rs) rs=12345;
  build();
  t0=clock(); tlimit=tlim; best=0;
  int start=0, second=idx(1,0,0);
  double bestAtStart=0;
  (void)bestAtStart;
  // restarts with per-run node budget
  for(int rep=0; rep<100000; rep++){
    if((double)(clock()-t0)/CLOCKS_PER_SEC > tlimit) break;
    memset(inS,0,sizeof(inS)); memset(cnt,0,sizeof(cnt));
    zeroCount=N; nodes=0; budgetHit=0;
    path[0]=start; push(start);
    path[1]=second; push(second);
    nodeLimit = nl;
    dfs(2);
    if(timeout) break;
    if(rep%50==0) fprintf(stderr,"rep %d best %d\n",rep,best);
  }
  printf("FINAL best %d\n",best);
  savebest();
  return 0;
}
