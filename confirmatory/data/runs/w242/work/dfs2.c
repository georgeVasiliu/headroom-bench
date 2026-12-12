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
static int par[N];
static int path[N], bestPath[N], best;
static int zeroE, zeroO;   /* free vertices (cnt==0, not in S) by parity */
static long long nodes, nodeLimit;
static double tlimit;
static clock_t t0;
static unsigned long long rs;
static int timeout, budgetHit;
static char outfile[256]="best.txt";

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void build(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%NX,y,z); nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z); nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ); nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
    par[v]=(x+y+z)&1;
  }
}
static void savebest(void){
  FILE*f=fopen(outfile,"w");
  for(int i=0;i<best;i++){ int v=bestPath[i];
    fprintf(f,"%d %d %d\n", v/(NY*NZ), (v/NZ)%NY, v%NZ); }
  fclose(f);
}
static inline void push(int v){
  if(cnt[v]==0){ if(par[v]) zeroO--; else zeroE--; }
  inS[v]=1;
  for(int i=0;i<6;i++){ int u=nb[v][i]; cnt[u]++; if(!inS[u]&&cnt[u]==1){ if(par[u]) zeroO--; else zeroE--; } }
}
static inline void pop(int v){
  for(int i=0;i<6;i++){ int u=nb[v][i]; if(!inS[u]&&cnt[u]==1){ if(par[u]) zeroO++; else zeroE++; } cnt[u]--; }
  inS[v]=0;
  if(cnt[v]==0){ if(par[v]) zeroO++; else zeroE++; }
}

static void dfs(int s){
  if(timeout||budgetHit) return;
  if(++nodes>nodeLimit){ budgetHit=1; return; }
  if((nodes&32767)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit){ timeout=1; return; } }
  if(s>best){ best=s; memcpy(bestPath,path,s*sizeof(int)); savebest();
    printf("best %d nodes %lld t %.2f\n",best,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout); }
  int cur=path[s-1];
  int cand[6], nc=0, ncSame=0, ncOpp=0;
  int cp=par[cur];
  for(int i=0;i<6;i++){ int w=nb[cur][i]; if(!inS[w]&&cnt[w]==1){ cand[nc++]=w; if(par[w]==cp) ncSame++; else ncOpp++; } }
  if(nc==0) return;
  int nSame=zeroE+ncSame, nOpp=zeroO+ncOpp;
  if(cp==1){ nSame=zeroO+ncSame; nOpp=zeroE+ncOpp; }
  int ub=s+nSame+nOpp;
  if(ub>s+2*nOpp) ub=s+2*nOpp;
  if(ub>s+2*nSame+1) ub=s+2*nSame+1;
  if(ub<=best) return;
  int opt[6];
  for(int i=0;i<nc;i++){
    int w=cand[i],o=0;
    for(int j=0;j<6;j++){ int u=nb[w][j]; if(u!=cur&&!inS[u]&&cnt[u]==0) o++; }
    opt[i]=o*16+(int)(xr()%16);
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
  tlimit = argc>1? atof(argv[1]) : 10.0;
  nodeLimit = argc>2? atoll(argv[2]) : 1000000000LL;
  if(argc>3) strncpy(outfile,argv[3],255);
  rs = argc>4? strtoull(argv[4],0,10) : 88172645463325252ULL;
  if(!rs) rs=12345;
  build();
  t0=clock(); tlimit=tlimit; best=0;
  /* warm start: greedy */
  for(int rep=0;rep<300;rep++){
    memset(inS,0,N); memset(cnt,0,N*sizeof(int)); zeroE=252; zeroO=252;
    int s=0; path[s++]=0; push(0);
    for(;;){ int cur=path[s-1],c2[6],o2[6],nc2=0;
      for(int i=0;i<6;i++){ int w=nb[cur][i]; if(!inS[w]&&cnt[w]==1){ int o=0; for(int j=0;j<6;j++){int u=nb[w][j]; if(u!=cur&&!inS[u]&&cnt[u]==0)o++;} c2[nc2]=w;o2[nc2]=o;nc2++; } }
      if(!nc2) break;
      int bi=0,bv=o2[0]*16+(int)(xr()%16);
      for(int i=1;i<nc2;i++){ int v=o2[i]*16+(int)(xr()%16); if(v<bv){bv=v;bi=i;} }
      push(c2[bi]); path[s++]=c2[bi]; }
    if(s>best){ best=s; memcpy(bestPath,path,s*sizeof(int)); savebest(); }
  }
  printf("warm best %d t=%.2f\n",best,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout);
  int start=0, second=idx(1,0,0);
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
    memset(inS,0,N); memset(cnt,0,N*sizeof(int)); zeroE=252; zeroO=252;
    nodes=0; budgetHit=0;
    path[0]=start; push(start);
    path[1]=second; push(second);
    dfs(2);
    if(timeout) break;
  }
  printf("FINAL best %d\n",best);
  savebest();
  return 0;
}
