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
static int cnt[N], par[N];
static int path[N], bestPath[N], best;
static int curBestPath[N], curBest;
static int zeroE, zeroO;
static int thresh;
static long long nodes, nodeLimit;
static double tlimit;
static clock_t t0;
static unsigned long long rs;
static int timeout, budgetHit;
static char outfile[256]="best3.txt";

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }
static inline int rnd(int n){ return (int)(xr()%(unsigned)n); }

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
static void clear(void){ memset(inS,0,N); memset(cnt,0,N*sizeof(int)); zeroE=252; zeroO=252; }

static void dfs(int s){
  if(timeout||budgetHit) return;
  if(++nodes>nodeLimit){ budgetHit=1; return; }
  if((nodes&32767)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit){ timeout=1; return; } }
  if(s>curBest){ curBest=s; memcpy(curBestPath,path,s*sizeof(int)); }
  int cur=path[s-1];
  int cand[6], nc=0, ncSame=0, ncOpp=0;
  int cp=par[cur];
  for(int i=0;i<6;i++){ int w=nb[cur][i]; if(!inS[w]&&cnt[w]==1){ cand[nc++]=w; if(par[w]==cp) ncSame++; else ncOpp++; } }
  if(nc==0) return;
  int nSame, nOpp;
  if(cp) { nSame=zeroO+ncSame; nOpp=zeroE+ncOpp; } else { nSame=zeroE+ncSame; nOpp=zeroO+ncOpp; }
  int ub=s+nSame+nOpp;
  if(ub>s+2*nOpp) ub=s+2*nOpp;
  if(ub>s+2*nSame+1) ub=s+2*nSame+1;
  if(ub<=curBest) return;
  if(ub<=thresh) return;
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

/* load a path into state */
static void load(int *p,int len){
  clear();
  for(int i=0;i<len;i++){ path[i]=p[i]; push(p[i]); }
}

int main(int argc,char**argv){
  tlimit = argc>1? atof(argv[1]) : 10.0;
  long long budget = argc>2? atoll(argv[2]) : 5000;
  if(argc>3) strncpy(outfile,argv[3],255);
  rs = argc>4? strtoull(argv[4],0,10) : 88172645463325252ULL;
  if(!rs) rs=12345;
  build(); t0=clock(); best=0;
  /* greedy warm start */
  for(int rep=0;rep<300;rep++){
    clear(); int s=0; path[s++]=rnd(N); push(path[0]);
    for(;;){ int cur=path[s-1],c2[6],o2[6],nc2=0;
      for(int i=0;i<6;i++){ int w=nb[cur][i]; if(!inS[w]&&cnt[w]==1){ int o=0; for(int j=0;j<6;j++){int u=nb[w][j]; if(u!=cur&&!inS[u]&&cnt[u]==0)o++;} c2[nc2]=w;o2[nc2]=o;nc2++; } }
      if(!nc2) break;
      int bi=0,bv=o2[0]*16+(int)(xr()%16);
      for(int i=1;i<nc2;i++){ int v=o2[i]*16+(int)(xr()%16); if(v<bv){bv=v;bi=i;} }
      push(c2[bi]); path[s++]=c2[bi]; }
    if(s>best){ best=s; memcpy(bestPath,path,s*sizeof(int)); savebest(); }
  }
  printf("warm best %d t=%.2f\n",best,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout);
  int curLen=best; memcpy(curBestPath,bestPath,best*sizeof(int));
  long long iter=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
    iter++;
    if(rnd(20)==0 || curLen<3){
      /* full restart */
      clear(); int s=0; path[s++]=rnd(N); push(path[0]);
      while(1){ int cur=path[s-1],c2[6],o2[6],nc2=0;
        for(int i=0;i<6;i++){ int w=nb[cur][i]; if(!inS[w]&&cnt[w]==1){ int o=0; for(int j=0;j<6;j++){int u=nb[w][j]; if(u!=cur&&!inS[u]&&cnt[u]==0)o++;} c2[nc2]=w;o2[nc2]=o;nc2++; } }
        if(!nc2) break;
        int bi=0,bv=o2[0]*16+(int)(xr()%16);
        for(int i=1;i<nc2;i++){ int v=o2[i]*16+(int)(xr()%16); if(v<bv){bv=v;bi=i;} }
        push(c2[bi]); path[s++]=c2[bi]; }
      curLen=s; memcpy(curBestPath,path,s*sizeof(int));
      if(s>best){ best=s; memcpy(bestPath,path,s*sizeof(int)); savebest(); printf("restart best %d t=%.2f\n",best,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout);}
      continue;
    }
    /* load current solution */
    load(curBestPath,curLen);
    /* truncate randomly near the end, or reverse then truncate */
    int rev = rnd(3)==0;
    if(rev){
      for(int i=0;i<curLen/2;i++){ int t=curBestPath[i]; curBestPath[i]=curBestPath[curLen-1-i]; curBestPath[curLen-1-i]=t; }
      load(curBestPath,curLen);
    }
    int cut = 1 + rnd(curLen>60?60:curLen);
    int keep = curLen - cut; if(keep<1) keep=1;
    for(int i=curLen-1;i>=keep;i--) pop(path[i]);
    /* bounded DFS from keep */
    curBest=keep; memcpy(curBestPath,path,keep*sizeof(int));
    thresh = best - (int)(xr()%14); if(thresh<keep) thresh=keep;
    nodes=0; budgetHit=0; nodeLimit=budget;
    dfs(keep);
    curLen=curBest;
    if(curLen>best){ best=curLen; memcpy(bestPath,curBestPath,curLen*sizeof(int)); savebest();
      printf("iter %lld best %d t=%.2f\n",iter,best,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout); }
    if(timeout) break;
    /* occasionally reset to global best */
    if(rnd(4)==0){ curLen=best; memcpy(curBestPath,bestPath,best*sizeof(int)); }
  }
  printf("FINAL best %d iters %lld\n",best,iter);
  savebest();
  return 0;
}
