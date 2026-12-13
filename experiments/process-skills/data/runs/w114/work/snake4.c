#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
#define D0 7
#define D1 8
#define D2 9

static int A[N][6];
static int blk[N];
static unsigned char inp[N];
static int cur[N], curLen, cnt_free;
static int best[N], bestLen = 0;
static double T0, TLIM;
static unsigned long long rs = 88172645463325252ULL;
static unsigned long long xr(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static long long nodes = 0, budget = 0, totalNodes = 0;
static int aborted = 0;

static void save(void){
  FILE *f = fopen("/work/solution.txt","w");
  for(int i=0;i<bestLen;i++){ int v=best[i]; fprintf(f,"%d %d %d\n", v/72, (v/9)%8, v%9); }
  fclose(f);
}

static inline void addv(int v){
  if(blk[v]==0) cnt_free--;
  inp[v]=1;
  for(int i=0;i<6;i++){ int w=A[v][i]; if(!inp[w]){ if(blk[w]==0) cnt_free--; blk[w]++; } }
}
static inline void undov(int v){
  inp[v]=0;
  for(int i=0;i<6;i++){ int w=A[v][i]; if(!inp[w]){ blk[w]--; if(blk[w]==0) cnt_free++; } }
  if(blk[v]==0) cnt_free++;
}

static void dfs(void){
  if(curLen>bestLen){ bestLen=curLen; memcpy(best,cur,sizeof(int)*curLen); save(); }
  if(curLen+cnt_free<=bestLen) return;
  if(++nodes > budget){ aborted=1; return; }
  if((nodes&65535)==0 && now()-T0>TLIM){ aborted=1; return; }
  int v = cur[curLen-1];
  int cand[6], key[6], nc=0;
  for(int i=0;i<6;i++){
    int u=A[v][i];
    if(inp[u]||blk[u]!=1) continue;
    int s=0;
    for(int j=0;j<6;j++){ int w=A[u][j]; if(!inp[w] && blk[w]==0) s++; }
    cand[nc]=u; key[nc]=s*4096 + (int)(xr()&4095); nc++;
  }
  for(int i=1;i<nc;i++){
    int ck=key[i], cu=cand[i], j=i-1;
    while(j>=0 && key[j]>ck){ key[j+1]=key[j]; cand[j+1]=cand[j]; j--; }
    key[j+1]=ck; cand[j+1]=cu;
  }
  for(int i=0;i<nc;i++){
    int u=cand[i];
    cur[curLen++]=u; addv(u);
    dfs();
    undov(u); curLen--;
    if(aborted) return;
  }
}

static void reset_state(void){
  memset(inp,0,sizeof(inp)); memset(blk,0,sizeof(blk)); cnt_free=N; curLen=0;
}

static void greedy_random(void){
  reset_state();
  int s=(int)(xr()%N);
  cur[curLen++]=s; addv(s);
  for(;;){
    int v=cur[curLen-1], cand[6], key[6], nc=0;
    for(int i=0;i<6;i++){
      int u=A[v][i];
      if(inp[u]||blk[u]!=1) continue;
      int sc=0;
      for(int j=0;j<6;j++){ int w=A[u][j]; if(!inp[w] && blk[w]==0) sc++; }
      cand[nc]=u; key[nc]=sc*4096 + (int)(xr()&4095); nc++;
    }
    if(!nc) break;
    int bi=0; for(int i=1;i<nc;i++) if(key[i]<key[bi]) bi=i;
    cur[curLen++]=cand[bi]; addv(cand[bi]);
  }
  if(curLen>bestLen){ bestLen=curLen; memcpy(best,cur,sizeof(int)*curLen); save(); }
}

int main(int argc,char**argv){
  TLIM = (argc>1)? atof(argv[1]) : 20.0;
  if(argc>2) rs = strtoull(argv[2],0,10)*2654435761ULL+12345ULL;
  if(argc>3) budget = atoll(argv[3]); else budget = 200000;
  T0=now();
  int dims[3]={D0,D1,D2};
  for(int x=0;x<D0;x++)for(int y=0;y<D1;y++)for(int z=0;z<D2;z++){
    int v=x*72+y*9+z; int c[3]={x,y,z}; int k=0;
    for(int d=0;d<3;d++){
      int p[3]={c[0],c[1],c[2]};
      p[d]=(p[d]+1)%dims[d]; A[v][k++]=p[0]*72+p[1]*9+p[2];
      p[d]=c[d]; p[d]=(p[d]+dims[d]-1)%dims[d]; A[v][k++]=p[0]*72+p[1]*9+p[2];
    }
  }
  /* load initial best from solution.txt if present */
  {FILE*f=fopen("/work/solution.txt","r");
   if(f){int x,y,z;bestLen=0;while(fscanf(f,"%d %d %d",&x,&y,&z)==3){best[bestLen++]=x*72+y*9+z;}
     fclose(f); if(bestLen>N) bestLen=0;}
  }
  long long it=0;
  while(now()-T0<TLIM*0.05){ greedy_random(); it++; }
  fprintf(stderr,"greedy %lld iters best %d\n",it,bestLen);
  /* iterated local search */
  int tmp[N];
  it=0;
  while(now()-T0<TLIM){
    int k;
    if((xr()%100)<15 || bestLen<5){
      /* fresh random start with short random prefix length */
      reset_state();
      int s=(int)(xr()%N); cur[curLen++]=s; addv(s);
    } else {
      /* prefix of best */
      int t = (int)(xr()%100);
      int back;
      if(t<50) back = (int)(xr()%8);
      else if(t<85) back = 8 + (int)(xr()%25);
      else back = 33 + (int)(xr()%60);
      k = bestLen - back; if(k<1) k=1;
      if(k>bestLen) k=bestLen;
      reset_state();
      memcpy(tmp,best,sizeof(int)*bestLen);
      for(int i=0;i<k;i++){ cur[curLen++]=tmp[i]; addv(tmp[i]); }
    }
    aborted=0; nodes=0;
    dfs();
    totalNodes+=nodes;
    it++;
    if(bestLen>=N) break;
  }
  fprintf(stderr,"ils %lld iters nodes %lld best %d t=%.2f\n",it,totalNodes,bestLen,now()-T0);
  save();
  printf("BEST %d\n",bestLen);
  return 0;
}
