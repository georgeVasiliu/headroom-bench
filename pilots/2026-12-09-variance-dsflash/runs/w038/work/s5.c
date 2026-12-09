#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 77
static uint64_t adj[N][2], T2[N][2];
static int deg[N];
static int m, SPLIT;
static inline int bit(const uint64_t a[2], int i){ return (int)((a[i>>6]>>(i&63))&1ULL); }
static inline int ok(int u,int v){
  return !((T2[u][0]&adj[v][0])|(T2[u][1]&adj[v][1]));
}
static void rebuild_T(int u){
  uint64_t t0=0,t1=0, a0=adj[u][0],a1=adj[u][1];
  while(a0|a1){ int y; if(a0){y=__builtin_ctzll(a0);a0&=a0-1;} else {y=64+__builtin_ctzll(a1);a1&=a1-1;} t0|=adj[y][0]; t1|=adj[y][1]; }
  T2[u][0]=t0; T2[u][1]=t1;
}
static void add_edge(int u,int v){
  adj[u][v>>6]|=1ULL<<(v&63); adj[v][u>>6]|=1ULL<<(u&63); m++; deg[u]++; deg[v]++;
  for(int w=0;w<N;w++) if(bit(adj[u],w)){ T2[w][0]|=adj[u][0]; T2[w][1]|=adj[u][1]; }
  for(int w=0;w<N;w++) if(bit(adj[v],w)){ T2[w][0]|=adj[v][0]; T2[w][1]|=adj[v][1]; }
}
static void del_edge(int u,int v){
  int aff[N], na=0;
  for(int w=0;w<N;w++) if(bit(adj[u],w)) aff[na++]=w;
  for(int w=0;w<N;w++) if(bit(adj[v],w)){ int f=0; for(int i=0;i<na;i++) if(aff[i]==w){f=1;break;} if(!f) aff[na++]=w; }
  adj[u][v>>6]&=~(1ULL<<(v&63)); adj[v][u>>6]&=~(1ULL<<(u&63)); m--; deg[u]--; deg[v]--;
  for(int i=0;i<na;i++) rebuild_T(aff[i]);
}
static void clear_all(void){ memset(adj,0,sizeof adj); memset(T2,0,sizeof T2); memset(deg,0,sizeof deg); m=0; }
static void save_edges(int E[][2], int *cnt){ *cnt=0; for(int u=0;u<N;u++)for(int v=u+1;v<N;v++) if(bit(adj[u],v)){ E[*cnt][0]=u;E[*cnt][1]=v;(*cnt)++; } }
static void dump_edges(const char*p,int E[][2],int c){ FILE*f=fopen(p,"w"); for(int i=0;i<c;i++) fprintf(f,"%d %d\n",E[i][0],E[i][1]); fclose(f); }
static int cand[3000][2], ccnt;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned)n); }
static int addedL[3000][2], addedC;
/* buckets by deg sum */
static int bucket[64][3000]; static int bcnt[64];
static int greedy_fill(int maxpass,int mode){
  int added=0;
  for(int pass=0;pass<maxpass;pass++){
    ccnt=0;
    for(int u=0;u<SPLIT;u++)for(int v=SPLIT;v<N;v++) if(!bit(adj[u],v)){ cand[ccnt][0]=u;cand[ccnt][1]=v;ccnt++; }
    if(ccnt==0) break;
    /* bucket sort by deg sum (mode 0) or random (mode 1) */
    for(int i=0;i<64;i++) bcnt[i]=0;
    for(int i=0;i<ccnt;i++){ int k = mode? rndint(32) : (deg[cand[i][0]]+deg[cand[i][1]]); bucket[k][bcnt[k]++]=i; }
    int cnt=0;
    for(int k=0;k<64;k++){
      for(int j=bcnt[k]-1;j>0;j--){ int t=rndint(j+1); int a=bucket[k][j]; bucket[k][j]=bucket[k][t]; bucket[k][t]=a; }
      for(int j=0;j<bcnt[k];j++){
        int id=bucket[k][j]; int u=cand[id][0],v=cand[id][1];
        if(bit(adj[u],v)) continue;
        if(ok(u,v)){ add_edge(u,v); addedL[addedC][0]=u;addedL[addedC][1]=v;addedC++;cnt++; }
      }
    }
    added+=cnt; if(cnt==0) break;
  }
  return added;
}
int main(int argc,char**argv){
  rs=0x9E3779B97F4A7C15ULL; if(argc>1) rs=strtoull(argv[1],0,10)*2654435761ULL+12345;
  double tlim=argc>2?atof(argv[2]):10.0;
  const char*out=argc>3?argv[3]:"/work/bb.txt";
  SPLIT=argc>4?atoi(argv[4]):38;
  int mode=argc>5?atoi(argv[5]):0;
  clock_t t0=clock();
  int best[3000][2],bestcnt=0;
  clear_all(); addedC=0; greedy_fill(30,mode); save_edges(best,&bestcnt);
  printf("split %d mode %d init %d\n",SPLIT,mode,bestcnt); fflush(stdout);
  dump_edges(out,best,bestcnt);
  int curcnt=bestcnt; long iters=0; int remL[128][2];
  while(1){
    iters++;
    if((iters&63)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
    int nrem=0;
    int strat=rndint(100);
    if(strat<35){
      /* vertex ruin: remove all edges of one vertex */
      int u=rndint(N);
      for(int v=0;v<N;v++) if(bit(adj[u],v)){ del_edge(u,v); remL[nrem][0]=u; remL[nrem][1]=v; nrem++; }
    } else if(strat<65){
      /* cross ruin: one point and one line */
      int p=rndint(SPLIT), l=SPLIT+rndint(N-SPLIT);
      for(int v=0;v<N;v++) if(bit(adj[p],v)){ del_edge(p,v); remL[nrem][0]=p; remL[nrem][1]=v; nrem++; }
      for(int u=0;u<N;u++) if(bit(adj[l],u)){ del_edge(l,u); remL[nrem][0]=l; remL[nrem][1]=u; nrem++; }
    } else {
      int nr = (strat<85)? 1+rndint(6) : 1+rndint(16);
      for(int k=0;k<nr&&m>0;k++){
        int u=rndint(N), found=-1, cntd=0;
        for(int v=0;v<N;v++) if(bit(adj[u],v)){ cntd++; if(rndint(cntd)==0) found=v; }
        if(found<0) continue;
        del_edge(u,found); remL[nrem][0]=u; remL[nrem][1]=found; nrem++;
      }
    }
    addedC=0; greedy_fill(30,(rndint(10)<7)?mode:1-mode);
    int nm=m;
    if(nm>bestcnt){ bestcnt=nm; save_edges(best,&bestcnt); dump_edges(out,best,bestcnt); printf("best %d (iter %ld)\n",bestcnt,iters); fflush(stdout); }
    int accept=(nm>=curcnt)||(rndint(1000)<20);
    if(accept) curcnt=nm;
    else { for(int i=0;i<addedC;i++) del_edge(addedL[i][0],addedL[i][1]); for(int i=0;i<nrem;i++) add_edge(remL[i][0],remL[i][1]); }
  }
  printf("final best %d iters %ld\n",bestcnt,iters);
  return 0;
}
