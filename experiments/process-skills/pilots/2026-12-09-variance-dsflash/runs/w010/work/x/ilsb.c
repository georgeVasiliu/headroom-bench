#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 77
typedef unsigned long long u64;
static int M,NB;
static u64 adjA[N],adjB[N];
static signed char cntA[N][N],cntB[N][N];
static int e,ne;
static int eu[3000],ev[3000];
static int beu[3000],bev[3000],bne=0;
static u64 rs;
static const char*outf;
static int pairs[3000][2],npairs,perm[3000];
static inline u64 rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(rnd64()%(u64)m); }
static inline int can_add(int a,int b){
  u64 mA=adjB[b],mB=adjA[a];
  while(mA){ int x=__builtin_ctzll(mA); mA&=mA-1; if(cntA[a][x]) return 0; }
  while(mB){ int y=__builtin_ctzll(mB); mB&=mB-1; if(cntB[b][y]) return 0; }
  return 1;
}
static inline void add_edge(int a,int b){
  u64 mA=adjB[b],mB=adjA[a];
  adjA[a]|=1ULL<<b; adjB[b]|=1ULL<<a; e++;
  eu[ne]=a; ev[ne]=b; ne++;
  while(mA){ int x=__builtin_ctzll(mA); mA&=mA-1; cntA[a][x]++; cntA[x][a]++; }
  while(mB){ int y=__builtin_ctzll(mB); mB&=mB-1; cntB[b][y]++; cntB[y][b]++; }
}
static inline void del_edge(int idx){
  int a=eu[idx],b=ev[idx]; u64 mA,mB;
  adjA[a]&=~(1ULL<<b); adjB[b]&=~(1ULL<<a); e--;
  eu[idx]=eu[ne-1]; ev[idx]=ev[ne-1]; ne--;
  mA=adjB[b]; mB=adjA[a];
  while(mA){ int x=__builtin_ctzll(mA); mA&=mA-1; cntA[a][x]--; cntA[x][a]--; }
  while(mB){ int y=__builtin_ctzll(mB); mB&=mB-1; cntB[b][y]--; cntB[y][b]--; }
}
static void clearall(void){
  int i,j; memset(adjA,0,sizeof(adjA)); memset(adjB,0,sizeof(adjB));
  for(i=0;i<N;i++) for(j=0;j<N;j++){cntA[i][j]=0;cntB[i][j]=0;}
  e=0; ne=0;
}
static void greedy(void){
  int i;
  for(i=npairs-1;i>0;i--){ int k=rndi(i+1); int t=perm[i]; perm[i]=perm[k]; perm[k]=t; }
  for(i=0;i<npairs;i++){ int p=perm[i]; int a=pairs[p][0],b=pairs[p][1];
    if(can_add(a,b)) add_edge(a,b); }
}
static void setbest(void){ int i; bne=ne; for(i=0;i<ne;i++){beu[i]=eu[i];bev[i]=ev[i];} }
static void loadbest(void){ int i; clearall(); for(i=0;i<bne;i++) add_edge(beu[i],bev[i]); }
static void save(void){ FILE*f=fopen(outf,"w"); int i;
  for(i=0;i<bne;i++) fprintf(f,"%d %d\n",beu[i],M+bev[i]); fclose(f); }
int main(int argc,char**argv){
  double tlimit; int seed,i;
  outf=argc>1?argv[1]:"/work/solution.txt";
  tlimit=argc>2?atof(argv[2]):20.0;
  seed=argc>3?atoi(argv[3]):1;
  rs=1234567ULL*(u64)seed+987654321ULL; for(i=0;i<8;i++) rnd64();
  clock_t t0=clock();
  int mlist[16]={35,36,34,37,38,39,33,40,32,41,31,42,30,43,29,44};
  int mi=0;
  long long iters=0;
  while(1){
    M=mlist[mi%16]; mi++; NB=N-M;
    if(M>NB){ int t=M; M=NB; NB=t; } /* keep M smaller part */
    npairs=0;
    for(i=0;i<M;i++) for(int j=0;j<NB;j++){ pairs[npairs][0]=i; pairs[npairs][1]=j; perm[npairs]=npairs; npairs++; }
    clearall(); bne=0;
    /* greedy restarts */
    for(i=0;i<60;i++){ clearall(); greedy(); if(e>bne){ setbest(); save(); } }
    loadbest();
    int noimp=0;
    while(1){
      if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
      iters++;
      int k=1+rndi(4);
      for(i=0;i<k&&ne>0;i++) del_edge(rndi(ne));
      greedy();
      if(e>bne){ setbest(); save(); fprintf(stderr,"M %d best %d it %lld\n",M,bne,iters); noimp=0; }
      else { noimp++; if(e==bne&&rndi(3)==0) setbest(); }
      if(noimp>200000){ break; }
      loadbest();
    }
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
  }
  fprintf(stderr,"final best %d\n",bne); save();
  return 0;
}
