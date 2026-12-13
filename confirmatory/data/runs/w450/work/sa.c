#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#define N 504
#define W 8
static int IDX[64][64][64]; static int CX[N],CY[N],CZ[N];
static int NBL[N][6], NDIR=6;
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static uint64_t rngs=88172645463325252ULL;
static inline uint64_t rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rndn(int n){return (int)(rnd()%(uint64_t)n);}
static int n; static uint8_t deg[N]; static uint64_t S[W]; static int active,excess; static int P=6;
static int bestsz=0; static uint64_t bestS[W];
static inline int isin(int v){return (S[v>>6]>>(v&63))&1;}
static inline int cost(void){return P*excess-active;}
static void addv(int v){
  int d=deg[v]; if(d>=1)active++; if(d>2)excess+=d-2;
  S[v>>6]|=1ULL<<(v&63);
  for(int i=0;i<NDIR;i++){int u=NBL[v][i]; if(isin(u)){if(deg[u]>=2)excess++;} deg[u]++;}
}
static void delv(int v){
  for(int i=0;i<NDIR;i++){int u=NBL[v][i]; deg[u]--; if(isin(u)){if(deg[u]>=2)excess--;}}
  int d=deg[v]; if(d>=1)active--; if(d>2)excess-=d-2;
  S[v>>6]&=~(1ULL<<(v&63));
}
static int comp[N], ncomp; static int comps[N][2];
static void analyze(void){
  static int seen[N]; memset(seen,0,sizeof(int)*n);
  int bestc=0,bestn=0; ncomp=0;
  for(int v=0;v<n;v++){ if(!isin(v)||seen[v])continue; int q[N],qh=0,qt=0; q[qt++]=v;seen[v]=1;int sz=0;
    while(qh<qt){int x=q[qh++];sz++; for(int i=0;i<NDIR;i++){int u=NBL[x][i]; if(isin(u)&&!seen[u]){seen[u]=1;q[qt++]=u;}}}
    if(sz>bestn){bestn=sz;bestc=v;}
  }
  if(bestn>bestsz){bestsz=bestn;memcpy(bestS,S,sizeof(S));
    FILE*f=fopen("/work/sa_best.txt","w");fprintf(f,"%d\n",bestn);fclose(f);}
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):10.0; P=argc>2?atoi(argv[2]):6; int LA=argc>3?atoi(argv[3]):5000;
  int DA=7,DB=8,DC=9;
  if(argc>6){DA=atoi(argv[4]);DB=atoi(argv[5]);DC=atoi(argv[6]);}
  if(argc>7) rngs=strtoull(argv[7],0,10)*2654435761ULL+12345;
  NDIR=(DA==1)?4:6; n=DA*DB*DC;
  int k=0;
  for(int x=0;x<DA;x++)for(int y=0;y<DB;y++)for(int z=0;z<DC;z++){IDX[x][y][z]=k;CX[k]=x;CY[k]=y;CZ[k]=z;k++;}
  for(int x=0;x<DA;x++)for(int y=0;y<DB;y++)for(int z=0;z<DC;z++){
    int v=IDX[x][y][z],kk=0;
    int nb[6][3]={{((x+1)%DA),y,z},{((x+DA-1)%DA),y,z},{x,(y+1)%DB,z},{x,(y+DB-1)%DB,z},{x,y,(z+1)%DC},{x,y,(z+DC-1)%DC}};
    for(int i=0;i<6;i++){ if(DA==1&&i<2)continue; NBL[v][kk++]=IDX[nb[i][0]][nb[i][1]][nb[i][2]]; }
  }
  int *hist=malloc(sizeof(int)*LA); memset(hist,0,sizeof(int)*LA);
  /* init: random subset */
  memset(S,0,sizeof(S)); memset(deg,0,sizeof(deg)); active=0;excess=0;
  for(int v=0;v<n;v++) if(rnd()%2) addv(v);
  int cur=cost(); double t0=now(),dead=t0+tl; long long it=0;
  while(now()<dead){
    for(int rep=0;rep<20000;rep++){
      it++;
      int v=rndn(n); int c0=cost();
      if(isin(v)) delv(v); else addv(v);
      int c1=cost();
      int h=hist[it%LA];
      if(c1<=c0 || c1<=h){ hist[it%LA]=c1; }
      else { if(isin(v)) delv(v); else addv(v); }
      if((it&4095)==0) analyze();
    }
    analyze();
  }
  /* final: output best */
  memcpy(S,bestS,sizeof(S));
  memset(deg,0,sizeof(deg)); active=0;excess=0;
  for(int v=0;v<n;v++) if(isin(v)) for(int i=0;i<NDIR;i++) deg[NBL[v][i]]++;
  analyze();
  /* walk largest component into a path file */
  {
    static int seen[N]; memset(seen,0,sizeof(int)*n); int bestc=-1,bestn=0;
    for(int v=0;v<n;v++){ if(!isin(v)||seen[v])continue; int q[N],qh=0,qt=0;q[qt++]=v;seen[v]=1;int sz=0;
      while(qh<qt){int x=q[qh++];sz++;for(int i=0;i<NDIR;i++){int u=NBL[x][i];if(isin(u)&&!seen[u]){seen[u]=1;q[qt++]=u;}}}
      if(sz>bestn){bestn=sz;bestc=v;}}
    if(bestc>=0){
      /* find an endpoint or any vertex */
      int start=bestc; for(int v=0;v<n;v++) if(isin(v)&&deg[v]<=1){ /*check same comp*/ }
      int path[N],L=0; int prev=-1,cur2=start;
      while(1){ path[L++]=cur2; int nxt=-1; for(int i=0;i<NDIR;i++){int u=NBL[cur2][i]; if(isin(u)&&u!=prev){ if(L>1 && u==path[0]) {nxt=-2;break;} nxt=u;break;}}
        if(nxt==-2||nxt<0) break; prev=cur2; cur2=nxt; }
      FILE*f=fopen("/work/sa_path.txt","w");
      for(int i=0;i<L;i++) fprintf(f,"%d %d %d\n",CX[path[i]],CY[path[i]],CZ[path[i]]);
      fclose(f);
      printf("largest comp %d walked %d\n",bestn,L);
    }
  }
  printf("best comp %d iters %lld\n",bestsz,it);
  return 0;
}
