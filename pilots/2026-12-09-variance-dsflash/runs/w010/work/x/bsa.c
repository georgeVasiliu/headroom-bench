#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 77
typedef unsigned long long u64;
static int M;                 /* |A| ; B = N-M */
static u64 adjA[N], adjB[N];  /* adjA[a]: mask over B (bit j = b_j), adjB[b]: mask over A */
static signed char cntA[N][N], cntB[N][N];
static int V,e;
static double lam;
static u64 rs;
static int bestE=0;
static const char*outf;
static inline u64 rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(rnd64()%(u64)m); }
static inline double rndd(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }
static int bsaved[N][N];
static void savebest(void){
  FILE*f=fopen(outf,"w"); int i,j;
  for(i=0;i<M;i++) for(j=0;j<N-M;j++) if((adjA[i]>>j)&1) fprintf(f,"%d %d\n",i,M+j);
  fclose(f);
}
int main(int argc,char**argv){
  double tlimit; int seed,i,j;
  outf=argc>1?argv[1]:"/work/solution.txt";
  tlimit=argc>2?atof(argv[2]):20.0;
  M=argc>3?atoi(argv[3]):38;
  seed=argc>4?atoi(argv[4]):1;
  rs=1234567ULL*(u64)seed+987654321ULL; for(i=0;i<8;i++) rnd64();
  memset(adjA,0,sizeof(adjA)); memset(adjB,0,sizeof(adjB));
  memset(cntA,0,sizeof(cntA)); memset(cntB,0,sizeof(cntB));
  V=0;e=0;lam=2.0;
  clock_t t0=clock();
  long long it=0, acc=0;
  int nb=N-M;
  double T=0.9;
  while(1){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    int a=rndi(M), b=rndi(nb);
    u64 bitA=1ULL<<a, bitB=1ULL<<b;
    int dV=0,de,delta;
    u64 mB=adjA[a];   /* b's neighbors among A */
    u64 mA=adjB[b];   /* a's neighbors among B */
    if((mB>>b)&1){
      de=-1;
      { u64 t=mA; while(t){ int x=__builtin_ctzll(t); t&=t-1; if(x!=a&&cntA[a][x]==2) dV--; } }
      { u64 t=mB; while(t){ int y=__builtin_ctzll(t); t&=t-1; if(y!=b&&cntB[b][y]==2) dV--; } }
    } else {
      de=1;
      { u64 t=mA; while(t){ int x=__builtin_ctzll(t); t&=t-1; if(cntA[a][x]==1) dV++; } }
      { u64 t=mB; while(t){ int y=__builtin_ctzll(t); t&=t-1; if(cntB[b][y]==1) dV++; } }
    }
    delta=(int)(lam*dV)-de;
    it++;
    if(delta<=0 || rndd()<exp(-(double)delta/T)){
      acc++;
      if(de>0){
        adjA[a]|=bitB; adjB[b]|=bitA; e++;
        { u64 t=mA; while(t){ int x=__builtin_ctzll(t); t&=t-1; if(cntA[a][x]==1) V++; cntA[a][x]++; cntA[x][a]=cntA[a][x]; } }
        { u64 t=mB; while(t){ int y=__builtin_ctzll(t); t&=t-1; if(cntB[b][y]==1) V++; cntB[b][y]++; cntB[y][b]=cntB[b][y]; } }
      } else {
        adjA[a]&=~bitB; adjB[b]&=~bitA; e--;
        { u64 t=mA; while(t){ int x=__builtin_ctzll(t); t&=t-1; if(x!=a){ if(cntA[a][x]==2) V--; cntA[a][x]--; cntA[x][a]=cntA[a][x]; } } }
        { u64 t=mB; while(t){ int y=__builtin_ctzll(t); t&=t-1; if(y!=b){ if(cntB[b][y]==2) V--; cntB[b][y]--; cntB[y][b]=cntB[b][y]; } } }
      }
      if(V==0&&e>bestE){ bestE=e; savebest(); fprintf(stderr,"best %d it %lld\n",e,it); }
    }
    if((it&1023)==0){
      if(V>0){ lam*=1.06; if(lam>30) lam=30; } else { lam*=0.94; if(lam<0.8) lam=0.8; }
    }
    T*=0.9999995; if(T<0.35) T=0.35;
  }
  fprintf(stderr,"final best %d e %d V %d it %lld acc %lld\n",bestE,e,V,it,acc);
  return 0;
}
