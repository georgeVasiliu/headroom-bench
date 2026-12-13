#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int divs[N+2][26]; static int ndiv[N+2]; static int Ld[N+2];
typedef struct { long long cost; int par; int bit; } Cand;
static signed char *xs; static short *ts; static long long *cs;
static signed char *nxs; static short *nts; static long long *ncs;
static int B;
static void build(){
  for(int d=1;d<=N;d++) Ld[d]=N/d;
  for(int v=1;v<=N;v++){ ndiv[v]=0; for(int d=1;d*d<=v;d++) if(v%d==0){ divs[v][ndiv[v]++]=d; if(d!=v/d) divs[v][ndiv[v]++]=v/d; } }
}
static void alloc(int b){
  xs=malloc((size_t)b*(N+1)); ts=malloc(sizeof(short)*(size_t)b*(N+1)); cs=malloc(sizeof(long long)*b);
  nxs=malloc((size_t)b*(N+1)); nts=malloc(sizeof(short)*(size_t)b*(N+1)); ncs=malloc(sizeof(long long)*b);
}
int main(int argc,char**argv){
  build();
  B=argc>1?atoi(argv[1]):100;
  alloc(B);
  // init
  memset(xs,0,(size_t)B*(N+1)); memset(ts,0,sizeof(short)*(size_t)B*(N+1)); cs[0]=0;
  int nb=1;
  Cand *cand=malloc(sizeof(Cand)*2*B);
  int *idx=malloc(sizeof(int)*2*B);
  for(int i=1;i<=N;i++){
    int nc=0;
    for(int b=0;b<nb;b++){
      for(int bit=0;bit<2;bit++){
        int xi=bit?1:-1;
        long long c=cs[b];
        signed char *xb=xs+(size_t)b*(N+1); short *tb=ts+(size_t)b*(N+1);
        for(int j=0;j<ndiv[i];j++){ int d=divs[i][j]; int v=tb[d]+xi; c+=(long long)v*v; }
        cand[nc].cost=c; cand[nc].par=b; cand[nc].bit=bit; nc++;
      }
    }
    // select B smallest by cost (partial selection sort on cost)
    // simple: sort indices by cost using qsort
    int cnt = nc<B?nc:B;
    // partial selection
    for(int k=0;k<cnt;k++){ int bi=k; for(int j=k+1;j<nc;j++) if(cand[j].cost<cand[bi].cost) bi=j;
      Cand t=cand[k]; cand[k]=cand[bi]; cand[bi]=t; }
    for(int k=0;k<cnt;k++){
      int p=cand[k].par, bit=cand[k].bit;
      memcpy(nxs+(size_t)k*(N+1), xs+(size_t)p*(N+1), N+1);
      memcpy(nts+(size_t)k*(N+1), ts+(size_t)p*(N+1), sizeof(short)*(N+1));
      nxs[(size_t)k*(N+1)+i] = bit?1:-1;
      int xi=bit?1:-1; short *tb=nts+(size_t)k*(N+1);
      for(int j=0;j<ndiv[i];j++) tb[divs[i][j]]+=xi;
      ncs[k]=cand[k].cost;
    }
    signed char *tmp=xs; xs=nxs; nxs=tmp;
    short *tm2=ts; ts=nts; nts=tm2;
    long long *tm3=cs; cs=ncs; ncs=tm3;
    nb=cnt;
    if(i%100==0) fprintf(stderr,"i=%d nb=%d bestcost=%lld\n",i,nb,cs[0]);
  }
  int bi=0; for(int k=1;k<nb;k++) if(cs[k]<cs[bi]) bi=k;
  printf("BEAM %d BEST %lld\n",B,cs[bi]);
  FILE*f=fopen("beam_best.txt","w"); for(int i=1;i<=N;i++) fputc(xs[(size_t)bi*(N+1)+i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  return 0;
}
