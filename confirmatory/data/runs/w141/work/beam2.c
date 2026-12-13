#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int divs[N+2][26]; static int ndiv[N+2]; static int Ld[N+2];
typedef struct { double score; long long cost; int par; int bit; } Cand;
static signed char *xs; static short *ts; static long long *cs;
static signed char *nxs; static short *nts; static long long *ncs;
static int B; static double LAM;
static void build(){
  for(int d=1;d<=N;d++) Ld[d]=N/d;
  for(int v=1;v<=N;v++){ ndiv[v]=0; for(int d=1;d*d<=v;d++) if(v%d==0){ divs[v][ndiv[v]++]=d; if(d!=v/d) divs[v][ndiv[v]++]=v/d; } }
}
int main(int argc,char**argv){
  build();
  B=argc>1?atoi(argv[1]):100; LAM=argc>2?atof(argv[2]):0.0;
  size_t sz=(size_t)B*(N+1);
  xs=malloc(sz); ts=malloc(sizeof(short)*sz); cs=malloc(sizeof(long long)*B);
  nxs=malloc(sz); nts=malloc(sizeof(short)*sz); ncs=malloc(sizeof(long long)*B);
  memset(xs,0,sz); memset(ts,0,sizeof(short)*sz); cs[0]=0;
  int nb=1;
  Cand *cand=malloc(sizeof(Cand)*2*B);
  for(int i=1;i<=N;i++){
    int nc=0;
    for(int b=0;b<nb;b++){
      short *tb=ts+(size_t)b*(N+1);
      for(int bit=0;bit<2;bit++){
        int xi=bit?1:-1;
        long long c=cs[b]; double h=0;
        for(int j=0;j<ndiv[i];j++){ int d=divs[i][j]; int v=tb[d]+xi; c+=(long long)v*v; }
        if(LAM>0){ for(int d=1;d<=N;d++){ int R=Ld[d]-i/d; if(R>0){ int v=tb[d]+((i%d==0)?xi:0); h+=(double)R*v*v; } } }
        cand[nc].cost=c; cand[nc].score=(double)c+LAM*h; cand[nc].par=b; cand[nc].bit=bit; nc++;
      }
    }
    int cnt = nc<B?nc:B;
    for(int k=0;k<cnt;k++){ int bi=k; for(int j=k+1;j<nc;j++) if(cand[j].score<cand[bi].score) bi=j;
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
    signed char *t1=xs; xs=nxs; nxs=t1;
    short *t2=ts; ts=nts; nts=t2;
    long long *t3=cs; cs=ncs; ncs=t3;
    nb=cnt;
  }
  int bi=0; for(int k=1;k<nb;k++) if(cs[k]<cs[bi]) bi=k;
  printf("B=%d LAM=%g BEST %lld\n",B,LAM,cs[bi]);
  if(argc>3){ FILE*f=fopen(argv[3],"w"); for(int i=1;i<=N;i++) fputc(xs[(size_t)bi*(N+1)+i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
  return 0;
}
