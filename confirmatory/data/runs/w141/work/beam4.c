#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int divs[N+2][26]; static int ndiv[N+2]; static int Ld[N+2];
static signed char *xs; static short *ts; static long long *cs;
static signed char *nxs; static short *nts; static long long *ncs;
static int B; static long long NOISE;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline double urand(){ return (xr()>>11)*(1.0/9007199254740992.0); }
static void build(){
  for(int d=1;d<=N;d++) Ld[d]=N/d;
  for(int v=1;v<=N;v++){ ndiv[v]=0; for(int d=1;d*d<=v;d++) if(v%d==0){ divs[v][ndiv[v]++]=d; if(d!=v/d) divs[v][ndiv[v]++]=v/d; } }
}
static long long *keys; static int *hpos; static long long *sc;
// max-heap of candidate indices ordered by key
static int hn;
static inline void siftdown(int i){
  for(;;){ int l=2*i+1,r=l+1,m=i;
    if(l<hn && keys[hpos[l]]>keys[hpos[m]]) m=l;
    if(r<hn && keys[hpos[r]]>keys[hpos[m]]) m=r;
    if(m==i) break; int t=hpos[i];hpos[i]=hpos[m];hpos[m]=t; i=m; }
}
int main(int argc,char**argv){
  build();
  B=argc>1?atoi(argv[1]):100; NOISE=argc>2?atoll(argv[2]):0;
  long long seed=argc>3?atoll(argv[3]):1; rngs^=(unsigned long long)seed*2654435761ULL;
  const char*outf=argc>4?argv[4]:"beam4_best.txt";
  size_t sz=(size_t)B*(N+1);
  xs=malloc(sz); ts=malloc(sizeof(short)*sz); cs=malloc(sizeof(long long)*B);
  nxs=malloc(sz); nts=malloc(sizeof(short)*sz); ncs=malloc(sizeof(long long)*B);
  memset(xs,0,sz); memset(ts,0,sizeof(short)*sz); cs[0]=0;
  int nb=1;
  keys=malloc(sizeof(long long)*2*B); sc=malloc(sizeof(long long)*2*B);
  int *par=malloc(sizeof(int)*2*B); signed char *bit=malloc(2*B);
  hpos=malloc(sizeof(int)*B);
  for(int i=1;i<=N;i++){
    int nc=0;
    for(int b=0;b<nb;b++){
      short *tb=ts+(size_t)b*(N+1);
      for(int bi=0;bi<2;bi++){
        int xi=bi?1:-1;
        long long c=cs[b];
        for(int j=0;j<ndiv[i];j++){ int d=divs[i][j]; int v=tb[d]+xi; c+=(long long)v*v; }
        sc[nc]=c; keys[nc]= c + (NOISE>0? (long long)(NOISE*(urand()-0.5)) : 0);
        par[nc]=b; bit[nc]=bi; nc++;
      }
    }
    int cnt = nc<B?nc:B;
    hn=0;
    if(cnt<nc){
      for(int k=0;k<cnt;k++){ hpos[hn++]=k; }
      for(int k=hn/2-1;k>=0;k--) siftdown(k);
      for(int k=cnt;k<nc;k++){ if(keys[k]<keys[hpos[0]]){ hpos[0]=k; siftdown(0); } }
    } else { for(int k=0;k<cnt;k++){ hpos[hn++]=k; } }
    for(int k=0;k<cnt;k++){
      int ci=hpos[k];
      int p=par[ci], bt=bit[ci];
      memcpy(nxs+(size_t)k*(N+1), xs+(size_t)p*(N+1), N+1);
      memcpy(nts+(size_t)k*(N+1), ts+(size_t)p*(N+1), sizeof(short)*(N+1));
      nxs[(size_t)k*(N+1)+i] = bt?1:-1;
      int xi=bt?1:-1; short *tb=nts+(size_t)k*(N+1);
      for(int j=0;j<ndiv[i];j++) tb[divs[i][j]]+=xi;
      ncs[k]=sc[ci];
    }
    signed char *t1=xs; xs=nxs; nxs=t1;
    short *t2=ts; ts=nts; nts=t2;
    long long *t3=cs; cs=ncs; ncs=t3;
    nb=cnt;
  }
  int bi=0; for(int k=1;k<nb;k++) if(cs[k]<cs[bi]) bi=k;
  printf("B=%d NOISE=%lld seed=%lld BEST %lld\n",B,NOISE,seed,cs[bi]);
  char tmp[512]; snprintf(tmp,sizeof(tmp),"%s.tmp",outf);
  FILE*f=fopen(tmp,"w"); for(int i=1;i<=N;i++) fputc(xs[(size_t)bi*(N+1)+i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  rename(tmp,outf);
  return 0;
}
