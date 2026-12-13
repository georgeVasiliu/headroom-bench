#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int divs[N+2][26]; static int ndiv[N+2]; static int Ld[N+2];
static signed char *xs; static short *ts; static long long *cs; static double *hs;
static signed char *nxs; static short *nts; static long long *ncs; static double *nhs;
static int B; static long long NOISE; static double LAM;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline double urand(){ return (xr()>>11)*(1.0/9007199254740992.0); }
static void build(){
  for(int d=1;d<=N;d++) Ld[d]=N/d;
  for(int v=1;v<=N;v++){ ndiv[v]=0; for(int d=1;d*d<=v;d++) if(v%d==0){ divs[v][ndiv[v]++]=d; if(d!=v/d) divs[v][ndiv[v]++]=v/d; } }
}
static long long *keys; static int *hpos; static long long *sc;
static int hn;
static inline void siftdown(int i){
  for(;;){ int l=2*i+1,r=l+1,m=i;
    if(l<hn && keys[hpos[l]]>keys[hpos[m]]) m=l;
    if(r<hn && keys[hpos[r]]>keys[hpos[m]]) m=r;
    if(m==i) break; int t=hpos[i];hpos[i]=hpos[m];hpos[m]=t; i=m; }
}
int main(int argc,char**argv){
  build();
  B=argc>1?atoi(argv[1]):100; NOISE=argc>2?atoll(argv[2]):0; LAM=argc>3?atof(argv[3]):0.0;
  long long seed=argc>4?atoll(argv[4]):1; rngs^=(unsigned long long)seed*2654435761ULL;
  const char*outf=argc>5?argv[5]:"beam5_best.txt";
  size_t sz=(size_t)B*(N+1);
  xs=malloc(sz); ts=malloc(sizeof(short)*sz); cs=malloc(sizeof(long long)*B); hs=malloc(sizeof(double)*B);
  nxs=malloc(sz); nts=malloc(sizeof(short)*sz); ncs=malloc(sizeof(long long)*B); nhs=malloc(sizeof(double)*B);
  memset(xs,0,sz); memset(ts,0,sizeof(short)*sz); cs[0]=0; hs[0]=0;
  int nb=1;
  keys=malloc(sizeof(long long)*2*B); sc=malloc(sizeof(long long)*2*B); double *hs2=malloc(sizeof(double)*2*B);
  int *par=malloc(sizeof(int)*2*B); signed char *bit=malloc(2*B);
  hpos=malloc(sizeof(int)*B);
  for(int i=1;i<=N;i++){
    int nc=0;
    for(int b=0;b<nb;b++){
      short *tb=ts+(size_t)b*(N+1);
      for(int bi=0;bi<2;bi++){
        int xi=bi?1:-1;
        long long c=cs[b]; double dh=0;
        for(int j=0;j<ndiv[i];j++){ int d=divs[i][j]; int v=tb[d]+xi; c+=(long long)v*v;
          if(LAM>0){ int R=Ld[d]-i/d; dh += (double)R*((double)v*v-(double)tb[d]*tb[d]) - (double)v*v; } }
        sc[nc]=c; hs2[nc]=hs[b]+dh;
        double key=(double)c+LAM*hs2[nc];
        keys[nc]=(long long)(key*1024.0) + (NOISE>0? (long long)(NOISE*(urand()-0.5)) : 0);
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
      ncs[k]=sc[ci]; nhs[k]=hs2[ci];
    }
    signed char *t1=xs; xs=nxs; nxs=t1;
    short *t2=ts; ts=nts; nts=t2;
    long long *t3=cs; cs=ncs; ncs=t3;
    double *t4=hs; hs=nhs; nhs=t4;
    nb=cnt;
  }
  int bi=0; for(int k=1;k<nb;k++) if(cs[k]<cs[bi]) bi=k;
  printf("B=%d NOISE=%lld LAM=%g seed=%lld BEST %lld\n",B,NOISE,LAM,seed,cs[bi]);
  char tmp[512]; snprintf(tmp,sizeof(tmp),"%s.tmp",outf);
  FILE*f=fopen(tmp,"w"); for(int i=1;i<=N;i++) fputc(xs[(size_t)bi*(N+1)+i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  rename(tmp,outf);
  return 0;
}
