#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include <stdint.h>
#include <math.h>

#define N 178
#define NK (N-1)
#define PAD 16

static int C[NK];
static int8_t fwd[2*N+PAD];
static int8_t rev[2*N+PAD];
static int E;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd()%(unsigned long long)m); }

static int8_t gbestA[N];
static int gbestE=INT_MAX;
static const char *outfile;
static double tlimit, tstart;
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static void saveBest(void){
  FILE *f=fopen(outfile,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(gbestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void recompute(void){
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=(int)fwd[i]*fwd[i+k]; C[k-1]=s; }
  E=0; for(int k=0;k<NK;k++) E+=C[k]*C[k];
}
static void setseq(const int8_t*a){
  memset(fwd,0,sizeof fwd); memset(rev,0,sizeof rev);
  for(int i=0;i<N;i++){ fwd[i]=a[i]; rev[N-1-i]=a[i]; }
  recompute();
}
static inline void flip(int j){
  int aj=fwd[j];
  const int8_t *p=fwd+j, *q=rev+(N-1-j);
  for(int k=1;k<N;k++){ int s=(int)p[k]+(int)q[k];
    if(s){ int d=-2*aj*s; int c=C[k-1]+d; E+=c*c-C[k-1]*C[k-1]; C[k-1]=c; } }
  fwd[j]=-aj; rev[N-1-j]=-aj;
}
static int dval[N];
static void scanall(void){
  for(int j=0;j<N;j++){
    const int8_t *p=fwd+j, *q=rev+(N-1-j);
    int T=0,Q=0;
    for(int k=1;k<N;k++){ int s=(int)p[k]+(int)q[k]; T+=C[k-1]*s; Q+=s*s; }
    dval[j]=-4*(int)fwd[j]*T+4*Q;
  }
}
static inline void track(void){
  if(E<gbestE){ gbestE=E; memcpy(gbestA,fwd,N); saveBest(); }
}

/* sort indices of dval ascending (simple: use qsort on pairs) */
static int ord[N];
static int cmpord(const void*a,const void*b){ int x=*(const int*)a,y=*(const int*)b; return dval[x]-dval[y]; }

int main(int argc,char**argv){
  tlimit=argc>1?atof(argv[1]):10.0;
  double tau=argc>2?atof(argv[2]):1.4;
  outfile=argc>3?argv[3]:"eo.txt";
  unsigned long long seed=argc>4?strtoull(argv[4],0,10):1ULL;
  int mode=argc>5?atoi(argv[5]):0;   /* 0: EO pure, 1: EO + accept-if-better restart */
  int8_t seedseq[N];
  int haveseed=argc>6?atoi(argv[6]):0;
  const char*seedfile=argc>7?argv[7]:"leg.txt";
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=1;
  for(int i=0;i<100;i++) rnd();
  tstart=now();
  /* power law cdf */
  double cdf[N+1]; double z=0;
  for(int k=1;k<=N;k++){ z+=pow((double)k,-tau); cdf[k]=z; }
  for(int k=1;k<=N;k++) cdf[k]/=z;
  if(haveseed){
    FILE*f=fopen(seedfile,"r"); int c,i=0;
    while((c=fgetc(f))!=EOF && i<N){ if(c=='+') seedseq[i++]=1; else if(c=='-') seedseq[i++]=-1; }
    fclose(f);
    if(i<N){ haveseed=0; }
  }
  for(int i=0;i<N;i++) if(!haveseed) seedseq[i]=(rnd()&1)?1:-1;
  setseq(seedseq); track();
  long steps=0;
  int8_t saved[N];
  memcpy(saved,fwd,N);
  int savedE=E;
  while(now()-tstart<tlimit){
    steps++;
    scanall();
    track();
    for(int i=0;i<N;i++) ord[i]=i;
    qsort(ord,N,sizeof(int),cmpord);
    /* sample rank k */
    double u=(rnd()>>11)*(1.0/9007199254740992.0);
    int lo=1,hi=N;
    while(lo<hi){ int mid=(lo+hi)/2; if(cdf[mid]<u) lo=mid+1; else hi=mid; }
    flip(ord[lo-1]);
    track();
    if(mode==1){
      /* occasionally restart from best */
      if((steps&8191)==0){ memcpy(seedseq,gbestA,N); setseq(seedseq); }
    }
  }
  printf("bestE=%d score=%ld steps=%ld time=%.1f\n",gbestE,15842000000L/gbestE,steps,now()-tstart);
  saveBest();
  return 0;
}
