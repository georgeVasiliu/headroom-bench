#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 650
#define TR 660

static int n;
static int kd[N+1];
static int divs[N+1][80], ndiv[N+1];
static long long minf[2*TR+1][N+2];

typedef struct { double s; int i; } Pair;
static int cmpPair(const void*a,const void*b){ double x=((const Pair*)a)->s,y=((const Pair*)b)->s; return x<y?-1:(x>y?1:0); }

static inline long long MF(int tt,int r){
  if(tt<-TR) tt=-TR; if(tt>TR) tt=TR;
  return minf[tt+TR][r];
}

int main(int argc,char**argv){
  n=atoi(argv[1]); int W=atoi(argv[2]);
  // minf
  for(int tt=-TR;tt<=TR;tt++) minf[tt+TR][0]=0;
  for(int r=1;r<=n;r++) for(int tt=-TR;tt<=TR;tt++){
    long long a=(long long)(tt+1)*(tt+1)+((tt+1<=TR)?minf[tt+1+TR][r-1]:minf[2*TR][r-1]);
    long long b=(long long)(tt-1)*(tt-1)+((tt-1>=-TR)?minf[tt-1+TR][r-1]:minf[0][r-1]);
    minf[tt+TR][r]=a<b?a:b;
  }
  for(int d=1;d<=n;d++){ kd[d]=n/d; ndiv[d]=0; }
  for(int d=1;d<=n;d++) for(int p=d;p<=n;p+=d) divs[p][ndiv[p]++]=d;

  int stride=n+1;
  int *A=malloc(sizeof(int)*(size_t)W*stride);   // current gen
  int *B=malloc(sizeof(int)*(size_t)(2*W)*stride); // children
  long long *EA=malloc(sizeof(long long)*W), *EB=malloc(sizeof(long long)*(size_t)2*W);
  long long *BA=malloc(sizeof(long long)*W), *BB=malloc(sizeof(long long)*(size_t)2*W);
  int *histPar=malloc(sizeof(int)*(size_t)(n+1)*W);
  signed char *histSig=malloc(sizeof(signed char)*(size_t)(n+1)*W);
  int *idx=malloc(sizeof(int)*(size_t)2*W);
  double *score=malloc(sizeof(double)*(size_t)2*W);

  int nc=1;
  memset(A,0,sizeof(int)*stride);
  EA[0]=0;
  long long lb=0; for(int d=1;d<=n;d++) lb+=MF(0,kd[d]);
  BA[0]=lb;
  fprintf(stderr,"LB=%lld\n",lb);

  for(int p=1;p<=n;p++){
    int *dv=divs[p]; int nd=ndiv[p];
    int nch=0;
    for(int i=0;i<nc;i++){
      int *ts=A+(size_t)i*stride;
      long long base=EA[i], bb=BA[i];
      for(int s=1;s>=-1;s-=2){
        long long dE=0, dB=0;
        for(int j=0;j<nd;j++){
          int d=dv[j]; int old=ts[d]; int nv=old+s;
          dE+=(long long)nv*nv;
          int r=kd[d]-p/d;
          dB+=MF(nv,r)-MF(old,r+1);
        }
        int *tc=B+(size_t)nch*stride;
        memcpy(tc,ts,sizeof(int)*stride);
        for(int j=0;j<nd;j++){ int d=dv[j]; tc[d]+=s; }
        EB[nch]=base+dE; BB[nch]=bb+dB;
        score[nch]=(double)(base+dE+bb+dB);
        idx[nch]=nch;
        nch++;
      }
    }
    // select W best by score (partial selection: simple threshold via qsort of indices is ok for moderate nch)
    // use counting: sort idx by score using qsort
    // to keep it fast, use a simple partial selection sort if nch small else qsort
    // qsort comparator with global score array
    {
      static Pair *pr=0; static size_t cap=0;
      if(cap<(size_t)nch){ cap=nch; pr=realloc(pr,sizeof(Pair)*cap); }
      for(int i=0;i<nch;i++){ pr[i].s=score[i]; pr[i].i=i; }
      qsort(pr,nch,sizeof(Pair),cmpPair);
      int keep= nch<W?nch:W;
      for(int i=0;i<keep;i++){
        int ci=pr[i].i;
        memcpy(A+(size_t)i*stride,B+(size_t)ci*stride,sizeof(int)*stride);
        EA[i]=EB[ci]; BA[i]=BB[ci];
        histPar[(size_t)(p)*W+i]=(ci>>1);  // parent state index in previous gen
        histSig[(size_t)(p)*W+i]=(ci&1)?-1:1;
      }
      nc=keep;
    }
    if((p%50)==0) fprintf(stderr,"p=%d nc=%d bestscore=%.0f E0=%lld\n",p,nc,score[0],EA[0]+BA[0]);
  }
  // pick best final state
  int bi=0; long long bE=EA[0];
  for(int i=1;i<nc;i++) if(EA[i]<bE){ bE=EA[i]; bi=i; }
  // reconstruct
  char *seq=malloc(n+1);
  int cur=bi;
  for(int p=n;p>=1;p--){ seq[p-1]=histSig[(size_t)p*W+cur]>0?'+':'-'; cur=histPar[(size_t)p*W+cur]; }
  printf("E=%lld\n",bE);
  FILE *f=fopen("/work/beam.txt","w");
  for(int i=0;i<n;i++) fputc(seq[i],f);
  fputc('\n',f); fclose(f);
  return 0;
}
