#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 650
#define TR 660

static int n, D;           /* D = n/2 ; d>D contribute exactly 1 each */
static int kd[N+1];
static int divs[N+1][80], ndiv[N+1];
static long long minf[2*TR+1][N+2];

typedef struct { double s; int i; } Pair;
static Pair *pr;
static void qsel(int lo,int hi,int k){
  while(hi>lo){
    double piv=pr[(lo+hi)>>1].s;
    int i=lo,j=hi;
    while(i<=j){ while(pr[i].s<piv)i++; while(pr[j].s>piv)j--; if(i<=j){ Pair t=pr[i];pr[i]=pr[j];pr[j]=t;i++;j--; } }
    if(k<=j) hi=j; else if(k>=i) lo=i; else return;
  }
}
static inline long long MF(int tt,int r){
  if(tt<-TR) tt=-TR; if(tt>TR) tt=TR;
  return minf[tt+TR][r];
}

int main(int argc,char**argv){
  n=atoi(argv[1]); int W=atoi(argv[2]);
  int NTOP=argc>3?atoi(argv[3]):10;
  D=n/2;
  int CONST=n-D;
  for(int tt=-TR;tt<=TR;tt++) minf[tt+TR][0]=0;
  for(int r=1;r<=n;r++) for(int tt=-TR;tt<=TR;tt++){
    long long a=(long long)(tt+1)*(tt+1)+((tt+1<=TR)?minf[tt+1+TR][r-1]:minf[2*TR][r-1]);
    long long b=(long long)(tt-1)*(tt-1)+((tt-1>=-TR)?minf[tt-1+TR][r-1]:minf[0][r-1]);
    minf[tt+TR][r]=a<b?a:b;
  }
  for(int d=1;d<=n;d++){ kd[d]=n/d; ndiv[d]=0; }
  for(int d=1;d<=n;d++) for(int p=d;p<=n;p+=d) divs[p][ndiv[p]++]=d;

  int stride=D+1;
  int16_t *A=malloc(sizeof(int16_t)*(size_t)W*stride);
  int16_t *B=malloc(sizeof(int16_t)*(size_t)(2*W)*stride);
  long long *EA=malloc(sizeof(long long)*W), *EB=malloc(sizeof(long long)*(size_t)2*W);
  long long *BA=malloc(sizeof(long long)*W), *BB=malloc(sizeof(long long)*(size_t)2*W);
  int *histPar=malloc(sizeof(int)*(size_t)(n+1)*W);
  signed char *histSig=malloc(sizeof(signed char)*(size_t)(n+1)*W);
  pr=malloc(sizeof(Pair)*(size_t)2*W);
  if(!A||!B||!EA||!EB||!BA||!BB||!histPar||!histSig||!pr){ fprintf(stderr,"oom\n"); return 1; }

  int nc=1;
  memset(A,0,sizeof(int16_t)*stride);
  EA[0]=0;
  long long lb=CONST; for(int d=1;d<=D;d++) lb+=MF(0,kd[d]);
  BA[0]=lb;
  fprintf(stderr,"LB=%lld W=%d stride=%d\n",lb,W,stride);
  clock_t t0=clock();

  for(int p=1;p<=n;p++){
    int *dv=divs[p]; int nd=ndiv[p];
    /* only divisors <= D participate in state */
    int nds=0; int dvs[80];
    for(int j=0;j<nd;j++) if(dv[j]<=D) dvs[nds++]=dv[j];
    int nch=0;
    for(int i=0;i<nc;i++){
      int16_t *ts=A+(size_t)i*stride;
      long long base=EA[i], bb=BA[i];
      for(int s=1;s>=-1;s-=2){
        long long dE=0, dB=0;
        for(int j=0;j<nds;j++){
          int d=dvs[j]; int old=ts[d]; int nv=old+s;
          dE+=(long long)nv*nv;
          int r=kd[d]-p/d;
          dB+=MF(nv,r)-MF(old,r+1);
        }
        int16_t *tc=B+(size_t)nch*stride;
        memcpy(tc,ts,sizeof(int16_t)*stride);
        for(int j=0;j<nds;j++) tc[dvs[j]]+=s;
        EB[nch]=base+dE; BB[nch]=bb+dB;
        pr[nch].s=(double)(base+dE+bb+dB); pr[nch].i=nch;
        nch++;
      }
    }
    int keep= nch<W?nch:W;
    qsel(0,nch-1,keep-1);
    for(int i=0;i<keep;i++){
      int ci=pr[i].i;
      memcpy(A+(size_t)i*stride,B+(size_t)ci*stride,sizeof(int16_t)*stride);
      EA[i]=EB[ci]; BA[i]=BB[ci];
      histPar[(size_t)p*W+i]=(ci>>1);
      histSig[(size_t)p*W+i]=(ci&1)?-1:1;
    }
    nc=keep;
    if((p%100)==0) fprintf(stderr,"p=%d nc=%d best=%.0f E=%.0f t=%.1f\n",p,nc,pr[0].s,(double)EA[0],(double)(clock()-t0)/CLOCKS_PER_SEC);
  }
  for(int i=0;i<nc;i++){ pr[i].s=(double)EA[i]; pr[i].i=i; }
  int ntop=nc<NTOP?nc:NTOP;
  qsel(0,nc-1,ntop-1);
  FILE *out=fopen("/work/beam_list.txt","w");
  for(int t=0;t<ntop;t++){
    int bi=pr[t].i;
    char seq[N+2]; int cur=bi;
    for(int p=n;p>=1;p--){ seq[p-1]=histSig[(size_t)p*W+cur]>0?'+':'-'; cur=histPar[(size_t)p*W+cur]; }
    seq[n]=0;
    fprintf(out,"%lld %s\n",EA[bi]+CONST,seq);
    if(t==0){ FILE *f=fopen("/work/beam.txt","w"); fputs(seq,f); fputc('\n',f); fclose(f); }
  }
  fclose(out);
  printf("BEST E=%lld t=%.1f\n",EA[pr[0].i]+CONST,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
