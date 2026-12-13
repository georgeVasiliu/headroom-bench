#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
#define SM 200
static int divs[N+1][30], ndiv[N+1];
static double f[2*SM+3][N+2];
static double hw=0.0;
static int L0=0;
static inline double FV(int s,int r){ if(s>SM) s=SM; if(s<-SM) s=-SM; return f[s+SM+1][r]+hw*(double)r*s*s; }
static int K;
static short *curS, *nxtS;
static long long *curC,*nxtC;
static double *curF,*nxtF;
static int *histPar, *histSg;
static double *candS;
static int *ord;
static double alpha, noise;
static unsigned long long rs;
static inline double urand(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (double)(rs>>11)*(1.0/9007199254740992.0); }
static double *keys;
static int cmpord(const void*a,const void*b){
  int x=*(const int*)a,y=*(const int*)b;
  if(keys[x]<keys[y]) return -1; if(keys[x]>keys[y]) return 1; return 0;
}
int main(int argc,char**argv){
  K = argc>1?atoi(argv[1]):2000;
  rs = (argc>2?strtoull(argv[2],0,10):1)*6364136223846793005ULL+1442695040888963407ULL;
  alpha = argc>3?atof(argv[3]):1.0;
  hw = argc>6?atof(argv[6]):0.0;
  L0 = argc>7?atoi(argv[7]):0;
  noise = argc>4?atof(argv[4]):0.0;
  const char*out = argc>5?argv[5]:"/work/beam.txt";
  for(int n=1;n<=N;n++){ ndiv[n]=0; for(int d=1;d<=n;d++) if(n%d==0) divs[n][ndiv[n]++]=d; }
  for(int s=-SM-1;s<=SM+1;s++) f[s+SM+1][0]=0;
  for(int r=1;r<=N;r++) for(int s=-SM;s<=SM;s++){
      double a=(double)(s+1)*(s+1)+FV(s+1,r-1);
      double b=(double)(s-1)*(s-1)+FV(s-1,r-1);
      f[s+SM+1][r]= a<b?a:b;
  }
  curS=malloc((size_t)K*(N+1)*sizeof(short)); nxtS=malloc((size_t)K*(N+1)*sizeof(short));
  curC=malloc((size_t)K*sizeof(long long)); curF=malloc((size_t)K*sizeof(double));
  nxtC=malloc((size_t)K*sizeof(long long)); nxtF=malloc((size_t)K*sizeof(double));
  histPar=malloc((size_t)N*K*sizeof(int)); histSg=malloc((size_t)N*K*sizeof(int));
  candS=malloc((size_t)K*2*sizeof(double)); keys=malloc((size_t)K*2*sizeof(double));
  ord=malloc((size_t)K*2*sizeof(int));
  int nb=1;
  memset(curS,0,(size_t)(N+1)*sizeof(short));
  curC[0]=0;
  double F0=0; for(int d=1;d<=N;d++) F0+=FV(0,N/d);
  curF[0]=F0;
  for(int n=1;n<=N;n++){
    int *dv=divs[n], nd=ndiv[n];
    int nc=0;
    for(int i=0;i<nb;i++){
      short *S=curS+(size_t)i*(N+1);
      for(int t=0;t<2;t++){
        int s=t?1:-1;
        long long dc=0; double df=0;
        for(int j=0;j<nd;j++){ int d=dv[j]; int v=S[d]+s; dc+=(long long)v*v;
          df += FV(v, N/d - n/d) - FV(S[d], N/d - (n-1)/d); }
        double sc=(double)(curC[i]+dc) + alpha*(curF[i]+df);
        if(L0&&n<=L0) sc += 1e9*urand();
        if(noise>0) sc += noise*urand();
        keys[nc]=sc; ord[nc]=nc; nc++;
      }
    }
    int take = nc<K?nc:K;
    qsort(ord,nc,sizeof(int),cmpord);
    for(int j=0;j<take;j++){
      int c=ord[j]; int i=c/2, s=(c%2)?1:-1;
      memcpy(nxtS+(size_t)j*(N+1), curS+(size_t)i*(N+1), (size_t)(N+1)*sizeof(short));
      short *S=nxtS+(size_t)j*(N+1);
      long long dc=0; double df=0;
      for(int t2=0;t2<nd;t2++){ int d=dv[t2]; int v=S[d]+s; dc+=(long long)v*v;
        df += FV(v, N/d - n/d) - FV(S[d], N/d - (n-1)/d); S[d]=v; }
      nxtC[j]=curC[i]+dc;
      nxtF[j]=curF[i]+df;
      histPar[(size_t)(n-1)*K+j]=i; histSg[(size_t)(n-1)*K+j]=s;
    }
    short *ts=curS; curS=nxtS; nxtS=ts;
    long long *tc=curC; curC=nxtC; nxtC=tc;
    double *tf=curF; curF=nxtF; nxtF=tf;
    nb=take;
  }
  int bi=0; for(int i=1;i<nb;i++) if(curC[i]<curC[bi]) bi=i;
  signed char x[N+1];
  int idx=bi;
  for(int n=N;n>=1;n--){ x[n]=histSg[(size_t)(n-1)*K+idx]; idx=histPar[(size_t)(n-1)*K+idx]; }
  long long tot=0;
  for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=x[i]; tot+=(long long)t*t; } }
  printf("beam K=%d alpha=%.2f noise=%.1f hw=%.3f cost=%lld exact=%lld\n",K,alpha,noise,hw,curC[bi],tot);
  FILE*g=fopen(out,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',g);
  fputc('\n',g); fclose(g);
  return 0;
}
