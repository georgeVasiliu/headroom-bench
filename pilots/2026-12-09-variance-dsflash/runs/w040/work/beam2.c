#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int divs[N+1][30], ndiv[N+1];
static int Ld[N+1], offT[N+1];
static double *T1,*T2; static int *Rr;
static int K;
static short *curS,*nxtS; static long long *curC,*nxtC; static double *curG,*nxtG;
static int *histPar,*histSg;
static double *keys; static int *ord;
static signed char inc[N+1], bestx[N+1];
static long long bestE;
static double alpha=1.0, noise=0.0;
static unsigned long long rs;
static inline double urand(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (double)(rs>>11)*(1.0/9007199254740992.0); }
static int cmpord(const void*a,const void*b){ int x=*(const int*)a,y=*(const int*)b;
  if(keys[x]<keys[y]) return -1; if(keys[x]>keys[y]) return 1; return 0; }
static long long evalE(const signed char*x){ long long tot=0;
  for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=x[i]; tot+=(long long)t*t; } } return tot; }
#define IDX(d,j) (offT[d]+(j))
static void buildtables(void){
  for(int d=1;d<=N;d++){
    int L=Ld[d];
    static int Q[700];
    int t=0; Q[0]=0; for(int j=1;j<=L;j++){ t+=inc[d*j]; Q[j]=t; }
    for(int j=0;j<=L;j++){
      int r=L-j; double s1=0,s2=0;
      for(int i=j+1;i<=L;i++){ double v=Q[i]-Q[j]; s1+=v; s2+=v*v; }
      T1[IDX(d,j)]=s1; T2[IDX(d,j)]=s2; Rr[IDX(d,j)]=r;
    }
  }
}
static inline double est(int d,int j,int S){
  int k=IDX(d,j);
  return (double)Rr[k]*S*S + 2.0*S*T1[k] + T2[k];
}
int main(int argc,char**argv){
  K=argc>1?atoi(argv[1]):2000;
  rs=(argc>2?strtoull(argv[2],0,10):1)*6364136223846793005ULL+1442695040888963407ULL;
  const char*out=argc>3?argv[3]:"/work/b2.txt";
  const char*in=argc>4?argv[4]:NULL;
  int iters=argc>5?atoi(argv[5]):1;
  alpha=argc>6?atof(argv[6]):1.0;
  noise=argc>7?atof(argv[7]):0.0;
  double tlimit=argc>8?atof(argv[8]):1e9;
  for(int n=1;n<=N;n++){ ndiv[n]=0; for(int d=1;d<=n;d++) if(n%d==0) divs[n][ndiv[n]++]=d; }
  int tot=0; for(int d=1;d<=N;d++){ Ld[d]=N/d; offT[d]=tot; tot+=Ld[d]+1; }
  T1=malloc(tot*sizeof(double)); T2=malloc(tot*sizeof(double)); Rr=malloc(tot*sizeof(int));
  curS=malloc((size_t)K*(N+1)*sizeof(short)); nxtS=malloc((size_t)K*(N+1)*sizeof(short));
  curC=malloc((size_t)K*sizeof(long long)); nxtC=malloc((size_t)K*sizeof(long long));
  curG=malloc((size_t)K*sizeof(double)); nxtG=malloc((size_t)K*sizeof(double));
  histPar=malloc((size_t)N*K*sizeof(int)); histSg=malloc((size_t)N*K*sizeof(int));
  keys=malloc((size_t)K*2*sizeof(double)); ord=malloc((size_t)K*2*sizeof(int));
  /* load incumbent */
  int ok=0;
  if(in){ FILE*f=fopen(in,"r"); if(f){ int n=0,c; while((c=fgetc(f))!=EOF){ if(c=='+'||c=='-'){ if(n<N) inc[++n]=(c=='+')?1:-1; } } fclose(f); ok=(n==N);} }
  if(!ok){ for(int i=1;i<=N;i++) inc[i]=(i%2)?1:-1; }
  bestE=evalE(inc); memcpy(bestx,inc,sizeof inc);
  clock_t t0=clock();
  for(int it=0;it<iters;it++){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    buildtables();
    int nb=1;
    memset(curS,0,(size_t)(N+1)*sizeof(short));
    curC[0]=0;
    double G0=0; for(int d=1;d<=N;d++) G0+=est(d,0,0);
    curG[0]=G0;
    for(int n=1;n<=N;n++){
      int *dv=divs[n], nd=ndiv[n];
      int nc=0;
      for(int i=0;i<nb;i++){
        short *S=curS+(size_t)i*(N+1);
        for(int t=0;t<2;t++){
          int s=t?1:-1;
          long long dc=0; double dg=0;
          for(int j=0;j<nd;j++){ int d=dv[j]; int v=S[d]+s; dc+=(long long)v*v;
            dg += est(d,n/d,v)-est(d,(n-1)/d,S[d]); }
          double sc=(double)(curC[i]+dc)+alpha*(curG[i]+dg);
          if(noise>0) sc+=noise*urand();
          keys[nc]=sc; ord[nc]=nc; nc++;
        }
      }
      int take=nc<K?nc:K;
      qsort(ord,nc,sizeof(int),cmpord);
      for(int j=0;j<take;j++){
        int c=ord[j]; int i=c/2, s=(c%2)?1:-1;
        memcpy(nxtS+(size_t)j*(N+1),curS+(size_t)i*(N+1),(size_t)(N+1)*sizeof(short));
        short *S=nxtS+(size_t)j*(N+1);
        long long dc=0; double dg=0;
        for(int t2=0;t2<nd;t2++){ int d=dv[t2]; int v=S[d]+s; dc+=(long long)v*v;
          dg += est(d,n/d,v)-est(d,(n-1)/d,S[d]); S[d]=v; }
        nxtC[j]=curC[i]+dc; nxtG[j]=curG[i]+dg;
        histPar[(size_t)(n-1)*K+j]=i; histSg[(size_t)(n-1)*K+j]=s;
      }
      short*ts=curS;curS=nxtS;nxtS=ts;
      long long*tc=curC;curC=nxtC;nxtC=tc;
      double*tg=curG;curG=nxtG;nxtG=tg;
      nb=take;
    }
    int bi=0; for(int i=1;i<nb;i++) if(curC[i]<curC[bi]) bi=i;
    signed char x[N+1]; int idx=bi;
    for(int n=N;n>=1;n--){ x[n]=histSg[(size_t)(n-1)*K+idx]; idx=histPar[(size_t)(n-1)*K+idx]; }
    long long e=evalE(x);
    fprintf(stderr,"iter %d: beamcost=%lld exact=%lld best=%lld\n",it,curC[bi],e,bestE);
    if(e<bestE){ bestE=e; memcpy(bestx,x,sizeof x); memcpy(inc,x,sizeof x);
      FILE*g=fopen(out,"w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',g); fputc('\n',g); fclose(g); }
    else break;
  }
  FILE*g=fopen(out,"w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',g); fputc('\n',g); fclose(g);
  printf("K=%d best=%lld\n",K,bestE);
  return 0;
}
