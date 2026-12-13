#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int divs[N+1][30], ndiv[N+1], Ld[N+1];
static int K,W;
static short *curS,*nxtS; static long long *curC,*nxtC; static double *curG,*nxtG;
static int *histPar,*histSg; static double *keys; static int *ord;
static signed char inc[N+1], bestx[N+1];
static long long bestE;
static double noise=0.0;
static unsigned long long rs;
static inline double urand(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (double)(rs>>11)*(1.0/9007199254740992.0); }
static int cmpord(const void*a,const void*b){ int x=*(const int*)a,y=*(const int*)b;
  if(keys[x]<keys[y]) return -1; if(keys[x]>keys[y]) return 1; return 0; }
static long long evalE(const signed char*x){ long long tot=0;
  for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=x[i]; tot+=(long long)t*t; } } return tot; }
static double rq[N+1],aq[N+1],bq[N+1];
static inline double efun(int d,int S){ return rq[d]*(double)S*S+2.0*S*aq[d]+bq[d]; }
int main(int argc,char**argv){
  K=argc>1?atoi(argv[1]):300;
  W=argc>2?atoi(argv[2]):40;
  rs=(argc>3?strtoull(argv[3],0,10):1)*6364136223846793005ULL+1442695040888963407ULL;
  const char*out=argc>4?argv[4]:"/work/b3.txt";
  const char*in=argc>5?argv[5]:NULL;
  double tlimit=argc>6?atof(argv[6]):10.0;
  noise=argc>7?atof(argv[7]):0.0;
  for(int n=1;n<=N;n++){ ndiv[n]=0; for(int d=1;d<=n;d++) if(n%d==0) divs[n][ndiv[n]++]=d; }
  for(int d=1;d<=N;d++) Ld[d]=N/d;
  curS=malloc((size_t)K*(N+1)*sizeof(short)); nxtS=malloc((size_t)K*(N+1)*sizeof(short));
  curC=malloc((size_t)K*sizeof(long long)); nxtC=malloc((size_t)K*sizeof(long long));
  curG=malloc((size_t)K*sizeof(double)); nxtG=malloc((size_t)K*sizeof(double));
  histPar=malloc((size_t)(W+2)*K*sizeof(int)); histSg=malloc((size_t)(W+2)*K*sizeof(int));
  keys=malloc((size_t)K*2*sizeof(double)); ord=malloc((size_t)K*2*sizeof(int));
  int ok=0;
  if(in){ FILE*f=fopen(in,"r"); if(f){ int n=0,c; while((c=fgetc(f))!=EOF){ if(c=='+'||c=='-'){ if(n<N) inc[++n]=(c=='+')?1:-1; } } fclose(f); ok=(n==N);} }
  if(!ok){ for(int i=1;i<=N;i++) inc[i]=(i%2)?1:-1; }
  bestE=evalE(inc); memcpy(bestx,inc,sizeof inc);
  fprintf(stderr,"start %lld\n",bestE);
  clock_t t0=clock();
  long long wins=0,tries=0;
  while(1){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    int a = 1 + (int)(urand()*(double)(N-W+1)); if(a>N-W+1) a=N-W+1;
    int b = a+W-1;
    /* prefix sums from incumbent over multiples < a */
    static short Sp[N+1];
    for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<a;i+=d) t+=inc[i]; Sp[d]=t; }
    /* suffix tables after b */
    for(int d=1;d<=N;d++){
      int r=0; double A=0,B=0; int t=0; int cnt=0;
      for(int i=((b)/d+1)*d;i<=N;i+=d){ t+=inc[i]; cnt++; A+=t; B+=(double)t*t; }
      rq[d]=cnt; aq[d]=A; bq[d]=B;
    }
    int nb=1;
    memcpy(curS,Sp,(N+1)*sizeof(short));
    curC[0]=0;
    double G0=0; for(int d=1;d<=N;d++) G0+=efun(d,Sp[d]);
    curG[0]=G0;
    int nn=0;
    for(int n=a;n<=b;n++){
      int *dv=divs[n], nd=ndiv[n];
      int nc=0;
      for(int i=0;i<nb;i++){
        short *S=curS+(size_t)i*(N+1);
        for(int t=0;t<2;t++){
          int s=t?1:-1;
          long long dc=0; double dg=0;
          for(int j=0;j<nd;j++){ int d=dv[j]; int v=S[d]+s; dc+=(long long)v*v; dg+=efun(d,v)-efun(d,S[d]); }
          double sc=(double)(curC[i]+dc)+(curG[i]+dg);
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
        for(int t2=0;t2<nd;t2++){ int d=dv[t2]; int v=S[d]+s; dc+=(long long)v*v; dg+=efun(d,v)-efun(d,S[d]); S[d]=v; }
        nxtC[j]=curC[i]+dc; nxtG[j]=curG[i]+dg;
        histPar[(size_t)nn*K+j]=i; histSg[(size_t)nn*K+j]=s;
      }
      short*ts=curS;curS=nxtS;nxtS=ts;
      long long*tc=curC;curC=nxtC;nxtC=tc;
      double*tg=curG;curG=nxtG;nxtG=tg;
      nb=take; nn++;
    }
    /* pick best final state by curC + curG (curG is exact suffix cost) */
    int bi=0; double bv=(double)curC[0]+curG[0];
    for(int i=1;i<nb;i++){ double v=(double)curC[i]+curG[i]; if(v<bv){bv=v;bi=i;} }
    signed char nx[N+1]; memcpy(nx,inc,sizeof inc);
    int idx=bi;
    for(int n=b;n>=a;n--){ nx[n]=histSg[(size_t)(n-a)*K+idx]; idx=histPar[(size_t)(n-a)*K+idx]; }
    long long e=evalE(nx);
    tries++;
    if(e<bestE){ bestE=e; memcpy(inc,nx,sizeof nx); memcpy(bestx,nx,sizeof nx); wins++;
      FILE*g=fopen(out,"w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',g); fputc('\n',g); fclose(g);
      fprintf(stderr,"new best %lld (win=%lld tries=%lld t=%.1f)\n",bestE,wins,tries,(double)(clock()-t0)/CLOCKS_PER_SEC);
    }
  }
  FILE*g=fopen(out,"w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',g); fputc('\n',g); fclose(g);
  printf("W=%d K=%d best=%lld wins=%lld tries=%lld\n",W,K,bestE,wins,tries);
  return 0;
}
