#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int Q[N][N];
static signed char xs[N];
static long long g[N];
static long long E;
static int Qdiag[N];

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(void){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}

static int gcdi(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}

static void buildQ(void){
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    int a=i+1,b=j+1;int gg=gcdi(a,b);int L=a>b?a:b;int s=0;
    for(int d=1;d<=gg;d++) if(gg%d==0){ s += N/d - L/d + 1; }
    Q[i][j]=s;
  }
  for(int i=0;i<N;i++) Qdiag[i]=Q[i][i];
}

static void setx(const signed char *src){
  for(int i=0;i<N;i++) xs[i]=src[i];
  for(int i=0;i<N;i++){ long long s=0; const int *row=Q[i]; for(int j=0;j<N;j++) s+=(long long)row[j]*xs[j]; g[i]=s; }
  long long e=0; for(int i=0;i<N;i++) e+=(long long)xs[i]*g[i]; E=e;
}

static inline long long delta1(int i){
  return -4LL*xs[i]*(g[i]-(long long)Qdiag[i]*xs[i]);
}
static inline void doflip(int i){
  int xi=xs[i];
  E += -4LL*xi*(g[i]-(long long)Qdiag[i]*xi);
  for(int j=0;j<N;j++) g[j] -= 2*(long long)Q[j][i]*xi;
  xs[i]=-xi;
}
static inline long long delta2(int i,int j){
  long long d1=-4LL*xs[i]*(g[i]-(long long)Qdiag[i]*xs[i]);
  long long gj = g[j] - 2LL*Q[j][i]*xs[i];
  long long d2=-4LL*xs[j]*(gj-(long long)Qdiag[j]*xs[j]);
  return d1+d2;
}

/* direct energy (slow but exact) for verification */
static long long directE(void){
  long long e=0;
  for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){t+=xs[i-1]; e+=t*t;} }
  return e;
}

static signed char bestx[N];
static long long bestE=0;

static void savebest(const char *path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fputc(xs[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  buildQ();
  const char *out = argc>1?argv[1]:"best.txt";
  double timebudget = argc>2?atof(argv[2]):10.0;
  double T0 = argc>3?atof(argv[3]):30.0;
  double T1 = argc>4?atof(argv[4]):0.4;
  int sweeps = argc>5?atoi(argv[5]):4000;
  int verbose = argc>6?atoi(argv[6]):1;
  bestE = 1LL<<60;
  /* seed: if file "seed.txt" exists use it */
  signed char cur[N];
  FILE*sf=fopen("seed.txt","r");
  int haveSeed=0;
  if(sf){ int c,k=0; while((c=fgetc(sf))!=EOF && k<N){ if(c=='+'){cur[k++]=1;} else if(c=='-'){cur[k++]=-1;} } fclose(sf); if(k==N) haveSeed=1; }
  int run=0;
  double tstart = (double)clock()/CLOCKS_PER_SEC;
  double alpha = pow(T1/T0, 1.0/(double)sweeps);
  while(1){
    double tnow=(double)clock()/CLOCKS_PER_SEC;
    if(tnow-tstart>timebudget) break;
    if(run==0){
      if(haveSeed) setx(cur);
      else { for(int i=0;i<N;i++) cur[i] = (rnd()&1)?1:-1; setx(cur); }
    } else {
      memcpy(cur,bestx,N);
      int k = 5 + (int)(rnd()% 60);
      for(int z=0;z<k;z++){ int i=(int)(rnd()%N); cur[i]=-cur[i]; }
      setx(cur);
    }
    double T=T0;
    long long runbest=E;
    if(E<bestE){ bestE=E; memcpy(bestx,xs,N); savebest(out); }
    for(int sw=0; sw<sweeps; sw++){
      for(int k=0;k<N;k++){
        int i=(int)(rnd()%(unsigned)N);
        long long d=delta1(i);
        if(d<=0 || rndd()<exp(-(double)d/T)) doflip(i);
      }
      if(E<runbest) runbest=E;
      if(E<bestE){ bestE=E; memcpy(bestx,xs,N); savebest(out); }
      T*=alpha;
      if(T<T1) T=T1;
    }
    if(verbose) fprintf(stderr,"run %d best %lld (runbest %lld) t=%.2f\n",run,bestE,runbest,(double)clock()/CLOCKS_PER_SEC-tstart);
    run++;
  }
  setx(bestx);
  fprintf(stderr,"FINAL bestE=%lld directE=%lld\n",bestE,directE());
  return 0;
}
