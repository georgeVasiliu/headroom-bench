#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define NN (3*N)
#define HALF 89
static int ap[NN];
static int rp[NN];
static int C[N];
static long long E;
static int best[N];
static long long bestE;
static const char *outp;

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned)n); }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void setbit(int i,int v){ ap[N+i]=v; rp[N-i]=v; }
static void compute_all(void){
  int i,k; long long e=0;
  for(k=1;k<N;k++){
    int c=0;
    for(i=0;i+k<N;i++) c += ap[N+i]*ap[N+i+k];
    C[k]=c; e += (long long)c*c;
  }
  E=e;
}
static inline int eval_pair(int i,int j){
  const int *p = ap + N + i, *q = rp + N - i;
  const int *r = ap + N + j, *t = rp + N - j;
  int si = -2*p[0], sj = -2*r[0];
  int acc=0; int k;
  for(k=1;k<N;k++){ int d = si*(p[k]+q[k]) + sj*(r[k]+t[k]); acc += d*(2*C[k]+d); }
  return acc;
}
static inline void apply_pair(int i,int j){
  int *p = ap + N + i, *q = rp + N - i;
  int *r = ap + N + j, *t = rp + N - j;
  int si = -2*p[0], sj = -2*r[0];
  int acc=0; int k;
  for(k=1;k<N;k++){ int d = si*(p[k]+q[k]) + sj*(r[k]+t[k]); acc += d*(2*C[k]+d); C[k]+=d; }
  p[0]=-p[0]; q[0]=-q[0]; r[0]=-r[0]; t[0]=-t[0];
  E += acc;
}
static void savebest(void){
  FILE*f=fopen(outp,"w"); int i;
  for(i=0;i<N;i++) fputc(best[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void buildskew(int *h){
  memset(ap,0,sizeof(ap)); memset(rp,0,sizeof(rp));
  int i; for(i=0;i<HALF;i++){ setbit(i,h[i]); setbit(N-1-i, (i&1)? -h[i] : h[i]); }
}
static long long descend(void){
  for(;;){
    int bi=-1; int bd=0; int i;
    for(i=0;i<HALF;i++){ int d=eval_pair(i,N-1-i); if(d<bd){ bd=d; bi=i; } }
    if(bi<0) return E;
    apply_pair(bi,N-1-bi);
  }
}

int main(int argc,char**argv){
  long long seed = argc>1?atoll(argv[1]):1;
  double T0 = argc>2?atof(argv[2]):100.0;
  double T1 = argc>3?atof(argv[3]):0.5;
  long long steps = argc>4?atoll(argv[4]):10000000;
  int runs = argc>5?atoi(argv[5]):1000000;
  int pert = argc>6?atoi(argv[6]):0;
  outp = argc>7?argv[7]:"skew_best.txt";
  double tlimit = argc>8?atof(argv[8]):1e18;
  clock_t t0=clock();
  rs = (unsigned long long)seed*6364136223846793005ULL + 1442695040888963407ULL;
  { int i; for(i=0;i<50;i++) rnd(); }
  bestE = (1LL<<62);
  int h[HALF], besth[HALF];
  int run=0;
  while(run<runs){
    if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) break;
    if(pert>0 && bestE<(1LL<<62)){
      memcpy(h,besth,sizeof(h));
      int q; for(q=0;q<pert;q++){ int j=rndn(HALF); h[j]=-h[j]; }
    } else {
      int i; for(i=0;i<HALF;i++) h[i]=(rnd()&1)?1:-1;
    }
    run++;
    buildskew(h); compute_all();
    double T=T0, cool=pow(T1/T0, 1.0/(double)steps);
    long long it;
    for(it=0;it<steps;it++){
      int i = rndn(HALF);
      int dE = eval_pair(i,N-1-i);
      if(dE<=0 || rndd() < exp(-(double)dE/T)){ apply_pair(i,N-1-i); h[i]=-h[i]; }
      T*=cool;
      if(E<bestE){
        bestE=E; memcpy(best,ap+N,N*sizeof(int)); savebest();
        memcpy(besth,h,sizeof(h));
        fprintf(stderr,"E=%lld F=%.4f it=%lld run=%d\n",E,(double)N*N/(2.0*E),it,run);
      }
      if((it&0xFFFF)==0 && ((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) break;
    }
    if(pert>0){
      long long e2=descend();
      if(e2<bestE){ bestE=e2; memcpy(best,ap+N,N*sizeof(int)); savebest();
        int i; for(i=0;i<HALF;i++) besth[i]=ap[N+i];
        fprintf(stderr,"D E=%lld F=%.4f run=%d\n",e2,(double)N*N/(2.0*e2),run); }
    }
  }
  fprintf(stderr,"BEST E=%lld F=%.4f\n",bestE,(double)N*N/(2.0*bestE));
  savebest();
  return 0;
}
