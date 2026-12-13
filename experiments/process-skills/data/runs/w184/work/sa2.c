#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define NN (3*N)
static int ap[NN];
static int C[N];
static long long E;
static int best[N];
static long long bestE;
static const char *outp;

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned)n); }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void compute_all(void){
  int i,k; long long e=0;
  for(k=1;k<N;k++){
    int c=0;
    for(i=0;i+k<N;i++) c += ap[N+i]*ap[N+i+k];
    C[k]=c; e += (long long)c*c;
  }
  E=e;
}
static inline void apply_flip(int i){
  int *p = ap + N + i;
  int s = -2*p[0]; int k; long long dE=0;
  for(k=1;k<N;k++){
    int d = s*(p[k]+p[-k]);
    if(d){ dE += (long long)d*(2*C[k]+d); C[k]+=d; }
  }
  p[0] = -p[0];
  E += dE;
}
static inline long long eval_dE(int i){
  const int *p = ap + N + i;
  int s = -2*p[0];
  long long dE=0; int k;
  for(k=1;k<N;k++){
    int d = s*(p[k]+p[-k]);
    if(d) dE += (long long)d*(2*C[k]+d);
  }
  return dE;
}
static void save(void){
  FILE*f=fopen(outp,"w"); int i;
  for(i=0;i<N;i++) fputc(ap[N+i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void savebest(void){
  FILE*f=fopen(outp,"w"); int i;
  for(i=0;i<N;i++) fputc(best[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
/* steepest descent to local optimum */
static long long descend(void){
  for(;;){
    int bi=-1; long long bd=0; int i;
    for(i=0;i<N;i++){ long long d=eval_dE(i); if(d<bd){ bd=d; bi=i; } }
    if(bi<0) return E;
    apply_flip(bi);
  }
}

int main(int argc,char**argv){
  long long seed = argc>1?atoll(argv[1]):1;
  double T0 = argc>2?atof(argv[2]):100.0;
  double T1 = argc>3?atof(argv[3]):0.5;
  long long steps = argc>4?atoll(argv[4]):10000000;
  int runs = argc>5?atoi(argv[5]):1000000;
  int pert = argc>6?atoi(argv[6]):0;
  outp = argc>7?argv[7]:"sa_best.txt";
  const char *sf = argc>9?argv[9]:NULL; char startfile[N+2]; if(sf){FILE*g=fopen(sf,"r"); if(g){fscanf(g,"%179s",startfile); fclose(g);} else sf=NULL;}
  double tlimit = argc>8?atof(argv[8]):1e18;
  clock_t t0=clock();
  rs = (unsigned long long)seed*6364136223846793005ULL + 1442695040888963407ULL;
  { int i; for(i=0;i<50;i++) rnd(); }
  bestE = (1LL<<62);
  int run=0;
  while(run<runs){
    if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) break;
    if(startfile){ int i; memset(ap,0,sizeof(ap)); for(i=0;i<N;i++) ap[N+i]= startfile[i]=='+'?1:-1; }
    else if(run==0 || pert==0 || bestE==(1LL<<62)){
      memset(ap,0,sizeof(ap));
      int i; for(i=0;i<N;i++) ap[N+i] = (rnd()&1)?1:-1;
    } else {
      memset(ap,0,sizeof(ap));
      memcpy(ap+N,best,N*sizeof(int));
      int q; for(q=0;q<pert;q++){ int i=rndn(N); ap[N+i]=-ap[N+i]; }
    }
    run++;
    compute_all();
    double T=T0, cool=pow(T1/T0, 1.0/(double)steps);
    long long it;
    long long locbest=E;
    for(it=0;it<steps;it++){
      int i = rndn(N);
      long long dE = eval_dE(i);
      if(dE<=0 || rndd() < exp(-(double)dE/T)) apply_flip(i);
      T*=cool;
      if(E<locbest){ locbest=E; }
      if(E<bestE){
        bestE=E; memcpy(best,ap+N,N*sizeof(int)); savebest();
        fprintf(stderr,"E=%lld F=%.4f it=%lld run=%d\n",E,(double)N*N/(2.0*E),it,run);
      }
      if((it&0xFFFF)==0 && ((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) break;
    }
    /* end-of-run descent from current (cheap) */
    if(pert>0){
      long long e2=descend();
      if(e2<bestE){ bestE=e2; memcpy(best,ap+N,N*sizeof(int)); savebest();
        fprintf(stderr,"D E=%lld F=%.4f run=%d\n",e2,(double)N*N/(2.0*e2),run); }
    }
  }
  fprintf(stderr,"BEST E=%lld F=%.4f\n",bestE,(double)N*N/(2.0*bestE));
  savebest();
  return 0;
}
