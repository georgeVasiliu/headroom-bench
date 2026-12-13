#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>
#define N 178
#define POP 12
static int16_t a[N]; static int32_t C[N]; static int16_t A[3*N]; static int E;
static unsigned long long rs=12345;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>32); }
static void compute(void){ E=0; for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+= a[i]*a[i+k]; C[k]=c; E+=c*c;} for(int i=0;i<N;i++) A[i+N]=a[i]; }
static inline void doflip(int j){ int aj=a[j]; for(int k=1;k<N;k++){ int t=A[j+k+N]+A[j-k+N]; int d=-2*aj*t; E += d*(2*C[k]+d); C[k]+=d;} a[j]=-aj; A[j+N]=-aj; }
static inline int deltaE(int j){ int aj=a[j]; int dE=0; for(int k=1;k<N;k++){ int t=A[j+k+N]+A[j-k+N]; int d=-2*aj*t; dE += d*(2*C[k]+d);} return dE; }
static int gbest=INT_MAX; static int16_t gbesta[N]; static long long iters=0;
static clock_t t0; static double tlim;
static double elapsed(void){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }
static void savebest(void){ FILE*f=fopen("/work/solution.txt","w"); for(int i=0;i<N;i++) fputc(gbesta[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  FILE*g=fopen("/work/bestE.txt","w"); fprintf(g,"%d\n",gbest); fclose(g); }
static int tabu[N];
static int16_t lbest[N];
static int tabu_search(long long maxit,int tlo,int thi,long long stall){
  for(int i=0;i<N;i++) tabu[i]=0;
  int best=E; memcpy(lbest,a,sizeof(int16_t)*N);
  long long since=0; int iter=0;
  while(iter<maxit){
    iter++; iters++;
    int bj=-1,bd=INT_MAX;
    for(int j=0;j<N;j++){
      int dE=deltaE(j);
      if(tabu[j]>iter && !(E+dE<best)) continue;
      if(dE<bd){bd=dE;bj=j;} else if(dE==bd&&(rnd()&1)) bj=j;
    }
    doflip(bj);
    tabu[bj]=iter+tlo+(int)(rnd()%(unsigned)(thi-tlo+1));
    if(E<best){ best=E; memcpy(lbest,a,sizeof(int16_t)*N); since=0; } else since++;
    if(E<gbest){ gbest=E; memcpy(gbesta,a,sizeof(int16_t)*N); savebest(); }
    if(since>stall){
      memcpy(a,lbest,sizeof(int16_t)*N); compute();
      int kicks=1+(int)(rnd()%6u); for(int t=0;t<kicks;t++) doflip(rnd()%N);
      for(int i=0;i<N;i++) tabu[i]=0;
      best=E; memcpy(lbest,a,sizeof(int16_t)*N); since=0;
    }
    if((iter&255)==0 && elapsed()>tlim) break;
  }
  memcpy(a,lbest,sizeof(int16_t)*N); compute();
  return best;
}
typedef struct { int16_t s[N]; int E; } Ind;
static Ind pop[POP];
static int loadind(Ind*ind){ memcpy(a,ind->s,sizeof(int16_t)*N); compute(); return E; }
static void storeind(Ind*ind){ memcpy(ind->s,a,sizeof(int16_t)*N); ind->E=E; }
int main(int argc,char**argv){
  long long seed=atoll(argv[1]); tlim=atof(argv[2]);
  long long sub=atoll(argv[3]); int tlo=atoi(argv[4]),thi=atoi(argv[5]); long long stall=atoll(argv[6]);
  rs=seed*2862933555777941757ULL+3037000493ULL; if(!rs)rs=88172645463325252ULL; for(int i=0;i<100;i++)rnd();
  t0=clock();
  /* init population */
  for(int p=0;p<POP;p++){
    for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
    compute();
    tabu_search(sub*3,tlo,thi,stall);
    storeind(&pop[p]);
  }
  int worst=0; for(int p=1;p<POP;p++) if(pop[p].E>pop[worst].E) worst=p;
  fprintf(stderr,"init done best=%d t=%.1f\n",gbest,elapsed());
  long long gen=0;
  while(elapsed()<tlim){
    gen++;
    int p1=rnd()%POP,p2=rnd()%POP; if(p1==p2) p2=(p2+1)%POP;
    /* uniform crossover */
    static int16_t child[N];
    for(int i=0;i<N;i++) child[i] = (rnd()&1)? pop[p1].s[i] : pop[p2].s[i];
    /* mutation */
    if((rnd()%100)<50){ int nm=1+(int)(rnd()%4u); for(int t=0;t<nm;t++){ int j=rnd()%N; child[j]=-child[j]; } }
    memcpy(a,child,sizeof(int16_t)*N); compute();
    tabu_search(sub,tlo,thi,stall);
    /* replace worst if better */
    worst=0; for(int p=1;p<POP;p++) if(pop[p].E>pop[worst].E) worst=p;
    if(E<pop[worst].E){ storeind(&pop[worst]); }
    if((gen&15)==0) fprintf(stderr,"gen=%lld best=%d t=%.1f\n",gen,gbest,elapsed());
  }
  fprintf(stderr,"done gen=%lld iters=%lld best=%d F=%.3f\n",gen,iters,gbest,N*(double)N/(2.0*gbest));
  printf("BEST %d\n",gbest);
  return 0;
}
