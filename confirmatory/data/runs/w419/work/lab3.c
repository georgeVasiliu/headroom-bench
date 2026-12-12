#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>
#define N 178
static int16_t a[N]; static int32_t C[N]; static int16_t A[3*N]; static int E;
static unsigned long long rs=12345;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>32); }
static void compute(void){ E=0; for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+= a[i]*a[i+k]; C[k]=c; E+=c*c;} for(int i=0;i<N;i++) A[i+N]=a[i]; }
static inline void doflip(int j){ int aj=a[j]; for(int k=1;k<N;k++){ int t=A[j+k+N]+A[j-k+N]; int d=-2*aj*t; E += d*(2*C[k]+d); C[k]+=d;} a[j]=-aj; A[j+N]=-aj; }
static inline int deltaE(int j){ int aj=a[j]; int dE=0; for(int k=1;k<N;k++){ int t=A[j+k+N]+A[j-k+N]; int d=-2*aj*t; dE += d*(2*C[k]+d);} return dE; }
static int gbest=INT_MAX; static int16_t gbesta[N];
static void savebest(const char*path){ FILE*f=fopen(path,"w"); for(int i=0;i<N;i++) fputc(gbesta[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
/* move list: array of moves; each move is list of 1 or 2 indices */
static int nmov; static int mv1[N], mv2[N]; /* mv2=-1 for single */
static void buildmoves(int mode){
  nmov=0;
  if(mode==0){ for(int j=0;j<N;j++){ mv1[nmov]=j; mv2[nmov]=-1; nmov++; } }
  else if(mode==1){ /* near-skew: free 0..89, mirror a[177-j]=(-1)^{j+1}a[j] j=0..87 */
    for(int j=0;j<88;j++){ mv1[nmov]=j; mv2[nmov]=177-j; nmov++; }
    mv1[nmov]=88; mv2[nmov]=-1; nmov++;
    mv1[nmov]=89; mv2[nmov]=-1; nmov++;
  } else { /* mode 2: skew 177 embedded? not used */ }
}
static void applymove(int m){ doflip(mv1[m]); if(mv2[m]>=0) doflip(mv2[m]); }
static int moveDelta(int m){ int d=deltaE(mv1[m]); doflip(mv1[m]); if(mv2[m]>=0){ d+=deltaE(mv2[m]); doflip(mv2[m]); doflip(mv2[m]); } doflip(mv1[m]); return d; }
static void initstruct(int mode){
  if(mode==0){ for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1; }
  else { for(int j=0;j<90;j++) a[j]=(rnd()&1)?1:-1;
    for(int j=0;j<88;j++) a[177-j] = (((j+1)&1)?-1:1)*a[j]; }
  compute();
}
static int tabu[N];
static long long iters=0;
static double tlim_global;
static clock_t t0;
static double elapsed(void){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }
static int run_tabu(int mode,int tlo,int thi,long long stall,int maxiter){
  initstruct(mode); buildmoves(mode);
  for(int i=0;i<N;i++) tabu[i]=0;
  int runbest=E; static int16_t rbest[N]; memcpy(rbest,a,sizeof(a));
  long long since=0; int iter=0;
  while(iter<maxiter){
    iter++; iters++;
    int bm=-1,bd=INT_MAX;
    for(int m=0;m<nmov;m++){
      int dE=moveDelta(m);
      int key=mv1[m];
      if(tabu[key]>iter && !(E+dE<gbest)) continue;
      if(dE<bd){bd=dE;bm=m;} else if(dE==bd&&(rnd()&1)) bm=m;
    }
    applymove(bm);
    { int key=mv1[bm]; tabu[key]=iter+tlo+(int)(rnd()%(unsigned)(thi-tlo+1)); if(mv2[bm]>=0) tabu[mv2[bm]]=tabu[key]; }
    if(E<gbest){ gbest=E; memcpy(gbesta,a,sizeof(a)); }
    if(E<runbest){ runbest=E; memcpy(rbest,a,sizeof(a)); since=0; } else since++;
    if(since>stall){
      memcpy(a,rbest,sizeof(a)); compute();
      int kicks=1+(int)(rnd()%8u);
      for(int t=0;t<kicks;t++){ applymove(rnd()%(unsigned)nmov); }
      for(int i=0;i<N;i++) tabu[i]=0;
      runbest=E; since=0;
    }
    if((iter&1023)==0 && elapsed()>tlim_global) break;
  }
  return gbest;
}
int main(int argc,char**argv){
  long long seed=atoll(argv[1]); tlim_global=atof(argv[2]);
  int mode=atoi(argv[3]); int tlo=atoi(argv[4]), thi=atoi(argv[5]);
  long long stall=atoll(argv[6]);
  rs=seed*2862933555777941757ULL+3037000493ULL; if(!rs)rs=88172645463325252ULL; for(int i=0;i<100;i++)rnd();
  t0=clock();
  long long r=0;
  while(elapsed()<tlim_global){
    run_tabu(mode,tlo,thi,stall,2000000);
    r++;
    fprintf(stderr,"  restart %lld bestE=%d t=%.1f\n",r,gbest,elapsed());
  }
  printf("mode=%d seed=%lld iters=%lld bestE=%d F=%.3f\n",mode,seed,iters,gbest,N*(double)N/(2.0*gbest));
  savebest("/work/best.txt");
  return 0;
}
