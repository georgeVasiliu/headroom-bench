#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define NK (N-1)
#define OFF 200

static int C[NK];
static signed char b[1024];
static long E;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd()%(unsigned long long)m); }
static inline double rndf(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static signed char bestA[N];
static long bestE=1L<<60;
static const char *outfile;

static void saveBest(void){
  FILE *f=fopen(outfile,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void recompute(void){
  for(int k=1;k<N;k++){ int s=0; const signed char*p=b+OFF; for(int i=0;i+k<N;i++) s+=(int)p[i]*p[i+k]; C[k-1]=s; }
  E=0; for(int k=0;k<NK;k++) E+=(long)C[k]*C[k];
}
static inline long dEj(int j){
  const signed char *hi=b+OFF+j, *lo=b+OFF+j; long T=0; int Q=0;
  for(int k=1;k<N;k++){ int s=hi[k]+lo[-k]; T+=(long)C[k-1]*s; Q+=s*s; }
  return -4L*b[OFF+j]*T+4L*Q;
}
static inline void flip(int j){
  int aj=b[OFF+j]; const signed char *hi=b+OFF+j, *lo=b+OFF+j;
  for(int k=1;k<N;k++){ int s=hi[k]+lo[-k]; if(s){ int d=-2*aj*s; int c=C[k-1]+d; E+=(long)c*c-(long)C[k-1]*C[k-1]; C[k-1]=c; } }
  b[OFF+j]=-aj;
}
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

/* exp(-x) lookup: x>=0 */
static double exptab[4096];
static inline int accept(long d,double T){
  if(d<=0) return 1;
  double x=(double)d/T;
  if(x>30.0) return 0;
  int i=(int)(x*100.0);
  if(i>=4095) return 0;
  return rndf()<exptab[i];
}

int main(int argc,char**argv){
  double tlimit=argc>1?atof(argv[1]):6.0;
  double T0=argc>2?atof(argv[2]):30.0;
  double T1=argc>3?atof(argv[3]):0.5;
  long runlen=argc>4?atol(argv[4]):200000;
  outfile=argc>5?argv[5]:"sa.txt";
  unsigned long long seed=argc>6?strtoull(argv[6],0,10):1ULL;
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=1;
  for(int i=0;i<100;i++) rnd();
  for(int i=0;i<4096;i++) exptab[i]=exp(-i/100.0);
  double tstart=now();
  memset(b,0,sizeof b);
  long runs=0, steps=0;
  while(now()-tstart<tlimit){
    for(int i=0;i<N;i++) b[OFF+i]=(rnd()&1)?1:-1;
    recompute();
    runs++;
    for(long s=0;s<runlen;s++){
      double T=T0*pow(T1/T0,(double)s/runlen);
      int j=rndint(N);
      long d=dEj(j);
      if(accept(d,T)) flip(j);
      steps++;
      if(E<bestE){ bestE=E; memcpy(bestA,b+OFF,N); saveBest(); }
      if((s&16383)==0 && now()-tstart>tlimit) break;
    }
  }
  printf("bestE=%ld score=%ld runs=%ld steps=%ld time=%.1f\n",bestE,15842000000L/bestE,runs,steps,now()-tstart);
  saveBest();
  return 0;
}
