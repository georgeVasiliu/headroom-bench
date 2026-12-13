#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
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

static signed char bestA[N];
static long bestE;
static const char *outfile;

static void saveBest(void){
  FILE *f=fopen(outfile,"w");
  if(!f) return;
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}
static void trySave(void){ if(E<bestE){ bestE=E; memcpy(bestA,b+OFF,N); saveBest(); } }

static void recompute(void){
  for(int k=1;k<N;k++){ int s=0; const signed char*p=b+OFF; for(int i=0;i+k<N;i++) s+=(int)p[i]*p[i+k]; C[k-1]=s; }
  E=0; for(int k=0;k<NK;k++) E+=(long)C[k]*C[k];
}

static inline void flip(int j){
  int aj=b[OFF+j];
  const signed char *hi=b+OFF+j, *lo=b+OFF+j;
  for(int k=1;k<N;k++){
    int s=hi[k]+lo[-k];
    if(s){ int d=-2*aj*s; int c=C[k-1]+d; E+=(long)c*c-(long)C[k-1]*C[k-1]; C[k-1]=c; }
  }
  b[OFF+j]=-aj;
}

static inline void scan(long *pbd,int *pbj,int *iter,int *tabu){
  long bd=LONG_MAX, bda=LONG_MAX; int bj=-1, bja=-1;
  int it=*iter;
  for(int j=0;j<N;j++){
    const signed char *hi=b+OFF+j, *lo=b+OFF+j;
    long T=0; int Q=0;
    for(int k=1;k<N;k++){
      int s=hi[k]+lo[-k];
      T += (long)C[k-1]*s;
      Q += s*s;
    }
    long d = -4L*b[OFF+j]*T + 4L*Q;
    if(tabu[j]>it){
      if(E+d<bestE){ if(d<bda){bda=d;bja=j;} }
    } else if(d<bd){ bd=d; bj=j; }
  }
  if(bj<0){ bj=bja; bd=bda; }
  if(bj<0){ bj=rndint(N); bd=0; }
  *pbd=bd; *pbj=bj;
}

static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  int staglim = argc>2?atoi(argv[2]):200000;
  int tenlo = argc>3?atoi(argv[3]):5;
  int tenhi = argc>4?atoi(argv[4]):20;
  outfile = argc>5?argv[5]:"best.txt";
  unsigned long long seed = argc>6?strtoull(argv[6],0,10):12345ULL;
  int pert = argc>7?atoi(argv[7]):20;
  rs = seed*2654435761ULL+88172645463325252ULL;
  if(!rs) rs=1;
  for(int i=0;i<100;i++) rnd();
  bestE = 1L<<60;
  double tstart=now();
  memset(b,0,sizeof(b));
  int tabu[N];
  long iters=0, restarts=0;

  /* initial random */
  for(int i=0;i<N;i++) b[OFF+i]=(rnd()&1)?1:-1;
  recompute(); trySave();

  while(now()-tstart<tlimit){
    /* restart: perturb global best */
    if(restarts>0){
      memcpy(b+OFF,bestA,N);
      int q=pert+rndint(pert/2+1);
      for(int t=0;t<q;t++){ int j=rndint(N); b[OFF+j]=-b[OFF+j]; }
      recompute();
    }
    for(int i=0;i<N;i++) tabu[i]=0;
    int iter=0; long sinceImp=0;
    while(sinceImp<staglim){
      if((iter&1023)==0 && now()-tstart>tlimit) break;
      iter++; iters++;
      long d; int j;
      scan(&d,&j,&iter,tabu);
      /* iter is long; cast: use int iter only (staglim small enough) */
      flip(j);
      tabu[j]=iter+tenlo+rndint(tenhi-tenlo+1);
      if(E<bestE){ bestE=E; memcpy(bestA,b+OFF,N); saveBest(); sinceImp=0; }
      else sinceImp++;
    }
    restarts++;
  }
  printf("bestE=%ld score=%ld iters=%ld restarts=%ld time=%.1f\n",bestE,15842000000L/bestE,iters,restarts,now()-tstart);
  saveBest();
  return 0;
}
