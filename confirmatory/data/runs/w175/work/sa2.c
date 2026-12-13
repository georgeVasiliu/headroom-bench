#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#include <string.h>

#define N 178
#define PAD 3*N
#define OFF N

static inline uint64_t rnd(uint64_t *s){
  uint64_t x = *s;
  x ^= x << 13; x ^= x >> 7; x ^= x << 17;
  *s = x; return x;
}
static inline double urand(uint64_t *s){ return (double)(rnd(s)>>11) * (1.0/9007199254740992.0); }

#define XMAX 48
#define TSCALE 64
static double exptab[XMAX*TSCALE+4];

static int bestE = 1<<30;
static int bestA[N];
static double deadline;
static double now(void){
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  return ts.tv_sec + 1e-9*ts.tv_nsec;
}
static void save_best(int E, int *A){
  if(E<bestE){
    bestE=E;
    memcpy(bestA,A,sizeof(bestA));
    FILE *f=fopen("best_seq.txt","w");
    for(int i=0;i<N;i++) fputc(A[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    fprintf(stderr,"E=%d MF=%.5f score=%ld\n",E,(double)N*N/(2.0*E),(long)(15842000000LL/E));
  }
}

/* delta of E for flipping position j given A (padded), C */
static inline int deltaE(const int *Ap, const int *C, int j){
  int aj=Ap[OFF+j], dE=0;
  const int *p=Ap+OFF+j;
  for(int k=1;k<N;k++){
    int dk=-2*aj*(p[-k]+p[k]);
    dE += (2*C[k]+dk)*dk;
  }
  return dE;
}
static inline void applyflip(int *Ap, int *C, int j, int *d){
  int aj=Ap[OFF+j], dE=0;
  const int *p=Ap+OFF+j;
  for(int k=1;k<N;k++){ int dk=-2*aj*(p[-k]+p[k]); d[k]=dk; dE+=(2*C[k]+dk)*dk; }
  for(int k=1;k<N;k++) C[k]+=d[k];
  Ap[OFF+j]=-aj;
}
static int descend(int *Ap, int *C, int E, int *d){
  for(;;){
    int bj=-1,bd=0;
    for(int j=1;j<N;j++){ int dd=deltaE(Ap,C,j); if(dd<bd){bd=dd;bj=j;} }
    if(bj<0) break;
    applyflip(Ap,C,bj,d);
    E+=bd;
  }
  return E;
}
static void setA(int *Ap,int *A){
  memset(Ap,0,sizeof(int)*PAD);
  for(int i=0;i<N;i++) Ap[OFF+i]=A[i];
}
static int evalE(int *A){
  int E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=A[i]*A[i+k]; E+=c*c; }
  return E;
}

int main(int argc,char**argv){
  double secs = argc>1? atof(argv[1]) : 10.0;
  long long L = argc>2? atoll(argv[2]) : 2000000;
  double T0 = argc>3? atof(argv[3]) : 20.0;
  double T1 = argc>4? atof(argv[4]) : 0.1;
  int perturb = argc>5? atoi(argv[5]) : 6;
  uint64_t s = 0x9E3779B97F4A7C15ULL + (uint64_t)(argc>6?atoll(argv[6]):1)*2654435761ULL;
  for(int i=0;i<XMAX*TSCALE;i++) exptab[i]=exp(-(double)i/TSCALE);
  deadline = now()+secs;

  int A[N], C[N], d[N], Ap[PAD];
  long long total=0;
  while(now()<deadline){
    if(bestE<(1<<29) && (rnd(&s)&1)){
      memcpy(A,bestA,sizeof A);
      int np=2+(int)(rnd(&s)%perturb);
      for(int t=0;t<np;t++){ int j=1+(int)(rnd(&s)%(N-1)); A[j]=-A[j]; }
    } else {
      for(int i=0;i<N;i++) A[i]=(rnd(&s)&1)?1:-1;
    }
    A[0]=1;
    setA(Ap,A);
    for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=A[i]*A[i+k]; C[k]=c; }
    int E=0; for(int k=1;k<N;k++) E+=C[k]*C[k];
    if(E<bestE) save_best(E,A);
    double T=T0, alpha=pow(T1/T0,1.0/(double)L);
    for(long long t=0;t<L;t++){
      int j=1+(int)(rnd(&s)%(N-1));
      int aj=Ap[OFF+j];
      const int *p=Ap+OFF+j;
      int dE=0;
      for(int k=1;k<N;k++){ int dk=-2*aj*(p[-k]+p[k]); d[k]=dk; dE+=(2*C[k]+dk)*dk; }
      int acc;
      if(dE<=0) acc=1;
      else{
        double x=(double)dE/T;
        if(x>(double)XMAX) acc=0;
        else acc=(urand(&s)<exptab[(int)(x*TSCALE)]);
      }
      if(acc){
        for(int k=1;k<N;k++) C[k]+=d[k];
        Ap[OFF+j]=-aj;
        E+=dE;
        if(E<bestE){ memcpy(A,Ap+OFF,sizeof A); save_best(E,A); }
      }
      T*=alpha;
      total++;
    }
    memcpy(A,Ap+OFF,sizeof A);
    E=descend(Ap,C,E,d);
    memcpy(A,Ap+OFF,sizeof A);
    if(E<bestE) save_best(E,A);
    if(now()>=deadline) break;
  }
  fprintf(stderr,"BEST E=%d MF=%.5f score=%ld  steps=%lld rate=%.2fM/s\n",bestE,(double)N*N/(2.0*bestE),(long)(15842000000LL/bestE),total,total/secs/1e6);
  return 0;
}
