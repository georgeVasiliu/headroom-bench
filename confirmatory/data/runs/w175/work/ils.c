#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#include <string.h>

#define N 178
#define PAD 3*N
#define OFF N

static inline uint64_t rnd(uint64_t *s){uint64_t x=*s;x^=x<<13;x^=x>>7;x^=x<<17;*s=x;return x;}
static inline double urand(uint64_t *s){return (double)(rnd(s)>>11)*(1.0/9007199254740992.0);}

static int bestE=1<<30; static int bestA[N]; static double deadline;
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static void save_best(int E,int*A){
  if(E<bestE){bestE=E;memcpy(bestA,A,sizeof(bestA));
    FILE*f=fopen("best_seq.txt","w");for(int i=0;i<N;i++)fputc(A[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
    fprintf(stderr,"E=%d MF=%.5f score=%ld\n",E,(double)N*N/(2.0*E),(long)(15842000000LL/E));}
}
static inline int deltaE(const int*Ap,const int*C,int j){
  int aj=Ap[OFF+j],dE=0;const int*p=Ap+OFF+j;
  for(int k=1;k<N;k++){int dk=-2*aj*(p[-k]+p[k]);dE+=(2*C[k]+dk)*dk;}
  return dE;
}
static inline void applyflip(int*Ap,int*C,int j,int*d){
  int aj=Ap[OFF+j];const int*p=Ap+OFF+j;
  for(int k=1;k<N;k++){int dk=-2*aj*(p[-k]+p[k]);d[k]=dk;C[k]+=dk;}
  Ap[OFF+j]=-aj;
}
/* first-improvement descent with random order; returns E */
static int descend(int*Ap,int*C,int E,int*d,uint64_t*s){
  for(;;){
    int bj=-1,bd=0;
    int start=1+(int)(rnd(s)%(N-1));
    for(int t=0;t<N-1;t++){
      int j=1+(t+start-1)%(N-1);
      int dd=deltaE(Ap,C,j);
      if(dd<bd){bd=dd;bj=j;}
    }
    if(bj<0)break;
    applyflip(Ap,C,bj,d);E+=bd;
  }
  return E;
}
static void setA(int*Ap,int*A){memset(Ap,0,sizeof(int)*PAD);for(int i=0;i<N;i++)Ap[OFF+i]=A[i];}
static void computeC(int*A,int*C){for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=A[i]*A[i+k];C[k]=c;}}
static int evalE(int*A){int E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=A[i]*A[i+k];E+=c*c;}return E;}

int main(int argc,char**argv){
  double secs=argc>1?atof(argv[1]):10.0;
  int mode=argc>2?atoi(argv[2]):1;
  int kmin=argc>3?atoi(argv[3]):2;
  int kmax=argc>4?atoi(argv[4]):8;
  double T=argc>5?atof(argv[5]):0.0; /* accept threshold */
  uint64_t s=0x9E3779B97F4A7C15ULL+(uint64_t)(argc>6?atoll(argv[6]):1)*2654435761ULL;
  for(int i=0;i<30;i++)rnd(&s);
  deadline=now()+secs;
  int A[N],C[N],d[N],Ap[PAD];
  long long runs=0;
  int hist[64]; memset(hist,0,sizeof hist);
  while(now()<deadline){
    /* random start, descend */
    for(int i=0;i<N;i++)A[i]=(rnd(&s)&1)?1:-1;
    A[0]=1;
    setA(Ap,A); computeC(A,C);
    int E=0;for(int k=1;k<N;k++)E+=C[k]*C[k];
    E=descend(Ap,C,E,d,&s);
    memcpy(A,Ap+OFF,sizeof A);
    if(E<bestE)save_best(E,A);
    if(mode==0){ runs++; hist[E/200<63?E/200:63]++; continue; }
    /* iterated local search */
    int curE=E;
    long long stall=0;
    while(now()<deadline && stall<4000){
      /* perturb */
      int np=kmin+(int)(rnd(&s)%(kmax-kmin+1));
      for(int t=0;t<np;t++){int j=1+(int)(rnd(&s)%(N-1));Ap[OFF+j]=-Ap[OFF+j];}
      /* recompute C from scratch (cheap) */
      memcpy(A,Ap+OFF,sizeof A); computeC(A,C);
      int e2=0;for(int k=1;k<N;k++)e2+=C[k]*C[k];
      e2=descend(Ap,C,e2,d,&s);
      memcpy(A,Ap+OFF,sizeof A);
      if(e2<bestE)save_best(e2,A);
      if(e2<=curE+(int)T){ curE=e2; if(e2<curE)stall=0; }
      else {
        stall++;
        /* revert to best */
        memcpy(A,bestA,sizeof A); setA(Ap,A); computeC(A,C);
        curE=0;for(int k=1;k<N;k++)curE+=C[k]*C[k];
      }
      runs++;
    }
  }
  if(mode==0){
    fprintf(stderr,"descent-only: runs=%lld best=%d\n",runs,bestE);
    for(int i=0;i<64;i++) if(hist[i]) fprintf(stderr,"  E in [%d,%d): %d\n",i*200,(i+1)*200,hist[i]);
  } else fprintf(stderr,"ILS: runs=%lld best=%d MF=%.4f\n",runs,bestE,(double)N*N/(2.0*bestE));
  return 0;
}
