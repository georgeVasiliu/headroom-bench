#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#include <string.h>

#ifndef N
#define N 178
#endif
#define PAD 3*N
#define OFF N
#define POP 16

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
static inline int curE(const int*C){int E=0;for(int k=1;k<N;k++)E+=C[k]*C[k];return E;}

/* full 1-opt + 2-opt descent; A is int[N] in/out */
static int solve2(int*A,uint64_t*s,int*d,int*C,int*Ap){
  memset(Ap,0,sizeof(int)*PAD);
  for(int i=0;i<N;i++)Ap[OFF+i]=A[i];
  for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=A[i]*A[i+k];C[k]=c;}
  int E=curE(C);
  int ds[N]; int U[2*N];
  for(;;){
    for(;;){
      int bj=-1,bd=0;
      int start=1+(int)(rnd(s)%(N-1));
      for(int t=0;t<N-1;t++){
        int j=1+(t+start-1)%(N-1);
        int dd=deltaE(Ap,C,j);
        if(dd<bd){bd=dd;bj=j;}
      }
      if(bj<0)break;
      applyflip(Ap,C,bj,d);
    }
    E=curE(C);
    const int*a=Ap+OFF;
    for(int j=1;j<N;j++) ds[j]=deltaE(Ap,C,j);
    for(int t=0;t<2*N;t++)U[t]=0;
    for(int sv=2;sv<=2*N-2;sv++){
      int lo=sv-N+1; if(lo<0)lo=0;
      int hi=sv; if(hi>N-1)hi=N-1;
      int t=0;
      for(int p=lo;p<=hi;p++) t+=a[p]*a[sv-p];
      U[sv]=t;
    }
    int bi=-1,bjj=-1,bd2=0;
    for(int i=1;i<N;i++){
      int ai=a[i];
      for(int jj=i+1;jj<N;jj++){
        int dd=jj-i, sv=i+jj, aj=a[jj];
        int T=C[dd]+U[sv]-2*ai*aj;
        int di=-2*ai*((i-dd>=0?a[i-dd]:0)+(i+dd<N?a[i+dd]:0));
        int dj=-2*aj*((jj-dd>=0?a[jj-dd]:0)+(jj+dd<N?a[jj+dd]:0));
        int pr=ds[i]+ds[jj]+8*ai*aj*T+8*ai*aj*C[dd]+8*ai*aj*(di+dj)+16;
        if(pr<bd2){bd2=pr;bi=i;bjj=jj;}
      }
    }
    if(bi<0)break;
    applyflip(Ap,C,bi,d);
    applyflip(Ap,C,bjj,d);
  }
  E=curE(C);
  for(int i=0;i<N;i++)A[i]=Ap[OFF+i];
  return E;
}

static void loadseed(const char*path,int*A){
  FILE*f=fopen(path,"r"); if(!f){fprintf(stderr,"no seed file %s\n",path);exit(1);}
  int c,i=0;
  while((c=fgetc(f))!=EOF&&i<N){ if(c=='+')A[i++]=1; else if(c=='-')A[i++]=-1; }
  fclose(f);
  if(i<N){fprintf(stderr,"short seed\n");exit(1);}
}

static int popA[POP][N]; static int popE[POP];

int main(int argc,char**argv){
  double secs=argc>1?atof(argv[1]):10.0;
  int seedArg=argc>2?atoi(argv[2]):1;
  int mix=argc>3?atoi(argv[3]):50;   /* percent chance of ILS kick instead of crossover */
  const char*seedfile=argc>4?argv[4]:NULL;
  uint64_t s=0x9E3779B97F4A7C15ULL+(uint64_t)seedArg*2654435761ULL;
  for(int i=0;i<30;i++)rnd(&s);
  deadline=now()+secs;
  int A[N],d[N],C[N],Ap[PAD];
  for(int i=0;i<POP;i++){
    if(i==0&&seedfile) loadseed(seedfile,A);
    else for(int t=0;t<N;t++)A[t]=(rnd(&s)&1)?1:-1;
    A[0]=1;
    popE[i]=solve2(A,&s,d,C,Ap);
    memcpy(popA[i],A,sizeof A);
    save_best(popE[i],A);
  }
  long long it=0;
  while(now()<deadline){
    int a1=(int)(rnd(&s)%POP),a2=(int)(rnd(&s)%POP);
    int p1=popE[a1]<=popE[a2]?a1:a2;
    if((int)(rnd(&s)%100)<mix || POP<2){
      memcpy(A,popA[p1],sizeof A);
      int np=2+(int)(rnd(&s)%12);
      for(int t=0;t<np;t++){int j=1+(int)(rnd(&s)%(N-1));A[j]=-A[j];}
    } else {
      int b1=(int)(rnd(&s)%POP),b2=(int)(rnd(&s)%POP);
      int p2=popE[b1]<=popE[b2]?b1:b2;
      if(p2==p1)p2=(int)(rnd(&s)%POP);
      for(int t=0;t<N;t++)A[t]=(rnd(&s)&1)?popA[p1][t]:popA[p2][t];
      if(urand(&s)<0.4){int np=1+(int)(rnd(&s)%5);for(int t=0;t<np;t++){int j=1+(int)(rnd(&s)%(N-1));A[j]=-A[j];}}
    }
    A[0]=1;
    int E=solve2(A,&s,d,C,Ap);
    save_best(E,A);
    int w=0;for(int i=1;i<POP;i++)if(popE[i]>popE[w])w=i;
    if(E<popE[w]){popE[w]=E;memcpy(popA[w],A,sizeof A);}
    it++;
  }
  fprintf(stderr,"it=%lld best=%d MF=%.4f\n",it,bestE,(double)N*N/(2.0*bestE));
  return 0;
}
