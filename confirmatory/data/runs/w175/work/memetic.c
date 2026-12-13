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
#define POP 24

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
/* full descent from A; returns E; writes final into A */
static int fullsolve(int*A,uint64_t*s){
  int C[N],d[N],Ap[PAD];
  memset(Ap,0,sizeof(int)*PAD);
  for(int i=0;i<N;i++)Ap[OFF+i]=A[i];
  for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=A[i]*A[i+k];C[k]=c;}
  int E=0;for(int k=1;k<N;k++)E+=C[k]*C[k];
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

int popA[POP][N]; int popE[POP];

int main(int argc,char**argv){
  double secs=argc>1?atof(argv[1]):10.0;
  int seedArg=argc>2?atoi(argv[2]):1;
  int mode=argc>3?atoi(argv[3]):0;   /* 0: pure crossover, 1: mixed with ILS kicks */
  const char*seedfile=argc>4?argv[4]:NULL;
  uint64_t s=0x9E3779B97F4A7C15ULL+(uint64_t)seedArg*2654435761ULL;
  for(int i=0;i<30;i++)rnd(&s);
  deadline=now()+secs;
  int A[N];
  /* init population */
  for(int i=0;i<POP;i++){
    if(i==0&&seedfile){loadseed(seedfile,A);}
    else{for(int t=0;t<N;t++)A[t]=(rnd(&s)&1)?1:-1;}
    A[0]=1;
    popE[i]=fullsolve(A,&s);
    memcpy(popA[i],A,sizeof A);
    save_best(popE[i],A);
  }
  long long it=0;
  while(now()<deadline){
    /* tournament select two parents */
    int a1=(int)(rnd(&s)%POP),a2=(int)(rnd(&s)%POP);
    int p1 = popE[a1]<=popE[a2]?a1:a2;
    int b1=(int)(rnd(&s)%POP),b2=(int)(rnd(&s)%POP);
    int p2 = popE[b1]<=popE[b2]?b1:b2;
    if(p2==p1) p2=(int)(rnd(&s)%POP);
    int child[N];
    if(mode==1 && urand(&s)<0.35){
      /* ILS kick from a parent */
      memcpy(child,popA[p1],sizeof child);
      int np=2+(int)(rnd(&s)%10);
      for(int t=0;t<np;t++){int j=1+(int)(rnd(&s)%(N-1));child[j]=-child[j];}
    } else {
      /* uniform crossover */
      for(int t=0;t<N;t++) child[t]= (rnd(&s)&1)? popA[p1][t] : popA[p2][t];
      if(urand(&s)<0.3){int np=1+(int)(rnd(&s)%4);for(int t=0;t<np;t++){int j=1+(int)(rnd(&s)%(N-1));child[j]=-child[j];}}
    }
    child[0]=1;
    int E=fullsolve(child,&s);
    save_best(E,child);
    /* replace worst if better */
    int w=0; for(int i=1;i<POP;i++) if(popE[i]>popE[w]) w=i;
    if(E<popE[w]){ popE[w]=E; memcpy(popA[w],child,sizeof child); }
    it++;
  }
  fprintf(stderr,"it=%lld best=%d MF=%.4f\n",it,bestE,(double)N*N/(2.0*bestE));
  return 0;
}
