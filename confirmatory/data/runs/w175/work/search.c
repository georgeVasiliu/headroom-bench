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

static inline uint64_t rnd(uint64_t *s){uint64_t x=*s;x^=x<<13;x^=x>>7;x^=x<<17;*s=x;return x;}
static inline double urand(uint64_t *s){return (double)(rnd(s)>>11)*(1.0/9007199254740992.0);}

#define XMAX 60
#define TSCALE 64
static double exptab[XMAX*TSCALE+4];

static int bestE=1<<30; static int bestA[N]; static double deadline;
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static void save_best(int E,int*A){
  if(E<bestE){bestE=E;memcpy(bestA,A,sizeof(bestA));
    FILE*f=fopen("best_seq.txt","w");for(int i=0;i<N;i++)fputc(A[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
    fprintf(stderr,"E=%d MF=%.5f score=%ld  t=%.1f\n",E,(double)N*N/(2.0*E),(long)(15842000000LL/E),now());}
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

static void loadseed(const char*path,int*A){
  FILE*f=fopen(path,"r");if(!f){fprintf(stderr,"no seed\n");exit(1);}int c,i=0;
  while((c=fgetc(f))!=EOF&&i<N){ if(c=='+')A[i++]=1; else if(c=='-')A[i++]=-1; }
  fclose(f);
}

int main(int argc,char**argv){
  double secs=argc>1?atof(argv[1]):10.0;
  int mode=argc>2?atoi(argv[2]):0;
  double p1=argc>3?atof(argv[3]):20.0;
  double p2=argc>4?atof(argv[4]):0.1;
  int p3=argc>5?atoi(argv[5]):6;
  uint64_t s=0x9E3779B97F4A7C15ULL+(uint64_t)(argc>6?atoll(argv[6]):1)*2654435761ULL;
  for(int i=0;i<XMAX*TSCALE;i++)exptab[i]=exp(-(double)i/TSCALE);
  for(int i=0;i<30;i++)rnd(&s);
  deadline=now()+secs;
  int A[N],C[N],d[N],Ap[PAD];
  int haveSeed=0;
  if(argc>7){ loadseed(argv[7],A); haveSeed=1; }
  long long iters=0;

  if(mode==0){
    /* SA with restarts; p1=T0 p2=T1 p3=perturb size; L = steps per run */
    long long L=(long long)(argc>8?atoll(argv[8]):2000000);
    while(now()<deadline){
      if(haveSeed&&bestE==(1<<30)){ }
      else if(bestE<(1<<29)&&(rnd(&s)&1)){ memcpy(A,bestA,sizeof A);
        int np=1+(int)(rnd(&s)%p3); for(int t=0;t<np;t++){int j=1+(int)(rnd(&s)%(N-1));A[j]=-A[j];} }
      else { for(int i=0;i<N;i++)A[i]=(rnd(&s)&1)?1:-1; }
      A[0]=1;
      setA(Ap,A);computeC(A,C);
      int E=0;for(int k=1;k<N;k++)E+=C[k]*C[k];
      if(E<bestE)save_best(E,A);
      double T=p1,alpha=pow(p2/p1,1.0/(double)L);
      for(long long t=0;t<L;t++){
        int j=1+(int)(rnd(&s)%(N-1));
        int aj=Ap[OFF+j];const int*p=Ap+OFF+j;int dE=0;
        for(int k=1;k<N;k++){int dk=-2*aj*(p[-k]+p[k]);d[k]=dk;dE+=(2*C[k]+dk)*dk;}
        int acc;
        if(dE<=0)acc=1;else{double x=(double)dE/T;acc=(x>(double)XMAX)?0:(urand(&s)<exptab[(int)(x*TSCALE)]);}
        if(acc){for(int k=1;k<N;k++)C[k]+=d[k];Ap[OFF+j]=-aj;E+=dE;
          if(E<bestE){memcpy(A,Ap+OFF,sizeof A);save_best(E,A);}}
        T*=alpha;iters++;
      }
      memcpy(A,Ap+OFF,sizeof A);
      E=descend(Ap,C,E,d,&s);
      memcpy(A,Ap+OFF,sizeof A);
      if(E<bestE)save_best(E,A);
    }
  } else if(mode==1){
    /* ILS: p1=slack(accept threshold above cur), p3=kmax perturb, p2 unused(T for basin hopping) */
    int slack=(int)p1;
    double T=p2;
    int curE;
    if(haveSeed){ setA(Ap,A);computeC(A,C);curE=0;for(int k=1;k<N;k++)curE+=C[k]*C[k];
      curE=descend(Ap,C,curE,d,&s); memcpy(A,Ap+OFF,sizeof A); save_best(curE,A);}
    else { for(int i=0;i<N;i++)A[i]=(rnd(&s)&1)?1:-1;A[0]=1;setA(Ap,A);computeC(A,C);
      curE=0;for(int k=1;k<N;k++)curE+=C[k]*C[k];curE=descend(Ap,C,curE,d,&s);
      memcpy(A,Ap+OFF,sizeof A);save_best(curE,A);}
    int savedAp[PAD],savedC[N];
    long long stall=0;
    while(now()<deadline){
      memcpy(savedAp,Ap,sizeof savedAp); memcpy(savedC,C,sizeof savedC);
      int np=1+(int)(rnd(&s)%p3);
      for(int t=0;t<np;t++){int j=1+(int)(rnd(&s)%(N-1));applyflip(Ap,C,j,d);}
      int e2=0;for(int k=1;k<N;k++)e2+=C[k]*C[k];
      e2=descend(Ap,C,e2,d,&s);
      memcpy(A,Ap+OFF,sizeof A);
      if(e2<bestE)save_best(e2,A);
      int acc;
      if(e2<=curE) acc=1;
      else if(T>0) acc=(urand(&s)<exp(-(double)(e2-curE)/T));
      else acc=(e2<=curE+slack && (int)(rnd(&s)%(slack+1))>0);
      if(acc){curE=e2;}
      else{memcpy(Ap,savedAp,sizeof Ap);memcpy(C,savedC,sizeof C);}
      iters++;
      if((iters&1023)==0 && bestE<(1<<29) && urand(&s)<0.02){
        memcpy(A,bestA,sizeof A);setA(Ap,A);computeC(A,C);curE=0;for(int k=1;k<N;k++)curE+=C[k]*C[k];
      }
    }
  } else if(mode==2){
    /* tabu search; p3=tenure base */
    if(haveSeed){setA(Ap,A);computeC(A,C);} else {for(int i=0;i<N;i++)A[i]=(rnd(&s)&1)?1:-1;A[0]=1;setA(Ap,A);computeC(A,C);}
    int E=0;for(int k=1;k<N;k++)E+=C[k]*C[k];
    save_best(E,A);
    int tabu[N]; memset(tabu,0,sizeof tabu);
    long long it=0;
    int dEl[N];
    int tenure=p3;
    while(now()<deadline){
      it++;
      int bj=-1,bd=1<<30;
      for(int j=1;j<N;j++){
        int dd=deltaE(Ap,C,j); dEl[j]=dd;
        int isT = tabu[j]>it;
        if(isT && E+dd>=bestE) continue;
        if(dd<bd){bd=dd;bj=j;}
      }
      if(bj<0){ /* all tabu: pick least bad */
        bd=1<<30; for(int j=1;j<N;j++){int dd=dEl[j]; if(dd<bd){bd=dd;bj=j;}}
      }
      applyflip(Ap,C,bj,d); E+=bd;
      tabu[bj]=it+tenure+(int)(rnd(&s)%(tenure/2+2));
      if(E<bestE){memcpy(A,Ap+OFF,sizeof A);save_best(E,A);}
      if(E>bestE+ (int)p1 && (it&255)==0){ /* restart from best */
        memcpy(A,bestA,sizeof A);setA(Ap,A);computeC(A,C);E=0;for(int k=1;k<N;k++)E+=C[k]*C[k];
        memset(tabu,0,sizeof tabu);
      }
      iters++;
    }
  }
  fprintf(stderr,"mode=%d iters=%lld best=%d MF=%.4f\n",mode,iters,bestE,(double)N*N/(2.0*bestE));
  return 0;
}
