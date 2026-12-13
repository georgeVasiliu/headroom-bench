#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static short At[N+1][N+1];
static int g[N+1], x[N+1], Adiag[N+1], A[N+1][N+1];
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline double rndd(){ return (rnd()>>11)*(1.0/9007199254740992.0);}
static long long Ecur,Ebest; static int bestx[N+1]; static const char* outp;
static inline int dE_of(int i){ return -4*x[i]*g[i]+4*Adiag[i]; }
static inline void flip(int i){ int delta=-2*x[i]; short*row=At[i];
  for(int j=1;j<=N;j++) g[j]+=row[j]*delta; x[i]+=delta; }
static void save(){ FILE*fo=fopen(outp,"wb"); for(int t=1;t<=N;t++) fputc(x[t]==1?'+':'-',fo); fputc('\n',fo); fclose(fo);}
static long long freshE(){ long long E=0; for(int i=1;i<=N;i++){int s=0;for(int j=1;j<=N;j++)s+=A[i][j]*x[j];E+=(long long)x[i]*s;} return E;}
static void descend(){
  int improved=1;
  while(improved){ improved=0;
    for(int i=1;i<=N;i++){ int d=dE_of(i); if(d<0){ flip(i); Ecur+=d; improved=1; } }
  }
}
int main(int argc,char**argv){
  double tlimit=argc>1?atof(argv[1]):10.0;
  rs=argc>2?strtoull(argv[2],0,10):12345;
  const char* init=argc>3?argv[3]:"best_mul.txt";
  outp=argc>4?argv[4]:"best_bh.txt";
  int mode=argc>5?atoi(argv[5]):0;
  memset(A,0,sizeof(A));
  for(int d=1;d<=N;d++){int M=N/d;
    for(int i=1;i<=M;i++)for(int j=1;j<=M;j++) A[i*d][j*d]+= M-(i>j?i:j)+1;}
  for(int i=1;i<=N;i++){Adiag[i]=A[i][i];for(int j=1;j<=N;j++) At[i][j]=(short)A[j][i];}
  if(strcmp(init,"random")==0){ for(int i=1;i<=N;i++) x[i]= (rnd()&1)?1:-1; }
  else { FILE*f=fopen(init,"rb"); char buf[100000]; size_t n=fread(buf,1,sizeof(buf)-1,f); fclose(f);
    int k=0; for(size_t i=0;i<n&&k<N;i++){ if(buf[i]=='+')x[++k]=1; else if(buf[i]=='-')x[++k]=-1;} }
  for(int i=1;i<=N;i++){int s=0;for(int j=1;j<=N;j++)s+=A[i][j]*x[j];g[i]=s;}
  Ecur=freshE();
  descend();
  Ebest=Ecur; memcpy(bestx,x,sizeof(x)); save();
  fprintf(stderr,"init/descend E=%lld (check %lld)\n",Ebest,freshE());
  clock_t start=clock();
  long long rounds=0, succ=0;
  int kmin=2, kmax=4;
  while(1){
    double el=(double)(clock()-start)/CLOCKS_PER_SEC; if(el>tlimit)break;
    int kk=kmin+(int)(rndd()*(kmax-kmin+1)); if(kk<1)kk=1;
    if(mode==1 && (rnd()%1000)==0){ // random restart
      for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
      for(int i=1;i<=N;i++){int s=0;for(int j=1;j<=N;j++)s+=A[i][j]*x[j];g[i]=s;}
      Ecur=freshE();
    } else {
      for(int t=0;t<kk;t++){ int i=1+(int)(rndd()*N); if(i>N)i=N; int d=dE_of(i); flip(i); Ecur+=d; }
    }
    descend(); rounds++;
    if(Ecur<Ebest){ Ebest=Ecur; memcpy(bestx,x,sizeof(x)); save(); succ++;
      if(kmax>2)kmax--; kmin=2;
      fprintf(stderr,"t=%.1f E=%lld\n",el,Ebest);
    } else {
      memcpy(x,bestx,sizeof(x));
      for(int i=1;i<=N;i++){int s=0;for(int j=1;j<=N;j++)s+=A[i][j]*x[j];g[i]=s;}
      Ecur=Ebest;
      if((rounds&15)==0 && kmax<60) kmax++;
    }
  }
  printf("best=%lld rounds=%lld succ=%lld check=%lld\n",Ebest,rounds,succ,freshE());
  return 0;
}
