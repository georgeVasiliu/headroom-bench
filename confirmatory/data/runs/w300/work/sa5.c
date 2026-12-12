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
static void save(){ FILE*fo=fopen(outp,"wb"); for(int t=1;t<=N;t++) fputc(x[t]==1?'+':'-',fo); fputc('\n',fo); fclose(fo);}
static void setg(){ for(int i=1;i<=N;i++){int s=0;for(int j=1;j<=N;j++)s+=A[i][j]*x[j];g[i]=s;} }
static long long freshE(){ long long E=0; for(int i=1;i<=N;i++)E+=(long long)x[i]*g[i]; return E;}
static void descend(){ int imp=1; while(imp){imp=0;
  for(int i=1;i<=N;i++){int d=-4*x[i]*g[i]+4*Adiag[i]; if(d<0){int delta=-2*x[i];short*r=At[i];for(int j=1;j<=N;j++)g[j]+=r[j]*delta;x[i]+=delta;Ecur+=d;imp=1;}}}}
int main(int argc,char**argv){
  double tlimit=atof(argv[1]); double Tmax=atof(argv[2]),Tmin=atof(argv[3]);
  double period=atof(argv[4]); rs=strtoull(argv[5],0,10);
  const char* init=argv[6]; outp=argv[7];
  memset(A,0,sizeof(A));
  for(int d=1;d<=N;d++){int M=N/d;
    for(int i=1;i<=M;i++)for(int j=1;j<=M;j++) A[i*d][j*d]+= M-(i>j?i:j)+1;}
  for(int i=1;i<=N;i++){Adiag[i]=A[i][i];for(int j=1;j<=N;j++) At[i][j]=(short)A[j][i];}
  FILE*f=fopen(init,"rb"); char buf[100000]; size_t n=fread(buf,1,sizeof(buf)-1,f); fclose(f);
  int k=0; for(size_t i=0;i<n&&k<N;i++){ if(buf[i]=='+')x[++k]=1; else if(buf[i]=='-')x[++k]=-1;}
  setg(); Ecur=freshE(); descend(); Ebest=Ecur; memcpy(bestx,x,sizeof(x)); save();
  fprintf(stderr,"start E=%lld\n",Ebest);
  clock_t start=clock(); long long it=0,imp=0;
  double T=Tmin;
  for(;;){
    if((it%1000000)==0){ double el=(double)(clock()-start)/CLOCKS_PER_SEC; if(el>tlimit)break; }
    double ph=fmod((double)it,period)/period;
    T=Tmin*pow(Tmax/Tmin,ph);
    int i=1+(int)(rndd()*N); if(i>N)i=N;
    int delta=-2*x[i]; int dE=2*delta*g[i]+4*Adiag[i];
    if(dE<=0 || rndd()<exp(-(double)dE/T)){
      short*r=At[i]; for(int j=1;j<=N;j++)g[j]+=r[j]*delta; x[i]+=delta; Ecur+=dE;
      if(Ecur<Ebest){Ebest=Ecur;memcpy(bestx,x,sizeof(x));save();imp++;
        fprintf(stderr,"t=%.1f E=%lld\n",(double)(clock()-start)/CLOCKS_PER_SEC,Ebest);}
    }
    it++;
  }
  printf("best=%lld iters=%lld imp=%lld\n",Ebest,it,imp);
  return 0;
}
