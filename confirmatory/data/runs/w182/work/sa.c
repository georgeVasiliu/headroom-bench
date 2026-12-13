#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define N 650
static int ndiv[N+1]; static int divs[N+1][32];
static int Sd[N+1][N+1]; static int Md[N+1];
static int x[N+1];
static long long bestE=1LL<<62; static int bestx[N+1];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
static inline double rndd(){return (xr()>>11)*(1.0/9007199254740992.0);}
static void setup(){
  for(int d=1;d<=N;d++){ndiv[d]=0;for(int p=d;p<=N;p+=d) if(ndiv[p]<32) divs[p][ndiv[p]++]=d;}
}
static long long energy(){
  long long E=0;
  for(int d=1;d<=N;d++){int t=0;int m=0;for(int i=d;i<=N;i+=d){t+=x[i];Sd[d][m++]=t;E+=(long long)t*t;}Md[d]=m;}
  return E;
}
static inline long long flipdelta(int p){
  int xp=x[p]; long long tot=0;
  for(int q=0;q<ndiv[p];q++){int d=divs[p][q];int i0=p/d-1;int M=Md[d];int*arr=Sd[d];long long T=0;
    for(int m=i0;m<M;m++) T+=arr[m];
    tot += -4LL*xp*T + 4LL*(M-i0);}
  return tot;
}
static inline void doflip(int p){
  int xp=x[p]; x[p]=-xp; int delta=-2*xp;
  for(int q=0;q<ndiv[p];q++){int d=divs[p][q];int i0=p/d-1;int M=Md[d];int*arr=Sd[d];
    for(int m=i0;m<M;m++) arr[m]+=delta;}
}
static void savebest(){
  FILE*f=fopen("cbest.txt","w");
  for(int i=1;i<=N;i++) fputc(x[i]==1?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void setbest(long long E){ if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));savebest();} }
int main(int argc,char**argv){
  double dur=atof(argv[1]); double T0=atof(argv[2]); double T1=atof(argv[3]); rs^= (unsigned long long)(atoll(argv[4])*2654435761ULL+1);
  setup();
  clock_t st=clock();
  /* load best if exists */
  int have=0;
  FILE*f=fopen("cbest.txt","r"); if(f){char b[800]; if(fscanf(f,"%799s",b)==1){for(int i=0;i<N;i++) bestx[i+1]= b[i]=='+'?1:-1; have=1;} fclose(f);}
  int cyc=0;
  while(1){
    if((double)(clock()-st)/CLOCKS_PER_SEC>dur) break;
    if(have && (cyc%4!=0)){ for(int i=1;i<=N;i++) x[i]=bestx[i]; int np=1+rnd(12); for(int k=0;k<np;k++) x[1+rnd(N)]*=-1; }
    else { for(int i=1;i<=N;i++) x[i]= (xr()&1)?1:-1; }
    long long E=energy(); setbest(E);
    long long iters=2000000;
    for(long long it=0; it<iters; ++it){
      if((it&65535)==0 && (double)(clock()-st)/CLOCKS_PER_SEC>dur) break;
      double T=T0*pow(T1/T0,(double)it/iters);
      int p=1+rnd(N);
      long long dE=flipdelta(p);
      if(dE<=0 || rndd()<exp(-(double)dE/T)){ doflip(p); E+=dE; if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));savebest();} }
    }
    /* quench: steepest descent passes */
    for(int pass=0;pass<3;pass++){
      int improved=0;
      for(int p=1;p<=N;p++){ long long dE=flipdelta(p); if(dE<0){doflip(p);E+=dE;improved=1;} }
      if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));savebest();}
      if(!improved) break;
    }
    have=1; cyc++;
  }
  printf("best %lld cycles %d\n",bestE,cyc);
  return 0;
}
