#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static short At[N+1][N+1];
static int g[N+1], x[N+1], Adiag[N+1];
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline double rndd(){ return (rnd()>>11)*(1.0/9007199254740992.0);}
static int A[N+1][N+1];
static long long Eglob; static int bestx[N+1]; static const char* outp;
static void save(long long E){
  Eglob=E; memcpy(bestx,x,sizeof(x));
  FILE*fo=fopen(outp,"wb"); for(int t=1;t<=N;t++) fputc(bestx[t]==1?'+':'-',fo); fputc('\n',fo); fclose(fo);
}
static void setg(int*xv,int*gv){ for(int i=1;i<=N;i++){int s=0; for(int j=1;j<=N;j++) s+=A[i][j]*xv[j]; gv[i]=s;} }
int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  double T0 = argc>2?atof(argv[2]):200.0, T1=argc>3?atof(argv[3]):0.3;
  rs = argc>4?strtoull(argv[4],0,10):88172645463325252ULL;
  const char* init = argc>5?argv[5]:"best_mul.txt";
  outp = argc>6?argv[6]:"best_sa.txt";
  memset(A,0,sizeof(A));
  for(int d=1;d<=N;d++){int M=N/d;
    for(int i=1;i<=M;i++)for(int j=1;j<=M;j++) A[i*d][j*d]+= M-(i>j?i:j)+1;
  }
  for(int i=1;i<=N;i++){Adiag[i]=A[i][i];for(int j=1;j<=N;j++) At[i][j]=(short)A[j][i];}
  FILE*f=fopen(init,"rb"); char buf[100000]; size_t n=fread(buf,1,sizeof(buf)-1,f); fclose(f);
  int k=0;
  for(size_t i=0;i<n&&k<N;i++){ if(buf[i]=='+') x[++k]=1; else if(buf[i]=='-') x[++k]=-1; }
  setg(x,g); long long E=0; for(int i=1;i<=N;i++)E+=x[i]*g[i];
  save(E);
  clock_t start=clock(); long long iters=0,acc=0;
  double T=T0;
  for(;;){
    if((iters&0xFFFFF)==0){ double el=(double)(clock()-start)/CLOCKS_PER_SEC; if(el>tlimit) break;
      T = T0*pow(T1/T0, el/tlimit); }
    int i=1+(int)(rndd()*N); if(i>N)i=N;
    int delta=-2*x[i];
    int dE = 2*delta*g[i] + 4*Adiag[i];
    if(dE<=0 || rndd() < exp(-(double)dE/T)){
      short* row=At[i];
      for(int j=1;j<=N;j++) g[j]+= row[j]*delta;
      x[i]+=delta; E+=dE; acc++;
      if(E<Eglob) save(E);
    }
    iters++;
  }
  printf("final E=%lld best=%lld iters=%lld acc=%lld\n",E,Eglob,iters,acc);
  return 0;
}
