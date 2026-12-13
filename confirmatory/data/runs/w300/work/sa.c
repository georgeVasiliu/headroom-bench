#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static short At[N+1][N+1];
static int g[N+1], x[N+1], Adiag[N+1];
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline double rndd(){ return (rnd()>>11)*(1.0/9007199254740992.0);}
int main(int argc,char**argv){
  long iters = argc>1?atol(argv[1]):1000000;
  double T0 = argc>2?atof(argv[2]):200.0, T1=argc>3?atof(argv[3]):0.3;
  rs = argc>4?strtoull(argv[4],0,10):88172645463325252ULL;
  const char* init = argc>5?argv[5]:"best_mul.txt";
  const char* out = argc>6?argv[6]:"best_sa.txt";
  // build A
  static int A[N+1][N+1];
  memset(A,0,sizeof(A));
  for(int d=1;d<=N;d++){int M=N/d;
    for(int i=1;i<=M;i++)for(int j=1;j<=M;j++) A[i*d][j*d]+= M-(i>j?i:j)+1;
  }
  for(int i=1;i<=N;i++){Adiag[i]=A[i][i];for(int j=1;j<=N;j++) At[i][j]=(short)A[j][i];}
  // read init
  FILE*f=fopen(init,"rb"); char buf[100000]; size_t n=fread(buf,1,sizeof(buf)-1,f); fclose(f);
  int k=0;
  for(size_t i=0;i<n&&k<N;i++){ if(buf[i]=='+') x[++k]=1; else if(buf[i]=='-') x[++k]=-1; }
  if(k!=N){fprintf(stderr,"bad init %d\n",k);return 1;}
  long long E=0;
  for(int i=1;i<=N;i++){long long s=0;for(int j=1;j<=N;j++)s+=A[i][j]*x[j];g[i]=(int)s;E+=x[i]*s;}
  long long bestE=E; int bestx[N+1]; memcpy(bestx,x,sizeof(x));
  long long acc=0, imp=0;
  for(long it=0; it<iters; it++){
    double T=T0*pow(T1/T0,(double)it/(double)iters);
    int i=1+(int)(rndd()*N); if(i>N)i=N;
    int delta=-2*x[i];
    int dE = 2*delta*g[i] + 4*Adiag[i];
    if(dE<=0 || rndd() < exp(-(double)dE/T)){
      short* row=At[i];
      for(int j=1;j<=N;j++) g[j]+= row[j]*delta;
      x[i]+=delta; E+=dE; acc++;
      if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));imp++;
        FILE*fo=fopen(out,"wb"); for(int t=1;t<=N;t++) fputc(bestx[t]==1?'+':'-',fo); fputc('\n',fo); fclose(fo);
      }
    }
  }
  printf("E=%lld best=%lld acc=%lld imp=%lld\n",E,bestE,acc,imp);
  return 0;
}
