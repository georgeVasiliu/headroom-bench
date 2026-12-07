import subprocess, sys, os
D = os.path.dirname(os.path.abspath(__file__))
SRC = r'''
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <string.h>
#define N 650
static int W[N+1][N+1]; static int x[N+1], h[N+1], bx[N+1], gx[N+1];
static unsigned long long s[2];
static inline unsigned long long rnd(void){unsigned long long a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static inline double urnd(void){return (rnd()>>11)*(1.0/9007199254740992.0);}
static long long energy(int*y){long long E=0;for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=y[i];E+=(long long)t*t;}}return E;}
static void fields(void){for(int i=1;i<=N;i++){int a=0;for(int j=1;j<=N;j++)a+=W[i][j]*x[j];h[i]=a;}}
static void save(const char*p,int*y){FILE*f=fopen(p,"w");for(int i=1;i<=N;i++)fputc(y[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
  double tlim=atof(argv[1]); long sweeps=atol(argv[2]); double T0=atof(argv[3]),T1=atof(argv[4]);
  int mode=atoi(argv[5]); unsigned long long seed=atoll(argv[6]); const char*path=argv[7];
  s[0]=seed*0x9E3779B97F4A7C15ULL+1;s[1]=seed^0xD1B54A32D192ED03ULL;for(int i=0;i<20;i++)rnd();
  for(int d=1;d<=N;d++)for(int i=d;i<=N;i+=d)for(int j=d;j<=N;j+=d){int mx=i>j?i:j;W[i][j]+=N/d-mx/d+1;}
  long long gE=1LL<<60;
  {FILE*f=fopen(path,"r");if(f){int c,k=0;while((c=fgetc(f))!=EOF){if(c=='+'||c=='-'){if(k<N)gx[++k]=c=='+'?1:-1;}}fclose(f);if(k==N)gE=energy(gx);}}
  printf("start global E=%lld\n",gE);
  int run=0;
  while((double)clock()/CLOCKS_PER_SEC<tlim){
    int fromBest=(mode==1)||(mode==2&&(run&1));
    if(fromBest){memcpy(x,gx,sizeof(x));}
    else {for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;}
    double t0=fromBest?T0*0.35:T0;
    fields(); long long E=0;for(int i=1;i<=N;i++)E+=x[i]*h[i];
    long long bE=E;memcpy(bx,x,sizeof(x));
    double T=t0,fac=pow(T1/t0,1.0/sweeps);
    for(long sw=0;sw<sweeps;sw++){
      for(int k=0;k<N;k++){
        int i=1+(int)(rnd()%N);
        int dE=4*W[i][i]-4*x[i]*h[i];
        if(dE<=0||urnd()<exp(-dE/T)){
          int c=2*x[i];int*w=W[i];for(int j=1;j<=N;j++)h[j]-=c*w[j];
          x[i]=-x[i];E+=dE;
          if(E<bE){bE=E;memcpy(bx,x,sizeof(x));}
        }
      }
      T*=fac;
    }
    /* greedy descent from best */
    memcpy(x,bx,sizeof(x));fields();E=bE;
    for(int imp=1;imp;){imp=0;for(int i=1;i<=N;i++){int dE=4*W[i][i]-4*x[i]*h[i];if(dE<0){int c=2*x[i];for(int j=1;j<=N;j++)h[j]-=c*W[i][j];x[i]=-x[i];E+=dE;imp=1;}}}
    long long chk=energy(x);
    printf("run %d from %d E=%lld chk=%lld t=%.1f\n",run,fromBest,E,chk,(double)clock()/CLOCKS_PER_SEC);
    if(chk<gE){gE=chk;memcpy(gx,x,sizeof(x));save(path,gx);printf("  saved %lld\n",gE);}
    fflush(stdout);
    run++;
  }
  printf("final global E=%lld\n",gE);
  return 0;
}
'''
open(os.path.join(D, 'sa.c'), 'w').write(SRC)
r = subprocess.run(['gcc', '-O2', '-march=native', '-o', os.path.join(D, 'sa'), os.path.join(D, 'sa.c'), '-lm'], capture_output=True, text=True)
print(r.stdout, r.stderr)
if r.returncode == 0:
    a = sys.argv[1:]
    subprocess.run([os.path.join(D, 'sa')] + a + [os.path.join(D, 'solution.txt')])
