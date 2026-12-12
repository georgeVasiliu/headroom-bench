#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+1];
static int C[N+1];
static long long G[N+1];
static long long E;
static int ndiv[N+1];
static int divs[N+1][40];
static double t0;
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}

static long long directE(void){
  long long e=0;
  for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(long long)t*t;}}
  return e;
}
static void initG(void){
  for(int i=1;i<=N;i++)G[i]=0;
  E=0;
  int arr[N+1];
  for(int d=1;d<=N;d++){
    int M=N/d;int t=0;
    for(int m=1;m<=M;m++){t+=x[d*m];arr[m]=t;E+=(long long)t*t;}
    long long run=0;
    for(int m=M;m>=1;m--){run+=arr[m];G[d*m]+=run;}
  }
}
static void flip(int i){
  long long delta=4*((long long)C[i]-(long long)x[i]*G[i]);
  x[i]=-x[i];
  E+=delta;
  int xn=x[i];long long dS=2*xn;
  for(int q=0;q<ndiv[i];q++){
    int d=divs[i][q];int t=i/d;int M=N/d;
    long long a=dS*(M-t+1);
    for(int s=1;s<=t;s++)G[d*s]+=a;
    for(int s=t+1;s<=M;s++)G[d*s]+=dS*(M-s+1);
  }
}
static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);
  fputc('\n',f);fclose(f);
}
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned long long)n);}

int main(int argc,char**argv){
  t0=now();
  double timelimit=argc>1?atof(argv[1]):20.0;
  int mode=argc>2?atoi(argv[2]):0; // 0=SA,1=greedy+kick
  rs^=(unsigned long long)(argc>3?atoi(argv[3]):12345)*2654435761ULL;
  // divisors and C
  for(int i=1;i<=N;i++){ndiv[i]=0;for(int d=1;d<=i;d++)if(i%d==0)divs[i][ndiv[i]++]=d;}
  for(int i=1;i<=N;i++){int c=0;for(int q=0;q<ndiv[i];q++){int d=divs[i][q];c+=N/d-i/d+1;}C[i]=c;}
  // read start from file argv[4] if given else thue-morse
  const char*startf=(argc>4&&strcmp(argv[4],"-")!=0)?argv[4]:NULL;
  if(startf){
    FILE*f=fopen(startf,"r");int k=0,c;
    while((c=fgetc(f))!=EOF){if(c=='+'){x[++k]=1;}else if(c=='-'){x[++k]=-1;}}
    fclose(f);
    if(k!=N){fprintf(stderr,"bad start %d\n",k);return 1;}
  } else {
    for(int i=1;i<=N;i++)x[i]=(__builtin_popcount(i)%2==0)?1:-1;
  }
  initG();
  long long Ed=directE();
  if(Ed!=E){fprintf(stderr,"MISMATCH %lld %lld\n",E,Ed);return 1;}
  long long bestE=E;static int bestx[N+1];memcpy(bestx,x,sizeof(x));
  save("cur.txt");
  // sanity: test flips vs direct
  for(int trial=0;trial<200;trial++){int i=1+rndi(N);flip(i);}
  Ed=directE();if(Ed!=E){fprintf(stderr,"MISMATCH2 %lld %lld\n",E,Ed);return 1;}
  fprintf(stderr,"init ok E=%lld\n",E);
  double T=atof(argc>5?argv[5]:"3.0");
  double Tmin=0.05;
  // stats
  while(now()-t0<timelimit){
    if(mode==0){
      // SA: one pass of proposals
      for(int rep=0;rep<100000 && now()-t0<timelimit;rep++){
        int i=1+rndi(N);
        long long delta=4*((long long)C[i]-(long long)x[i]*G[i]);
        if(delta<=0){flip(i);}
        else{
          double p=exp(-(double)delta/T);
          if((double)(rnd()>>11)*(1.0/9007199254740992.0)<p){flip(i);}
        }
        if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));save("best.txt");}
      }
      T*=0.9; if(T<Tmin)T=3.0;
    } else {
      // greedy descent to local opt then random kick
      int improved=1;
      while(improved&&now()-t0<timelimit){
        improved=0;
        long long bd=0;int bi=-1;
        for(int i=1;i<=N;i++){long long delta=4*((long long)C[i]-(long long)x[i]*G[i]);if(delta<bd){bd=delta;bi=i;}}
        if(bi>0){flip(bi);improved=1;if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));save("best.txt");}}
      }
      // kick
      for(int k=0;k<1+rndi(6);k++){int i=1+rndi(N);flip(i);}
    }
  }
  save("best.txt");
  fprintf(stderr,"best E=%lld score=%lld\n",bestE,(long long)(1000000000LL/bestE));
  return 0;
}
