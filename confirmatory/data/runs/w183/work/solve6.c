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
static short A[N+1][N+1];
static double t0;
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static long long directE(void){long long e=0;for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(long long)t*t;}}return e;}
static void initG(void){
  for(int i=1;i<=N;i++)G[i]=0;
  E=0;int arr[N+1];
  for(int d=1;d<=N;d++){
    int M=N/d;int t=0;
    for(int m=1;m<=M;m++){t+=x[d*m];arr[m]=t;E+=(long long)t*t;}
    long long run=0;
    for(int m=M;m>=1;m--){run+=arr[m];G[d*m]+=run;}
  }
}
static inline long long delta(int i){return 4*((long long)C[i]-(long long)x[i]*G[i]);}
static void flip(int i){
  long long d=delta(i);
  x[i]=-x[i];E+=d;
  long long dS=2*(long long)x[i];
  for(int q=0;q<ndiv[i];q++){
    int dd=divs[i][q];int t=i/dd;int M=N/dd;
    long long a=dS*(M-t+1);
    for(int s=1;s<=t;s++)G[dd*s]+=a;
    for(int s=t+1;s<=M;s++)G[dd*s]+=dS*(M-s+1);
  }
}
static void save(const char*fn){FILE*f=fopen(fn,"w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned long long)n);}
static long long bestE;static int bestx[N+1];
static void updbest(void){if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));save("best.txt");}}
static void descend(void){
  for(;;){
    long long bd=0;int bi=-1;
    for(int i=1;i<=N;i++){long long d=delta(i);if(d<bd){bd=d;bi=i;}}
    if(bi<0)break;
    flip(bi);updbest();
  }
}
static long long u[N+1];
static int twoflip(void){ // find best negative 2-flip move, apply if exists; return 1 if applied
  for(int i=1;i<=N;i++)u[i]=delta(i);
  long long bd=0;int bi=-1,bj=-1;
  for(int i=1;i<=N;i++){
    long long di=u[i];int si=x[i];
    const short*Ai=A[i];
    for(int j=i+1;j<=N;j++){
      long long d2=di+u[j]+8LL*Ai[j]*si*x[j];
      if(d2<bd){bd=d2;bi=i;bj=j;}
    }
  }
  if(bi<0)return 0;
  flip(bi);flip(bj);updbest();
  return 1;
}
int main(int argc,char**argv){
  t0=now();
  double timelimit=argc>1?atof(argv[1]):20.0;
  rs^=(unsigned long long)(argc>2?atoi(argv[2]):12345)*2654435761ULL;
  for(int i=1;i<=N;i++){ndiv[i]=0;for(int d=1;d<=i;d++)if(i%d==0)divs[i][ndiv[i]++]=d;}
  for(int i=1;i<=N;i++){int c=0;for(int q=0;q<ndiv[i];q++){int dd=divs[i][q];c+=N/dd-i/dd+1;}C[i]=c;}
  memset(A,0,sizeof(A));
  for(int d=1;d<=N;d++){int M=N/d;for(int a=1;a<=M;a++)for(int b=1;b<=M;b++)A[d*a][d*b]+=M-(a>b?a:b)+1;}
  const char*startf=(argc>3&&strcmp(argv[3],"-")!=0)?argv[3]:NULL;
  if(startf){FILE*f=fopen(startf,"r");if(!f){fprintf(stderr,"no start file\n");return 1;}int k=0,c;while((c=fgetc(f))!=EOF){if(c=='+')x[++k]=1;else if(c=='-')x[++k]=-1;}fclose(f);if(k!=N){fprintf(stderr,"bad start %d\n",k);return 1;}}
  else for(int i=1;i<=N;i++)x[i]=(__builtin_popcount(i)%2==0)?1:-1;
  initG();
  if(directE()!=E){fprintf(stderr,"MISMATCH\n");return 1;}
  // verify A matches
  {long long s=0;for(int i=1;i<=N;i++)for(int j=1;j<=N;j++)s+=A[i][j]*x[i]*x[j];if(s!=E){fprintf(stderr,"A mismatch %lld %lld\n",s,E);return 1;}}
  bestE=E;memcpy(bestx,x,sizeof(x));save("best.txt");
  int use2=argc>4?atoi(argv[4]):1;
  int kmin=argc>5?atoi(argv[5]):1;
  int kmax=argc>6?atoi(argv[6]):2;
  long long slack=argc>7?atoi(argv[7]):0;
  int failreset=argc>8?atoi(argv[8]):80;
  descend();
  if(use2)while(twoflip())descend();
  fprintf(stderr,"first local opt E=%lld\n",E);
  static int sx[N+1];static long long sG[N+1];
  long long curE=E;int fail=0;
  double lastlog=0;
  while(now()-t0<timelimit){
    memcpy(sx,x,sizeof(x));memcpy(sG,G,sizeof(G));long long sE=E;
    int k=kmin+rndi(kmax-kmin+1+(fail>3?kmax:0));
    for(int j=0;j<k;j++)flip(1+rndi(N));
    descend();
    if(use2){int cnt=0;while(twoflip()&&cnt<20){descend();cnt++;}}
    if(E<=curE+slack){curE=E;fail=0;}
    else{memcpy(x,sx,sizeof(x));memcpy(G,sG,sizeof(G));E=sE;fail++;}
    if(fail>failreset){
      if(rndi(3)){memcpy(x,bestx,sizeof(x));initG();}
      else{for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;initG();}
      descend();if(use2)while(twoflip())descend();
      curE=E;fail=0;
    }
    if(now()-t0-lastlog>2.0){lastlog=now()-t0;fprintf(stderr,"t=%.1f best=%lld E=%lld\n",lastlog,bestE,E);}
  }
  memcpy(x,bestx,sizeof(x));save("best.txt");
  fprintf(stderr,"best E=%lld score=%lld\n",bestE,(long long)(1000000000LL/bestE));
  return 0;
}
