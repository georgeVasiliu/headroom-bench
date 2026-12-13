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
int main(int argc,char**argv){
  t0=now();
  double timelimit=argc>1?atof(argv[1]):20.0;
  rs^=(unsigned long long)(argc>2?atoi(argv[2]):12345)*2654435761ULL;
  for(int i=1;i<=N;i++){ndiv[i]=0;for(int d=1;d<=i;d++)if(i%d==0)divs[i][ndiv[i]++]=d;}
  for(int i=1;i<=N;i++){int c=0;for(int q=0;q<ndiv[i];q++){int dd=divs[i][q];c+=N/dd-i/dd+1;}C[i]=c;}
  const char*startf=(argc>3&&strcmp(argv[3],"-")!=0)?argv[3]:NULL;
  if(startf){FILE*f=fopen(startf,"r");if(!f){fprintf(stderr,"no start file\n");return 1;}int k=0,c;while((c=fgetc(f))!=EOF){if(c=='+')x[++k]=1;else if(c=='-')x[++k]=-1;}fclose(f);if(k!=N){fprintf(stderr,"bad start %d\n",k);return 1;}}
  else for(int i=1;i<=N;i++)x[i]=(__builtin_popcount(i)%2==0)?1:-1;
  initG();
  if(directE()!=E){fprintf(stderr,"MISMATCH\n");return 1;}
  bestE=E;memcpy(bestx,x,sizeof(x));save("best.txt");
  descend();
  fprintf(stderr,"after first descend E=%lld\n",E);
  static int curx[N+1];static long long curG[N+1];long long curE;
  memcpy(curx,x,sizeof(x));memcpy(curG,G,sizeof(G));curE=E;
  int fail=0;int PLATEAU=argc>5?atoi(argv[5]):0;
  double kickprob=atof(argc>4?argv[4]:"0.5"); // prob of guided kick
  while(now()-t0<timelimit){
    static int sx[N+1];static long long sG[N+1];long long sE=E;
    memcpy(sx,x,sizeof(x));memcpy(sG,G,sizeof(G));
    int k;
    if((double)(rnd()>>11)*(1.0/9007199254740992.0)<kickprob){
      // guided: flip one bit with smallest positive delta
      long long bd=0x7fffffffffffffffLL;int bi=1;
      for(int i=1;i<=N;i++){long long d=delta(i);if(d<bd){bd=d;bi=i;}}
      flip(bi);
    } else {
      k=1+rndi(2+ (fail>4? (fail>20?8:4):0));
      for(int j=0;j<k;j++){int i=1+rndi(N);flip(i);}
    }
    descend();
    if(E<curE+PLATEAU){curE=E;memcpy(curx,x,sizeof(x));memcpy(curG,G,sizeof(G));fail=0;}
    else{memcpy(x,sx,sizeof(x));memcpy(G,sG,sizeof(G));E=sE;fail++;}
    if(fail>60){ // restart: from best, or random
      if(rndi(2)){memcpy(x,bestx,sizeof(x));initG();}
      else{for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;initG();}
      descend();curE=E;memcpy(curx,x,sizeof(x));memcpy(curG,G,sizeof(G));fail=0;
    }
  }
  memcpy(x,bestx,sizeof(x));save("best.txt");
  fprintf(stderr,"best E=%lld score=%lld\n",bestE,(long long)(1000000000LL/bestE));
  return 0;
}
