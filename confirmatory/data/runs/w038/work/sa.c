#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int Ld[N+1];
static int off[N+1];
static int Sarr[8000], Tarr[8000];
static int cnt[N+1];
static int divs[N+1][32]; static int ndiv[N+1];
static signed char x[N+1];
static long long E;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd01(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static inline int rndint(int n){return (int)(rnd()%(unsigned)n);}

static void init(void){
  int tot=1;
  for(int d=1;d<=N;d++){Ld[d]=N/d;off[d]=tot;tot+=Ld[d]+1;}
  for(int i=1;i<=N;i++){ndiv[i]=0;for(int d=1;d<=i;d++)if(i%d==0)divs[i][ndiv[i]++]=d;}
  for(int i=1;i<=N;i++){int c=0;for(int t=0;t<ndiv[i];t++){int d=divs[i][t];c+=Ld[d]-i/d+1;}cnt[i]=c;}
}

static long long fullE(void){
  long long e=0;
  for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(long long)t*t;}}
  return e;
}

static void buildS(void){
  for(int d=1;d<=N;d++){
    int t=0,o=off[d];
    for(int m=1;m<=Ld[d];m++){t+=x[m*d];Sarr[o+m]=t;}
    t=0;
    for(int m=Ld[d];m>=1;m--){t+=Sarr[o+m];Tarr[o+m]=t;}
  }
}

static inline long long delta_of(int i){
  long long P=0;
  for(int t=0;t<ndiv[i];t++){int d=divs[i][t];P+=Tarr[off[d]+i/d];}
  return 4LL*(cnt[i]-(long long)x[i]*P);
}

static inline void doflip(int i){
  int v=x[i];
  for(int t=0;t<ndiv[i];t++){
    int d=divs[i][t],k=i/d,o=off[d],c=Ld[d]-k+1;
    for(int m=k;m<=Ld[d];m++)Sarr[o+m]-=2*v;
    for(int j=1;j<=k;j++)Tarr[o+j]-=2*v*c;
  }
  x[i]=-v;
}

static char best[N+1];
static long long bestE=1LL<<60;

static void savebest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++)fputc(best[i]==1?'+':'-',f);
  fputc('\n',f);fclose(f);
}

int main(int argc,char**argv){
  init();
  unsigned long long seed = argc>1?strtoull(argv[1],0,10):12345;
  rs=seed*6364136223846793005ULL+1442695040888963407ULL;
  double t_end = argc>2?atof(argv[2]):20.0;
  double T0 = argc>3?atof(argv[3]):300.0;
  double T1 = argc>4?atof(argv[4]):1.0;
  clock_t c0=clock();
  long long iters=0;
  // init random
  for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;
  buildS(); E=fullE();
  // greedy descent to local opt
  int improved=1;
  while(improved){
    improved=0;
    for(int i=1;i<=N;i++){long long dd=delta_of(i); if(dd<0){E+=dd;doflip(i);improved=1;}}
  }
  if(E<bestE){bestE=E;memcpy(best,x,sizeof(x));savebest("/work/best.txt");}
  double T=T0;
  while(1){
    double el=(double)(clock()-c0)/CLOCKS_PER_SEC;
    if(el>t_end)break;
    // geometric cooling over t_end
    T = T0*pow(T1/T0, el/t_end);
    int i=1+rndint(N);
    long long dd=delta_of(i);
    if(dd<=0 || rnd01()<exp(-(double)dd/T)){
      E+=dd;doflip(i);
      if(E<bestE){bestE=E;memcpy(best,x,sizeof(x));savebest("/work/best.txt");
        printf("it=%lld t=%.2f E=%lld\n",iters,el,bestE);fflush(stdout);}
    }
    iters++;
  }
  printf("done iters=%lld bestE=%lld\n",iters,bestE);
  // final greedy polish of best
  memcpy(x,best,sizeof(x));buildS();E=fullE();
  improved=1;
  while(improved){improved=0;for(int i=1;i<=N;i++){long long dd=delta_of(i);if(dd<0){E+=dd;doflip(i);improved=1;}}}
  if(E<bestE){bestE=E;memcpy(best,x,sizeof(x));savebest("/work/best.txt");}
  printf("polished bestE=%lld\n",bestE);
  return 0;
}
