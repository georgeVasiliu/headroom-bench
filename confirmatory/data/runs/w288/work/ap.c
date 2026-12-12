#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 650
#define MAXTOT 6000
#define MAXDIV 30

static int M[N+1], off[N+1];
static int P[MAXTOT], V[MAXTOT];   /* P prefix sums, V suffix sums of P */
static int x[N+1];
static int A[N+1], B[N+1];
static int ndiv[N+1], divs[N+1][MAXDIV];
static long long E;
static int bestx[N+1];
static long long bestE;
static int order[N+1];

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}

static void setup(){
  int d,p,tot=0;
  for(d=1;d<=N;d++){M[d]=N/d;off[d]=tot;tot+=M[d]+2;}
  for(p=1;p<=N;p++)ndiv[p]=0;
  for(d=1;d<=N;d++)for(p=d;p<=N;p+=d)divs[p][ndiv[p]++]=d;
  for(p=1;p<=N;p++){int b=0,i;for(i=0;i<ndiv[p];i++){int dd=divs[p][i];b+=M[dd]-p/dd+1;}B[p]=b;}
  for(p=1;p<=N;p++)order[p]=p;
}

static void recompute(){
  int d,p,m,i;
  long long e=0;
  for(d=1;d<=N;d++){
    int base=off[d],Md=M[d],s=0;
    for(m=1;m<=Md;m++){s+=x[m*d];P[base+m]=s;}
    V[base+Md+1]=0;
    for(m=Md;m>=1;m--){V[base+m]=V[base+m+1]+P[base+m];e+=(long long)P[base+m]*P[base+m];}
  }
  E=e;
  for(p=1;p<=N;p++){
    int a=0;
    for(i=0;i<ndiv[p];i++){int dd=divs[p][i];a+=V[off[dd]+p/dd];}
    A[p]=a;
  }
}

static void applyflip(int p){
  int i,m;
  int xo=x[p];
  E += (long long)(-4*xo*A[p] + 4*B[p]);
  x[p]=-xo;
  for(i=0;i<ndiv[p];i++){
    int dd=divs[p][i];
    int j=p/dd, base=off[dd], Md=M[dd],s=0;
    for(m=1;m<=Md;m++){s+=x[m*dd];P[base+m]=s;}
    V[base+Md+1]=0;
    for(m=Md;m>=1;m--)V[base+m]=V[base+m+1]+P[base+m];
  }
  for(i=1;i<=N;i++){
    int a=0,q;
    for(q=0;q<ndiv[i];q++){int dd=divs[i][q];a+=V[off[dd]+i/dd];}
    A[i]=a;
  }
}

static void shuffle(){
  int i;
  for(i=1;i<=N;i++)order[i]=i;
  for(i=N;i>1;i--){int j=1+rnd(i);int tmp=order[i];order[i]=order[j];order[j]=tmp;}
}

static void descend(){
  int improved=1,idx;
  while(improved){
    improved=0;
    shuffle();
    for(idx=1;idx<=N;idx++){
      int p=order[idx];
      int de=-4*x[p]*A[p]+4*B[p];
      if(de<0){applyflip(p);improved=1;}
    }
  }
}

int main(int argc,char**argv){
  unsigned long long seed = (argc>1)?strtoull(argv[1],0,10):12345ULL;
  double tlim = (argc>2)?atof(argv[2]):5.0;
  int pertmax = (argc>3)?atoi(argv[3]):15;
  int p,i;
  rs = seed*2862933555777941757ULL+3037000493ULL;
  if(!rs)rs=12345;
  for(i=0;i<20;i++)xr();
  setup();
  for(p=1;p<=N;p++)x[p]= (rnd(2))?1:-1;
  recompute();
  descend();
  { long long chk; recompute(); chk=E; if(chk!=E){} }
  bestE=E; memcpy(bestx,x,sizeof(x));
  clock_t t0=clock();
  long long iters=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
    iters++;
    memcpy(x,bestx,sizeof(x));
    int k=1+rnd(pertmax);
    for(i=0;i<k;i++){int q=1+rnd(N);x[q]=-x[q];}
    recompute();
    descend();
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));fprintf(stderr,"seed %llu iter %lld bestE %lld\n",seed,iters,bestE);}
  }
  printf("%lld\n",bestE);
  for(p=1;p<=N;p++)putchar(bestx[p]>0?'+':'-');
  putchar('\n');
  fprintf(stderr,"iters %lld\n",iters);
  return 0;
}
