#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

#define N 650
static int32_t Qc[N*N];   /* Qc[i*N+j] = Q_{i,j} (symmetric) */
static int32_t Dg[N];
static int32_t g[N];
static int8_t  x[N];
static int64_t E, bestE;
static int8_t  bestx[N];
static char bestfile[256];
static uint64_t rs;
static int32_t divs[N+1][64]; static int ndiv[N+1];

static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static int igcd(int a,int b){ while(b){int t=a%b;a=b;b=t;} return a; }

static void buildQ(void){
  int i,j,d,m;
  static int32_t sigma[N+1], S1[N+1];
  for(i=0;i<=N;i++){ sigma[i]=0; S1[i]=0; ndiv[i]=0; }
  for(d=1; d<=N; d++){
    int L=N/d;
    for(m=d; m<=N; m+=d){ sigma[m]+=d; S1[m]+= L+1; divs[m][ndiv[m]++]=d; }
  }
  for(i=1;i<=N;i++) for(j=1;j<=N;j++){
    int gg=igcd(i,j);
    int mx = i>j?i:j;
    Qc[(i-1)*N+(j-1)] = S1[gg] - (mx/gg)*sigma[gg];
  }
  for(i=1;i<=N;i++) Dg[i-1]=Qc[(i-1)*N+(i-1)];
}

static void init_state(void){
  int i,j; int64_t e=0;
  for(i=0;i<N;i++) g[i]=0;
  for(i=0;i<N;i++){
    int32_t *row=Qc+i*N; int xi=x[i];
    if(xi>0){ for(j=0;j<N;j++) g[j]+=row[j]; }
    else    { for(j=0;j<N;j++) g[j]-=row[j]; }
  }
  for(i=0;i<N;i++) e += (int64_t)x[i]*g[i];
  E=e;
}

static void savebest(void){
  if(E<=0) fprintf(stderr,"!!! savebest called with E=%lld bestE=%lld\n",(long long)E,(long long)bestE);
  if(E<bestE){ bestE=E; memcpy(bestx,x,N);
    FILE*f=fopen(bestfile,"w");
    for(int i=0;i<N;i++) fputc(x[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
  }
}

static inline void flip(int i){
  int32_t *row=Qc+i*N; int j;
  if(x[i]>0){ for(j=0;j<N;j++) g[j]-=2*row[j]; }
  else      { for(j=0;j<N;j++) g[j]+=2*row[j]; }
  x[i]=-x[i];
}

static void descend(void){
  int any=1;
  while(any){
    any=0;
    for(int i=0;i<N;i++){
      int64_t delta = -4LL*x[i]*g[i] + 4LL*Dg[i];
      if(delta<0){ E+=delta; flip(i); any=1; }
    }
  }
  if(E<bestE) savebest();
}

static void sa(long iters,double T0,double T1){
  double fac=pow(T1/T0,1.0/(double)iters), T=T0;
  for(long it=0; it<iters; it++){
    int i=(int)(rnd()%(uint64_t)N);
    int64_t delta = -4LL*x[i]*g[i] + 4LL*Dg[i];
    if(delta<=0 || rndd() < exp(-(double)delta/T)){
      E+=delta; flip(i);
      if(E<bestE) savebest();
    }
    T*=fac;
  }
}

static void loadfile(const char*p){
  FILE*f=fopen(p,"r"); int c,k=0;
  if(!f) return;
  while((c=fgetc(f))!=EOF && k<N){ if(c=='+'){x[k++]=1;} else if(c=='-'){x[k++]=-1;} }
  fclose(f);
}

int main(int argc,char**argv){
  /* args: seed mode(file or '-') timelimit T0 T1 iters per-run  */
  unsigned long seed = argc>1?strtoul(argv[1],0,10):12345;
  const char*startf = argc>2?argv[2]:"-";
  double tlimit = argc>3?atof(argv[3]):30.0;
  double T0 = argc>4?atof(argv[4]):300.0;
  double T1 = argc>5?atof(argv[5]):2.0;
  long iters = argc>6?atol(argv[6]):200000;
  int diag = argc>7?atoi(argv[7]):0;
  rs = seed*2654435761ULL + 88172645463325252ULL; if(!rs) rs=12345;
  snprintf(bestfile,sizeof(bestfile),"/work/best_%lu.txt",seed);
  buildQ();
  bestE = (int64_t)1<<62;
  if(strcmp(startf,"-")!=0) loadfile(startf);
  else { for(int i=0;i<N;i++) x[i]= (rnd()&1)?1:-1; }

  if(diag){
    init_state();
    printf("start E=%lld\n",(long long)E);
    /* delta magnitude distribution */
    long cnt[14]={0}; 
    for(int t=0;t<20000;t++){
      int i=(int)(rnd()%N);
      int64_t d = -4LL*x[i]*g[i]+4LL*Dg[i]; if(d<0)d=-d;
      int b=0; while(b<13 && d>= (1LL<<(b+1))) b++;
      cnt[b]++;
    }
    for(int b=0;b<14;b++) printf("|delta| in [%lld,%lld): %ld\n",1LL<<b,(1LL<<(b+1)),cnt[b]);
    descend(); printf("after descend E=%lld\n",(long long)E);
    savebest();
    return 0;
  }

  clock_t t0=clock();
  init_state();
  descend();
  bestE=(int64_t)1<<62; savebest();   /* force init of bestx */
  long runs=0;
  while(1){
    double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit) break;
    /* perturb from best */
    memcpy(x,bestx,N);
    if(rnd()%2){
      int k = 2 + (int)(rnd()%12);
      for(int t=0;t<k;t++){ int i=(int)(rnd()%N); x[i]=-x[i]; }
    } else {
      int p = 2 + (int)(rnd()%60);
      for(int m=p;m<=N;m+=p) x[m-1]=-x[m-1];
      if(rnd()%3==0){ int k=1+(int)(rnd()%4); for(int t=0;t<k;t++){int i=(int)(rnd()%N); x[i]=-x[i];} }
    }
    init_state();
    descend();
    sa(iters,T0,T1);
    descend();
    runs++;
    if(runs<=6 || runs%1000==0) fprintf(stderr,"run %ld E=%lld bestE=%lld\n",runs,(long long)E,(long long)bestE);
    if(runs%20==0) fprintf(stderr,"run %ld elapsed %.1f bestE=%lld\n",runs,el,(long long)bestE);
  }
  fprintf(stderr,"done runs=%ld bestE=%lld\n",runs,(long long)bestE);
  printf("%lld\n",(long long)bestE);
  return 0;
}
