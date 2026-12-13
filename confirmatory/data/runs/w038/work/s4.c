#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
#define W (N+1)
static unsigned short *A;
static int cnt[N+1],Adiag[N+1];
static signed char x[N+1];
static long long dlt[N+1];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd01(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static inline int rndint(int n){return (int)(rnd()%(unsigned)n);}
static long long E;
static int Ld[N+1],off[N+1],Sarr[8000],Tarr[8000];
static int divs[N+1][32],ndiv[N+1];
static long long fullE(void){long long e=0;for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(long long)t*t;}}return e;}
static void initTab(void){
  int tot=1;
  for(int d=1;d<=N;d++){Ld[d]=N/d;off[d]=tot;tot+=Ld[d]+1;}
  for(int i=1;i<=N;i++){ndiv[i]=0;for(int d=1;d<=i;d++)if(i%d==0)divs[i][ndiv[i]++]=d;}
  A=malloc(sizeof(unsigned short)*W*W);
  for(int i=1;i<=N;i++){
    int c=0; for(int t=0;t<ndiv[i];t++){int d=divs[i][t];c+=Ld[d]-i/d+1;} cnt[i]=c;
    Adiag[i]=c;
  }
  for(int i=1;i<=N;i++){
    A[i*W+i]=cnt[i];
    for(int j=i+1;j<=N;j++){
      int g=1;for(int t=0;t<ndiv[i];t++){int d=divs[i][t];if(j%d==0)g=d;}
      int s=0;for(int t=0;t<ndiv[g];t++){int d=divs[g][t];s+=Ld[d]-j/d+1;}
      A[i*W+j]=s;A[j*W+i]=s;
    }
  }
}
/* recompute deltas from scratch */
static void recompute(void){
  for(int d=1;d<=N;d++){int t=0,o=off[d];
    for(int m=1;m<=Ld[d];m++){t+=x[m*d];Sarr[o+m]=t;}
    t=0;for(int m=Ld[d];m>=1;m--){t+=Sarr[o+m];Tarr[o+m]=t;}}
  for(int i=1;i<=N;i++){long long P=0;for(int t=0;t<ndiv[i];t++){int d=divs[i][t];P+=Tarr[off[d]+i/d];}
    dlt[i]=4LL*(cnt[i]-(long long)x[i]*P);}
  E=fullE();
}
static inline void flip(int i){
  int v=x[i];
  unsigned short *Ar=&A[i*W];
  long long old=dlt[i];
  E+=old;
  /* update deltas */
  for(int j=1;j<=N;j++) if(j!=i) dlt[j]+=8LL*v*x[j]*Ar[j];
  dlt[i]=8LL*cnt[i]-old-8LL*Adiag[i];
  x[i]=-v;
}
static char best[N+1]; static long long bestE=1LL<<60;
static const char*outp="/work/s4out.txt";
static void savebest(void){FILE*f=fopen(outp,"w");for(int i=1;i<=N;i++)fputc(best[i]==1?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
  initTab();
  rs=(argc>1?strtoull(argv[1],0,10):1)*6364136223846793005ULL+1442695040888963407ULL;
  double t_end=argc>2?atof(argv[2]):20.0;
  int tenure0=argc>3?atoi(argv[3]):10;
  int tenureR=argc>4?atoi(argv[4]):10;
  if(argc>5)outp=argv[5];
  const char*initf=argc>6?argv[6]:0;
  clock_t c0=clock();
  if(initf){FILE*f=fopen(initf,"r");int c,i=1;while((c=fgetc(f))!=EOF&&i<=N){if(c=='+')x[i++]=1;else if(c=='-')x[i++]=-1;}fclose(f);for(;i<=N;i++)x[i]=1;}
  else for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;
  recompute();
  /* sanity check of incremental scheme */
  {long long Esave=E; signed char xs[N+1]; memcpy(xs,x,sizeof(x));
   for(int t=0;t<2000;t++){int i=1+rndint(N);flip(i);}
   long long f=fullE(); long long ds[N+1]; memcpy(ds,dlt,sizeof(dlt));
   if(f!=E){printf("E MISMATCH %lld vs %lld\n",E,f);return 1;}
   recompute();
   for(int i=1;i<=N;i++)if(ds[i]!=dlt[i]){printf("DLT MISMATCH at %d: %lld vs %lld\n",i,ds[i],dlt[i]);return 1;}
   memcpy(x,xs,sizeof(x));recompute();
   printf("scheme OK E0=%lld\n",E);fflush(stdout);}
  bestE=E;memcpy(best,x,sizeof(x));savebest();
  int *tabu=calloc(N+1,sizeof(int));
  long long it=0,lastimp=0;
  while(1){
    if((it&255)==0){double el=(double)(clock()-c0)/CLOCKS_PER_SEC;if(el>t_end)break;}
    long long bd=1LL<<60;int bi=-1;
    for(int i=1;i<=N;i++){
      long long d=dlt[i];
      if(tabu[i]>it){ if(E+d<bestE && d<bd){bd=d;bi=i;} }
      else if(d<bd){bd=d;bi=i;}
    }
    if(bi<0)bi=1+rndint(N);
    flip(bi);
    tabu[bi]=it+tenure0+rndint(tenureR+1);
    if(E<bestE){bestE=E;memcpy(best,x,sizeof(x));savebest();lastimp=it;
      printf("it=%lld E=%lld t=%.1f\n",it,bestE,(double)(clock()-c0)/CLOCKS_PER_SEC);fflush(stdout);}
    it++;
    if(it-lastimp>200000){ /* restart from best with perturbation */
      memcpy(x,best,sizeof(x));recompute();memset(tabu,0,sizeof(int)*(N+1));
      for(int t=0;t<20;t++)flip(1+rndint(N));
      lastimp=it;
    }
  }
  printf("FINAL %lld iters=%lld\n",bestE,it);
  return 0;
}
