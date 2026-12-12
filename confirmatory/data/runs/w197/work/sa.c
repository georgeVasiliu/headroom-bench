#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 650
static int L[N+1], off[N+1];
static int *S;           /* flattened prefix sums S_d(m) */
static int x[N+1];
static int ndiv[N+1]; static int *divs[N+1];
static long long E;

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void setup(void){
  int tot=0;
  for(int d=1;d<=N;d++){ L[d]=N/d; off[d]=tot; tot+=L[d]+1; }
  S=malloc(sizeof(int)*tot);
  for(int i=1;i<=N;i++) ndiv[i]=0;
  for(int d=1;d<=N;d++) for(int m=d;m<=N;m+=d) ndiv[m]++;
  for(int i=1;i<=N;i++){ divs[i]=malloc(sizeof(int)*ndiv[i]); ndiv[i]=0; }
  for(int d=1;d<=N;d++) for(int m=d;m<=N;m+=d) divs[m][ndiv[m]++]=d;
}

static void rebuild(void){
  E=0;
  for(int d=1;d<=N;d++){ int t=0; int b=off[d]; S[b]=0;
    for(int m=1;m<=L[d];m++){ t+=x[m*d]; S[b+m]=t; E+=(long long)t*t; } }
}

/* apply flip of x[i] with old value v ; returns delta and updates S */
static inline long long apply(int i,int v){
  long long delta=0;
  int *dv=divs[i]; int nd=ndiv[i];
  for(int q=0;q<nd;q++){ int d=dv[q]; int j=i/d; int b=off[d]; int lm=L[d];
    for(int m=j;m<=lm;m++){ int s=S[b+m]; int ns=s-2*v; delta+=(long long)ns*ns-(long long)s*s; S[b+m]=ns; } }
  return delta;
}

static void init_alt(void){ for(int i=1;i<=N;i++) x[i]=(i&1)?1:-1; }
static void init_rand(void){ for(int i=1;i<=N;i++) x[i]=rnd()&1?1:-1; }
static int liouville(int n){ int c=0,m=n,p=2; while(p*p<=m){ while(m%p==0){m/=p;c++;} p++; } if(m>1)c++; return (c&1)?-1:1; }
static void init_liou(void){ for(int i=1;i<=N;i++) x[i]=liouville(i); }

int main(int argc,char**argv){
  rs = argc>1? strtoull(argv[1],0,10)*2654435761ULL+88172645463325252ULL : 12345;
  if(!rs) rs=1;
  setup();
  int mode = argc>2? atoi(argv[2]) : 0;
  if(mode==0) init_alt(); else if(mode==1) init_rand(); else if(mode==2) init_liou();
  else { FILE*f=fopen(argv[7],"r"); int c,i=1; while(i<=N && (c=fgetc(f))!=EOF){ if(c=='+'){x[i++]=1;} else if(c=='-'){x[i++]=-1;} } fclose(f); }
  rebuild();
  fprintf(stderr,"init E=%lld\n",E);
  double T0 = argc>3? atof(argv[3]) : 50.0;
  double T1 = argc>4? atof(argv[4]) : 0.05;
  int sweeps = argc>5? atoi(argv[5]) : 2000;
  int order[N+1]; for(int i=1;i<=N;i++) order[i]=i;
  for(int i=N;i>1;i--){ int k=rnd()%i+1; int t=order[i]; order[i]=order[k]; order[k]=t; }
  long long best=E;
  for(int s=0;s<sweeps;s++){
    double T = T0*pow(T1/T0, (double)s/sweeps);
    /* shuffle order cheaply */
    for(int q=0;q<N;q++){ int k=rnd()%N+1; int t=order[q+1]; order[q+1]=order[k]; order[k]=t; }
    for(int q=1;q<=N;q++){
      int i=order[q]; int v=x[i];
      long long delta=apply(i,v);
      if(delta<=0 || rndd() < exp(-(double)delta/T)){ x[i]=-v; E+=delta; if(E<best) best=E; }
      else { apply(i,-v); }
    }
  }
  /* final greedy descent at T=0 */
  for(int r=0;r<200;r++){ int imp=0;
    for(int q=0;q<N;q++){ int k=rnd()%N+1; int t=order[q+1]; order[q+1]=order[k]; order[k]=t; }
    for(int q=1;q<=N;q++){ int i=order[q]; int v=x[i]; long long delta=apply(i,v);
      if(delta<0){ x[i]=-v; E+=delta; imp=1; } else apply(i,-v); }
    if(!imp) break; }
  if(E<best) best=E;
  printf("%lld\n",best);
  if(argc>6){ FILE*f=fopen(argv[6],"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
  return 0;
}
