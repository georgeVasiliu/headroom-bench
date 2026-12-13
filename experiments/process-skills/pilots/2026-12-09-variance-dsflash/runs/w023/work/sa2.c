#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define N 650
static int x[N+1];
static short S[N+1][N+1];
static int L[N+1];
static int divs[N+1][32];
static int ndiv[N+1];

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd01(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void build(void){
  for(int d=1;d<=N;d++){
    L[d]=N/d; int t=0;
    for(int m=1;m<=L[d];m++){ t+=x[m*d]; S[d][m]=(short)t; }
  }
}
static void builddiv(void){
  for(int i=1;i<=N;i++){ ndiv[i]=0; for(int d=1;d<=i;d++) if(i%d==0) divs[i][ndiv[i]++]=d; }
}
static long long calcE(void){
  long long e=0;
  for(int d=1;d<=N;d++) for(int m=1;m<=L[d];m++) e+=(long long)S[d][m]*S[d][m];
  return e;
}
static inline long long deltaflip(int i,int dx){
  long long de=0;
  for(int q=0;q<ndiv[i];q++){
    int d=divs[i][q];
    for(int k=i;k<=N;k+=d){ int t=S[d][k/d]; int u=t+dx; de += (long long)u*u-(long long)t*t; }
  }
  return de;
}
static inline void applyflip(int i,int dx){
  x[i]+=dx;
  for(int q=0;q<ndiv[i];q++){
    int d=divs[i][q];
    for(int k=i;k<=N;k+=d){ S[d][k/d]=(short)(S[d][k/d]+dx); }
  }
}
static long long E;
static long long bestE; static int bestx[N+1];
static void savebest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void loadx(const char*p){
  FILE*f=fopen(p,"r"); int c,i=1;
  while((c=fgetc(f))!=EOF && i<=N){ if(c=='+'){x[i++]=1;} else if(c=='-'){x[i++]=-1;} }
  fclose(f);
}
static void greedy(void){
  int perm[N+1];
  for(int i=1;i<=N;i++) perm[i]=i;
  for(int i=N;i>1;i--){ int j=1+(int)(rnd()%(unsigned)i); int t=perm[i];perm[i]=perm[j];perm[j]=t; }
  for(int q=1;q<=N;q++){
    int i=perm[q]; int dx = x[i]>0?-2:2;
    long long de=deltaflip(i,dx);
    if(de<0){ applyflip(i,dx); E+=de; }
  }
}

int main(int argc,char**argv){
  double timelimit = argc>1? atof(argv[1]) : 10.0;
  rs = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
  double T0 = argc>3? atof(argv[3]) : 60.0;
  int steps = argc>4? atoi(argv[4]) : 300000;
  int pert = argc>5? atoi(argv[5]) : 30;
  builddiv();
  bestE = (long long)1e18;
  clock_t start=clock();
  for(int i=1;i<=N;i++) x[i]= (rnd()&1)?1:-1;
  build(); E=calcE();
  bestE=E; memcpy(bestx,x,sizeof(x)); savebest();
  fprintf(stderr,"init E=%lld\n",E);
  long long cycles=0;
  while(1){
    double el = (double)(clock()-start)/CLOCKS_PER_SEC;
    if(el>timelimit) break;
    double T=T0; double cool = pow(0.08/T0, 1.0/steps);
    for(int s=0;s<steps;s++){
      int i = 1 + (int)(rnd()%(unsigned)N);
      int dx = x[i]>0? -2: 2;
      long long de = deltaflip(i,dx);
      if(de<=0 || rnd01() < exp(-(double)de/T)){ applyflip(i,dx); E+=de; }
      T*=cool;
    }
    greedy();
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); savebest(); fprintf(stderr,"best E=%lld t=%.1f\n",bestE,(double)(clock()-start)/CLOCKS_PER_SEC); }
    // restart from best with perturbation
    memcpy(x,bestx,sizeof(x));
    for(int k=0;k<pert;k++){ int i=1+(int)(rnd()%(unsigned)N); applyflip(i, x[i]>0?-2:2); }
    E=calcE();
    cycles++;
  }
  fprintf(stderr,"done best=%lld cycles=%lld\n",bestE,cycles);
  return 0;
}
