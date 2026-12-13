#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 1300
static int N=650;
static int n_d[MAXN+2], off[MAXN+2];
static int *S; static int x[MAXN+2], bestx[MAXN+2];
static int ndiv[MAXN+2], divs[MAXN+2][40];
static long long E, best;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static void build(){
  for(int d=1;d<=N;d++) n_d[d]=N/d;
  off[1]=0; for(int d=1;d<=N;d++) off[d+1]=off[d]+n_d[d]+1;
  S=malloc(sizeof(int)*(off[N+1]+2));
  for(int i=1;i<=N;i++) ndiv[i]=0;
  for(int d=1;d<=N;d++) for(int k=d;k<=N;k+=d) divs[k][ndiv[k]++]=d;
}
static void setx(){
  for(int d=1;d<=N;d++){int *s=S+off[d];int t=0;for(int m=1;m<=n_d[d];m++){t+=x[d*m];s[m]=t;}}
  E=0; for(int d=1;d<=N;d++){int *s=S+off[d];for(int m=1;m<=n_d[d];m++) E+=(long long)s[m]*s[m];}
}
static long long fullE(){long long e=0;for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(long long)t*t;}}return e;}
static long long flip(int k,int apply){
  int xk=x[k]; long long delta=0; int *dv=divs[k], nd=ndiv[k];
  for(int q=0;q<nd;q++){
    int d=dv[q]; int j=k/d; int nm=n_d[d]; int *s=S+off[d];
    for(int m=j;m<=nm;m++){ delta += -4LL*xk*s[m]+4; if(apply) s[m]-=2*xk; }
  }
  if(apply){x[k]=-xk;E+=delta;}
  return delta;
}
static void greedy(int maxpass){
  int order[MAXN+2];
  for(int pass=0;pass<maxpass;pass++){
    for(int i=1;i<=N;i++) order[i]=i;
    for(int i=N;i>1;i--){int j=1+(int)(rnd()%(unsigned)i); int t=order[i];order[i]=order[j];order[j]=t;}
    int improved=0;
    for(int oi=1;oi<=N;oi++){int k=order[oi]; if(flip(k,0)<0){flip(k,1);improved=1;}}
    if(!improved) break;
  }
}
static void writebest(const char*path){FILE*f=fopen(path,"w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
  unsigned long long seed=argc>1?strtoull(argv[1],0,10):1;
  N=argc>6?atoi(argv[6]):650;
  long long iters=argc>2?atoll(argv[2]):1000000;
  int restarts=argc>3?atoi(argv[3]):1;
  double T0=argc>4?atof(argv[4]):80.0;
  double T1=argc>5?atof(argv[5]):0.05;
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=1;
  build(); best=1LL<<60;
  for(int r=0;r<restarts;r++){
    for(int i=1;i<=N;i++) x[i]=(rnd()>>33)&1?1:-1;
    setx(); greedy(200);
    double T=T0, cool=pow(T1/T0,1.0/(double)iters);
    for(long long it=0;it<iters;it++){
      int k=1+(int)(rnd()%(unsigned)N);
      long long dl=flip(k,0);
      if(dl<=0) flip(k,1); else if(rndd()<exp(-(double)dl/T)) flip(k,1);
      if(E<best){best=E;memcpy(bestx,x,sizeof(x));}
      T*=cool; if(T<T1)T=T1;
    }
    memcpy(x,bestx,sizeof(x)); setx(); greedy(500);
    if(E<best){best=E;memcpy(bestx,x,sizeof(x));}
    printf("restart %d E %lld best %lld\n",r,E,best); fflush(stdout);
  }
  memcpy(x,bestx,sizeof(x)); setx();
  printf("FINAL best %lld check %lld\n",best,fullE());
  writebest("/work/c/best.txt");
  return 0;
}
