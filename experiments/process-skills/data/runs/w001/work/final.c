#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+1], L[N+1];
static int S[N+1][N+1], T[N+1][N+1];
static int *divs[N+1]; static int ndiv[N+1];
static long long E;
static clock_t TSTART; static double TLIMIT=5.0;
#define TIMEOK ((double)(clock()-TSTART)/CLOCKS_PER_SEC < TLIMIT)
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static long long bestE=1LL<<62; static int bestx[N+1];
static long long lastSaveE=1LL<<62;
static void init_tables(){
  for(int d=1;d<=N;d++){L[d]=N/d; ndiv[d]=0;}
  for(int d=1;d<=N;d++)for(int k=d;k<=N;k+=d)ndiv[k]++;
  for(int k=1;k<=N;k++){divs[k]=malloc(sizeof(int)*ndiv[k]);ndiv[k]=0;}
  for(int d=1;d<=N;d++)for(int k=d;k<=N;k+=d)divs[k][ndiv[k]++]=d;
}
static void rebuild(){E=0;
  for(int d=1;d<=N;d++){int t=0;for(int i=1;i<=L[d];i++){t+=x[i*d];S[d][i]=t;E+=(long long)t*t;}
    int s=0;for(int j=L[d];j>=1;j--){s+=S[d][j];T[d][j]=s;}}}
static inline long long delta(int k){long long dl=0;int xk=x[k];
  for(int t=0;t<ndiv[k];t++){int d=divs[k][t];int j=k/d;dl += -4LL*xk*T[d][j]+4LL*(L[d]-j+1);}return dl;}
static inline void apply(int k){int xk=x[k];
  for(int t=0;t<ndiv[k];t++){int d=divs[k][t];int j=k/d;int Ld=L[d];
    for(int q=1;q<=j;q++)T[d][q]-=2*xk*(Ld-j+1);
    for(int q=j+1;q<=Ld;q++)T[d][q]-=2*xk*(Ld-q+1);
    for(int m=j;m<=Ld;m++)S[d][m]-=2*xk;}
  x[k]=-xk;}
static char outfile[256]="best.txt";
static void save(){
  FILE*f=fopen(outfile,"w"); for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static void record(){
  if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));
    if(E<lastSaveE){lastSaveE=E;save();}}
}
static int order[N+1];
static void greedy(){
  int improved=1;
  while(improved){
    improved=0;
    for(int i=1;i<=N;i++)order[i]=i;
    for(int i=N;i>1;i--){int j=1+rndi(i);int t=order[i];order[i]=order[j];order[j]=t;}
    for(int i=1;i<=N;i++){int k=order[i];long long d=delta(k); if(d<0){apply(k);E+=d;improved=1;}}
    record();
  }
}

static void polish(){
  for(;;){
    long long bd=0; int bk=-1;
    for(int k=1;k<=N;k++){long long d=delta(k); if(d<bd){bd=d;bk=k;}}
    if(bk>0){E+=bd;apply(bk);record();continue;}
    // 2-flip: for each k1, apply then scan
    long long best2=0; int b1=-1,b2=-1;
    for(int k1=1;k1<=N;k1++){
      long long d1=delta(k1); E+=d1; apply(k1);
      for(int k2=1;k2<=N;k2++){ if(k2==k1) continue;
        long long d2=delta(k2); long long tot=d1+d2;
        if(tot<best2){best2=tot;b1=k1;b2=k2;}
      }
      E-=d1; apply(k1); // undo
    }
    if(b1>0){ long long d1=delta(b1); E+=d1; apply(b1); long long d2=delta(b2); E+=d2; apply(b2); record(); }
    else break;
  }
}
static void anneal(long long seg,double T0,double Tend){
  for(long long s=1;s<=seg;s++){
    if((s&4095)==0 && !TIMEOK) return;
    double temp=T0*pow(Tend/T0,(double)s/seg);
    int k=1+rndi(N); long long d=delta(k);
    if(d<=0){apply(k);E+=d;record();}
    else if((double)d < temp*(-log(rndd()+1e-12))){apply(k);E+=d;record();}
  }
}
int main(int argc,char**argv){
  init_tables();
  if(argc>5)strcpy(outfile,argv[5]);
  if(argc>1)rs=strtoull(argv[1],0,10)*2654435761ULL+12345;
  double tlimit = argc>2? atof(argv[2]) : 5.0;
  double T0 = argc>3? atof(argv[3]) : 500.0;
  double Tend = argc>4? atof(argv[4]) : 0.5;
  long long seg = 3000000;
  long long cycles=0;
  if(argc>6){
    FILE*fi=fopen(argv[6],"r"); if(fi){int i=1;int c;while((c=fgetc(fi))!=EOF&&i<=N){if(c=='+'){x[i]=1;i++;}else if(c=='-'){x[i]=-1;i++;}}fclose(fi);}
    rebuild(); bestE=E; memcpy(bestx,x,sizeof(x)); lastSaveE=E; save();
  }
  TSTART=clock(); TLIMIT=tlimit;
  while(TIMEOK){
    cycles++;
    int mode=rndi(10);
    if(mode<3 && bestE<(1LL<<60)){
      memcpy(x,bestx,sizeof(x));
      int np=1+rndi(12);
      for(int f=0;f<np;f++){int k=1+rndi(N);E+=delta(k);apply(k);}
      rebuild();
    } else {
      for(int i=1;i<=N;i++) x[i]= (rnd()&1)?1:-1;
      rebuild();
    }
    greedy();
    double t0v = T0*(0.4+1.2*rndd());
    anneal(seg,t0v,Tend);
    greedy();
    if(E<=bestE+300) polish();
  }
  printf("best %lld cycles %lld\n",bestE,cycles);
  return 0;
}
