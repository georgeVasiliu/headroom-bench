#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include <sys/time.h>
#define MAXN 256
static int n;
static int a[MAXN],C[MAXN],T[MAXN],D[MAXN],tabuUntil[MAXN];
static signed char DI[MAXN][MAXN];
static long long E,bestE; static int bestA[MAXN];
static double t0,timelimit;
static double now(void){struct timeval tv;gettimeofday(&tv,0);return tv.tv_sec+1e-6*tv.tv_usec;}
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static void computeC(void){E=0;for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}}
static void computeT(void){for(int j=0;j<n;j++){int t=0;int lim=j<n-1-j?j:n-1-j;for(int k=1;k<=lim;k++)t+=a[j-k]*a[j+k];T[j]=t;}}
static void computeD(void){
  int base=4*(n-1);
  for(int j=0;j<n;j++){
    int s=0;const int* restrict cp=C;const int* restrict ap=a;
    for(int i=0;i<j;i++)s+=cp[j-i]*ap[i];
    for(int i=j+1;i<n;i++)s+=cp[i-j]*ap[i];
    D[j]=-4*a[j]*s+base+8*T[j];
  }
}
static void computeDI(void){
  for(int i=0;i<n;i++){
    int ai=a[i]; signed char* d=DI[i];
    for(int k=1;k<n;k++){
      int s=0,j;
      j=i-k; if(j>=0) s+=a[j];
      j=i+k; if(j<n) s+=a[j];
      d[k]=(signed char)(-2*ai*s);
    }
  }
}
static void flipBit(int p){
  int ap=a[p];
  for(int k=1;k<n;k++){int s=0,i;i=p-k;if(i>=0)s+=a[i];i=p+k;if(i<n)s+=a[i];if(s)C[k]+=-2*ap*s;}
  a[p]=-ap;
  int lo=(p-(n-1)+1)/2;if(lo<0)lo=0;int hi=(p+n-1)/2;if(hi>n-1)hi=n-1;
  for(int j=lo;j<=hi;j++){if(j==p)continue;int id=2*j-p;if(id<0||id>=n)continue;T[j]+=-2*ap*a[id];}
}
static long long curE(void){long long e=0;for(int k=1;k<n;k++)e+=(long long)C[k]*C[k];return e;}
static void saveBest(const char* path){FILE* f=fopen(path,"w");for(int i=0;i<n;i++)fputc(a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}

static void noteBest(const char* out){
  if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(int)*n);saveBest(out);}
}

/* tabu search; keeps a[] at best found; returns best E */
static long long tabuRun(long long maxIter,int tmin,int tspan,int stallLimit,const char* out){
  int lb[MAXN];long long lbE=E;memcpy(lb,a,sizeof(int)*n);
  for(int m=0;m<n;m++)tabuUntil[m]=0;
  long long iter=0,stall=0;
  while(iter<maxIter){
    computeD();
    int bm=-1;long long bd=LLONG_MAX;
    for(int m=0;m<n;m++){
      long long d=D[m];
      if(tabuUntil[m]>iter&&!(E+d<lbE))continue;
      if(d<bd||(d==bd&&(xr()&1))){bd=d;bm=m;}
    }
    if(bm<0)bm=(int)(xr()%n);
    flipBit(bm);E=curE();
    tabuUntil[bm]=iter+tmin+(int)(xr()%tspan);
    iter++;
    if(E<lbE){lbE=E;memcpy(lb,a,sizeof(int)*n);stall=0;}else{stall++;if(stall>stallLimit)break;}
  }
  memcpy(a,lb,sizeof(int)*n);E=lbE;computeC();computeT();
  noteBest(out);
  return lbE;
}

static void steepest(const char* out){
  while(1){
    computeD();
    int bm=0;for(int m=1;m<n;m++)if(D[m]<D[bm])bm=m;
    if(D[bm]>=0)break;
    flipBit(bm);E=curE();
    noteBest(out);
  }
}

static int twoFlipBest(long long* outd,int* oi,int* oj){
  computeD();computeDI();
  long long best=0;int bi=-1,bj=-1;
  for(int i=0;i<n;i++){
    const signed char* pi=DI[i];int ai=a[i];
    for(int j=i+1;j<n;j++){
      const signed char* pj=DI[j];
      int dot=0;
      for(int k=1;k<n;k++) dot+=pi[k]*pj[k];
      int m=j-i;
      long long d=(long long)D[i]+D[j]+2*(long long)dot;
      int c=4*ai*a[j];
      int dm=pi[m]+pj[m];
      d += 2LL*C[m]*c + (long long)(dm+c)*(dm+c) - (long long)dm*dm;
      if(d<best){best=d;bi=i;bj=j;}
    }
  }
  *outd=best;*oi=bi;*oj=bj;
  return bi>=0;
}

int main(int argc,char**argv){
  n=atoi(argv[1]);timelimit=atof(argv[2]);rs=strtoull(argv[3],0,10);
  const char* out=argc>4?argv[4]:"best.txt";
  int stallA=argc>5?atoi(argv[5]):300;
  int pertMax=argc>6?atoi(argv[6]):6;
  int maxRounds=argc>7?atoi(argv[7]):8;
  t0=now();bestE=LLONG_MAX;
  long long cycles=0,two=0;
  while(now()<t0+timelimit){
    if(bestE==LLONG_MAX||(xr()%100)<15){ for(int i=0;i<n;i++)a[i]=(xr()&1)?1:-1; }
    else { memcpy(a,bestA,sizeof(int)*n); int k=2+(int)(xr()%pertMax); for(int t=0;t<k;t++){int q=(int)(xr()%n);flipBit(q);} }
    computeC();computeT();noteBest(out);
    tabuRun(20000,5,5,stallA,out);
    steepest(out);
    for(int r=0;r<maxRounds;r++){
      long long d;int i,j;
      if(!twoFlipBest(&d,&i,&j))break;
      if(d>=0)break;
      flipBit(i);flipBit(j);E=curE();two++;
      noteBest(out);
      steepest(out);
    }
    cycles++;
  }
  fprintf(stderr,"DONE best=%lld cycles=%lld two=%lld\n",bestE,cycles,two);
  printf("%lld\n",bestE);
  return 0;
}
