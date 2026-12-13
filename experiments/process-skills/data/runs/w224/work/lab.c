#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define N 178
#define PAD 3*N

static int p[PAD];
static int C[N];
static int dE[N];
static long long E;

static unsigned long long st=88172645463325252ULL;
static inline unsigned long long rnd64(void){ st^=st<<13; st^=st>>7; st^=st<<17; return st; }
static inline int rndint(int m){ return (int)(rnd64()%(unsigned)m); }
static inline double rndd(void){ return (rnd64()>>11)*(1.0/9007199254740992.0); }

static int bestA[N];
static long long bestE=1LL<<62;

static void setA(const int*src){ for(int i=0;i<N;i++) p[N+i]=src[i]; for(int i=0;i<N;i++) p[i]=0; for(int i=2*N;i<PAD;i++) p[i]=0; }
static void getA(int*dst){ for(int i=0;i<N;i++) dst[i]=p[N+i]; }

static void computeC(void){ E=0; const int*q=p+N; for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=q[i]*q[i+k]; C[k]=s; E+=(long long)s*s; } }

static void writeBest(void){
  FILE*f=fopen("/work/best3.txt","w"); if(!f)return;
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  f=fopen("/work/best3_E.txt","w"); if(f){fprintf(f,"%lld\n",bestE);fclose(f);}
}
static void recordIfBetter(void){ if(E<bestE){ bestE=E; getA(bestA); writeBest(); } }

static void computeDE(void){
  for(int i=0;i<N;i++){
    const int*base=p+N+i; int ai2=-4*p[N+i];
    int kmax=(i>N-1-i)?i:N-1-i; long long s=0;
    for(int k=1;k<=kmax;k++){ int t=base[k]+base[-k]; s+=(long long)ai2*C[k]*t+4LL*t*t; }
    dE[i]=(int)s;
  }
}
static inline void flip(int i){
  const int*base=p+N+i; int kmax=(i>N-1-i)?i:N-1-i; int ai=p[N+i]; long long s=0;
  for(int k=1;k<=kmax;k++){ int t=base[k]+base[-k]; int D=-2*ai*t; s+=2LL*C[k]*D+(long long)D*D; C[k]+=D; }
  E+=s; p[N+i]=-ai;
}
static void randomStart(void){ int tmp[N]; for(int i=0;i<N;i++) tmp[i]=(rnd64()&1)?1:-1; setA(tmp); computeC(); }
static void descent(void){
  for(;;){ computeDE(); int bi=-1,bv=0; for(int i=0;i<N;i++) if(dE[i]<bv){bv=dE[i];bi=i;} if(bi<0) return; flip(bi); }
}
/* two-flip descent: repeatedly apply best improving pair move */
static void twoFlipDescent(void){
  for(int it=0;it<4000;it++){
    long long bd=0; int bi=-1,bj=-1;
    for(int i=0;i<N;i++){
      flip(i);
      computeDE();
      for(int j=0;j<N;j++){ if(j==i) continue; if(dE[j]<bd){ bd=dE[j]; bi=i; bj=j; } }
      flip(i);
    }
    if(bi<0) return;
    flip(bi); flip(bj);
    descent();
  }
}
static long long tabuRun(long long steps,int tl,int th){
  static int tabu[N]; memset(tabu,0,sizeof tabu);
  for(long long s=1;s<=steps;s++){
    computeDE(); int bi=-1,bv=0;
    for(int i=0;i<N;i++){
      long long v=E+dE[i];
      if(!(tabu[i]<=s||v<bestE)) continue;
      if(bi<0||dE[i]<bv||(dE[i]==bv&&(rnd64()&1))){bi=i;bv=dE[i];}
    }
    if(bi<0) for(int i=0;i<N;i++) if(bi<0||dE[i]<bv){bi=i;bv=dE[i];}
    flip(bi); tabu[bi]=(int)s+tl+rndint(th-tl+1); recordIfBetter();
  }
  return E;
}
static double cdf[N+2];
static void eoSetup(double tau){ double z=0; for(int r=1;r<=N;r++){cdf[r]=pow((double)r,-tau); z+=cdf[r];} double acc=0; for(int r=1;r<=N;r++){acc+=cdf[r]; cdf[r]=acc/z;} }
static long long eoRun(long long steps){
  static int ord[N];
  for(long long s=1;s<=steps;s++){
    computeDE();
    for(int i=0;i<N;i++) ord[i]=i;
    for(int i=1;i<N;i++){ int v=ord[i],dv=dE[v],j=i-1; while(j>=0&&dE[ord[j]]<dv){ord[j+1]=ord[j];j--;} ord[j+1]=v; }
    double u=rndd(); int lo=1,hi=N; while(lo<hi){ int m=(lo+hi)/2; if(cdf[m]<u) lo=m+1; else hi=m; }
    flip(ord[lo-1]); recordIfBetter();
  }
  return E;
}
static long long saRun(long long steps,double T0,double T1){
  for(long long s=1;s<=steps;s++){
    double T=T0*pow(T1/T0,(double)s/steps);
    computeDE(); int i=rndint(N);
    if(dE[i]<=0||rndd()<exp(-(double)dE[i]/T)) flip(i);
    recordIfBetter();
  }
  return E;
}
static double nowsec(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

int main(int argc,char**argv){
  int mode=(argc>1)?atoi(argv[1]):0;
  double tlim=(argc>2)?atof(argv[2]):20.0;
  if(argc>3) st=strtoull(argv[3],0,10)*6364136223846793005ULL+1;
  double par=(argc>4)?atof(argv[4]):1.6;
  if(argc>5){ FILE*f=fopen(argv[5],"r"); if(f){int tmp[N],i=0,ch; while((ch=fgetc(f))!=EOF&&i<N){if(ch=='+')tmp[i++]=1;else if(ch=='-')tmp[i++]=-1;} fclose(f); if(i==N){setA(tmp);computeC();recordIfBetter();} } }
  eoSetup(par);
  double t0=nowsec();
  if(bestE<(1LL<<62)){
    descent(); recordIfBetter();
    twoFlipDescent(); recordIfBetter();
    fprintf(stderr,"after 2flip descent E=%lld\n",E);
  }
  long long steps=0; int rounds=0;
  while(nowsec()-t0<tlim){
    rounds++;
    if(bestE<(1LL<<62) && (rnd64()%5!=0)){
      int tmp[N]; memcpy(tmp,bestA,sizeof tmp);
      int nf=(mode==3)?(6+rndint(50)):(1+rndint(6)); for(int j=0;j<nf;j++) tmp[rndint(N)]*=-1;
      setA(tmp); computeC();
    } else randomStart();
    descent();
    if(E<bestE){ twoFlipDescent(); }
    recordIfBetter();
    int which;
    if(mode==0) which=rndint(3);
    else which=mode-1;
    long long chunk=20000+rndint(20000);
    steps+=chunk;
    if(which==0){ int tl=6+rndint(10),th=tl+6+rndint(14); tabuRun(chunk,tl,th); }
    else if(which==1){ eoRun(chunk); }
    else { saRun(chunk,400.0,2.0); }
    recordIfBetter();
  }
  fprintf(stderr,"mode=%d rounds=%d steps=%lld bestE=%lld score=%lld\n",mode,rounds,steps,bestE,15842000000LL/bestE);
  writeBest();
  return 0;
}
