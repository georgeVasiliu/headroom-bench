#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include <sys/time.h>

#define MAXN 256
#define MAXPOP 64

static int n;
static int a[MAXN];
static int C[MAXN];
static int T[MAXN];
static int D[MAXN];
static long long E, bestE;
static int bestA[MAXN];
static int tabuUntil[MAXN];

static double t0, timelimit;
static double now(void){ struct timeval tv; gettimeofday(&tv,0); return tv.tv_sec+1e-6*tv.tv_usec; }
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void computeC(void){
  E=0;
  for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}
}
static void computeT(void){
  for(int j=0;j<n;j++){ int t=0; int lim = j < n-1-j ? j : n-1-j; for(int k=1;k<=lim;k++) t+=a[j-k]*a[j+k]; T[j]=t; }
}
static void computeD(void){
  int base = 4*(n-1);
  for(int j=0;j<n;j++){
    int s=0;
    const int* restrict cp=C; const int* restrict ap=a;
    for(int i=0;i<j;i++) s += cp[j-i]*ap[i];
    for(int i=j+1;i<n;i++) s += cp[i-j]*ap[i];
    D[j] = -4*a[j]*s + base + 8*T[j];
  }
}
static void flipBit(int p){
  int ap=a[p];
  for(int k=1;k<n;k++){
    int s=0,i;
    i=p-k; if(i>=0) s+=a[i];
    i=p+k; if(i<n) s+=a[i];
    if(s) C[k] += -2*ap*s;
  }
  a[p]=-ap;
  int lo = (p-(n-1)+1)/2; if(lo<0) lo=0;
  int hi = (p+n-1)/2; if(hi>n-1) hi=n-1;
  for(int j=lo;j<=hi;j++){
    if(j==p) continue;
    int idx = 2*j-p;
    if(idx<0||idx>=n) continue;
    T[j] += -2*ap*a[idx];
  }
}
static long long curE(void){ long long e=0; for(int k=1;k<n;k++) e+=(long long)C[k]*C[k]; return e; }

/* run tabu search from current a[] (C,T,E must be consistent). Keeps a[] at best found. */
static long long tabuRun(long long maxIter, int tmin, int tspan, int stallLimit, double deadline){
  int locBest[MAXN]; long long locBestE=E; memcpy(locBest,a,sizeof(int)*n);
  for(int m=0;m<n;m++) tabuUntil[m]=0;
  long long iter=0, stall=0;
  while(iter<maxIter){
    if((iter&255)==0 && now()>deadline) break;
    computeD();
    int bestm=-1; long long bestD=LLONG_MAX;
    for(int m=0;m<n;m++){
      long long d=D[m];
      if(tabuUntil[m]<=iter || E+d<locBestE){ if(d<bestD||(d==bestD&&(xr()&1))){bestD=d;bestm=m;} }
    }
    if(bestm<0){ bestm=(int)(xr()%n); }
    flipBit(bestm);
    E=curE();
    tabuUntil[bestm]=iter+tmin+(int)(xr()%tspan);
    iter++;
    if(E<locBestE){ locBestE=E; memcpy(locBest,a,sizeof(int)*n); stall=0; }
    else { stall++; if(stall>stallLimit) break; }
  }
  memcpy(a,locBest,sizeof(int)*n);
  computeC(); computeT();
  return locBestE;
}

typedef struct { int s[MAXN]; long long e; } Ind;
static Ind pop[MAXPOP];
static int P;

static void saveBest(const char* path){
  FILE* f=fopen(path,"w");
  for(int i=0;i<n;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static int hamming(const int* x,const int* y){ int d=0; for(int i=0;i<n;i++) if(x[i]!=y[i]) d++; return d; }

int main(int argc,char**argv){
  n=atoi(argv[1]); timelimit=atof(argv[2]); rs=strtoull(argv[3],0,10);
  P=atoi(argv[4]);              /* population size */
  long long L=atoll(argv[5]);   /* tabu iters per improvement */
  int tmin=atoi(argv[6]), tspan=atoi(argv[7]);
  const char* out = argc>8? argv[8] : "best.txt";
  int initIters = argc>9? atoi(argv[9]) : 20000;
  double minDistFrac = argc>10? atof(argv[10]) : 0.05;
  t0=now();
  bestE=LLONG_MAX;
  long long totalIter=0; long long improvements=0;

  /* init population */
  for(int i=0;i<P;i++){
    for(int j=0;j<n;j++) a[j]=(xr()&1)?1:-1;
    computeC(); computeT();
    long long e=tabuRun(initIters,tmin,tspan,100000,t0+timelimit);
    memcpy(pop[i].s,a,sizeof(int)*n); pop[i].e=e;
    if(e<bestE){ bestE=e; memcpy(bestA,a,sizeof(int)*n); saveBest(out); }
  }
  int gen=0;
  double lastRep=t0;
  while(now()<t0+timelimit){
    /* tournament selection */
    int i1=(int)(xr()%P), i2=(int)(xr()%P);
    int p1 = pop[i1].e<=pop[i2].e? i1 : i2;
    i1=(int)(xr()%P); i2=(int)(xr()%P);
    int p2 = pop[i1].e<=pop[i2].e? i1 : i2;
    /* uniform crossover */
    int child[MAXN];
    for(int j=0;j<n;j++) child[j] = (xr()&1)? pop[p1].s[j] : pop[p2].s[j];
    /* mutation */
    if((xr()%100)<20){ int m=1+(int)(xr()%3); for(int t=0;t<m;t++){ int q=(int)(xr()%n); child[q]=-child[q]; } }
    memcpy(a,child,sizeof(int)*n);
    computeC(); computeT();
    long long e=tabuRun(L,tmin,tspan,100000,t0+timelimit);
    totalIter+=L;
    /* find worst */
    int worst=0; for(int i=1;i<P;i++) if(pop[i].e>pop[worst].e) worst=i;
    int md = (int)(minDistFrac*n);
    if(e<pop[worst].e){
      int ok=1;
      for(int i=0;i<P;i++) if(pop[i].e==e && hamming(pop[i].s,a)<2) { ok=0; break; }
      if(ok){ memcpy(pop[worst].s,a,sizeof(int)*n); pop[worst].e=e; }
    }
    if(e<bestE){ bestE=e; memcpy(bestA,a,sizeof(int)*n); saveBest(out); improvements++;
      fprintf(stderr,"t=%.1f NEW best=%lld gen=%d\n",now()-t0,bestE,gen); }
    gen++;
    if(now()-lastRep>10){ lastRep=now();
      fprintf(stderr,"t=%.1f best=%lld gen=%d popworst=%lld\n",now()-t0,bestE,gen,pop[0].e); }
  }
  fprintf(stderr,"DONE best=%lld gens=%d\n",bestE,gen);
  printf("%lld\n",bestE);
  return 0;
}
