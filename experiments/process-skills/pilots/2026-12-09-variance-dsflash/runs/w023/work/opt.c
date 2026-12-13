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
static int spf[N+1];
static int primes[N+1], np;

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd01(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static long long E, bestE;
static int bestx[N+1];

static void savebest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void init_tables(void){
  for(int i=1;i<=N;i++){ ndiv[i]=0; for(int d=1;d<=i;d++) if(i%d==0) divs[i][ndiv[i]++]=d; }
  for(int i=0;i<=N;i++) spf[i]=i;
  for(int i=2;i*i<=N;i++) if(spf[i]==i) for(int j=i*i;j<=N;j+=i) if(spf[j]==j) spf[j]=i;
  np=0; for(int p=2;p<=N;p++) if(spf[p]==p) primes[np++]=p;
  for(int d=1;d<=N;d++) L[d]=N/d;
}
static void build(void){
  for(int d=1;d<=N;d++){ int t=0; for(int m=1;m<=L[d];m++){ t+=x[m*d]; S[d][m]=(short)t; } }
}
static long long calcE(void){
  long long e=0;
  for(int d=1;d<=N;d++) for(int m=1;m<=L[d];m++) e+=(long long)S[d][m]*S[d][m];
  return e;
}
static inline long long deltaflip(int i,int dx){
  long long de=0;
  for(int q=0;q<ndiv[i];q++){ int d=divs[i][q];
    for(int k=i;k<=N;k+=d){ int t=S[d][k/d]; int u=t+dx; de+=(long long)u*u-(long long)t*t; } }
  return de;
}
static inline void applyflip(int i,int dx){
  x[i]+=dx;
  for(int q=0;q<ndiv[i];q++){ int d=divs[i][q];
    for(int k=i;k<=N;k+=d) S[d][k/d]=(short)(S[d][k/d]+dx); }
}
static void loadx(const char*p){
  FILE*f=fopen(p,"r"); int c,i=1;
  while((c=fgetc(f))!=EOF && i<=N){ if(c=='+') x[i++]=1; else if(c=='-') x[i++]=-1; }
  fclose(f);
}
static void greedy(void){
  static int perm[N+1];
  int again=1;
  while(again){
    again=0;
    for(int i=1;i<=N;i++) perm[i]=i;
    for(int i=N;i>1;i--){ int j=1+(int)(rnd()%(unsigned)i); int t=perm[i];perm[i]=perm[j];perm[j]=t; }
    for(int q=1;q<=N;q++){ int i=perm[q]; int dx=x[i]>0?-2:2; long long de=deltaflip(i,dx);
      if(de<0){ applyflip(i,dx); E+=de; again=1; } }
  }
}
static void track(double el){
  if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); savebest();
    fprintf(stderr,"best E=%lld t=%.1f\n",bestE,el); }
}

int main(int argc,char**argv){
  int mode = atoi(argv[1]);
  double timelimit = atof(argv[2]);
  rs = strtoull(argv[3],0,10);
  double T0 = argc>4? atof(argv[4]) : 60.0;
  int steps = argc>5? atoi(argv[5]) : 300000;
  int pert = argc>6? atoi(argv[6]) : 0;
  const char*initfile = argc>7? argv[7] : 0;
  init_tables();
  bestE=(long long)1e18;
  clock_t start=clock();
  if(mode==0||mode==1){
    if(initfile) loadx(initfile);
    else for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
    build(); E=calcE(); track(0);
    fprintf(stderr,"init E=%lld\n",E);
    long long cyc=0;
    while(1){
      double el=(double)(clock()-start)/CLOCKS_PER_SEC; if(el>timelimit) break;
      double Tend=0.08; double cool=pow(Tend/T0,1.0/steps);
      double T=T0;
      for(int s=0;s<steps;s++){
        int i=1+(int)(rnd()%(unsigned)N); int dx=x[i]>0?-2:2;
        long long de=deltaflip(i,dx);
        if(de<=0 || rnd01()<exp(-(double)de/T)){ applyflip(i,dx); E+=de; }
        T*=cool;
      }
      if(pert>0){ greedy(); track(el);
        memcpy(x,bestx,sizeof(x)); build(); E=bestE; for(int k=0;k<pert;k++){int i=1+(int)(rnd()%(unsigned)N); applyflip(i,x[i]>0?-2:2);} E=calcE(); }
      else track(el);
      cyc++;
    }
    fprintf(stderr,"done best=%lld cyc=%lld\n",bestE,cyc);
  } else {
    // prime-sign (completely multiplicative) search
    int sign[N+1];
    if(initfile){ loadx(initfile);
      // derive signs from x if consistent, else random
      for(int q=0;q<np;q++){ int p=primes[q]; sign[p]=x[p]; }
    } else for(int q=0;q<np;q++) sign[primes[q]]=(rnd()&1)?1:-1;
    for(int p=2;p<=N;p++) if(spf[p]!=p) sign[p]=0;
    #define REBUILD() do{ x[1]=1; for(int n=2;n<=N;n++) x[n]=x[n/spf[n]]*sign[spf[n]]; }while(0)
    REBUILD(); build(); E=calcE(); track(0);
    fprintf(stderr,"init E=%lld\n",E);
    double T=T0; long long it=0; double Tend=(argc>8? atof(argv[8]):0.5);
    while(1){
      double el=(double)(clock()-start)/CLOCKS_PER_SEC; if(el>timelimit) break;
      int q=(int)(rnd()%(unsigned)np); int p=primes[q];
      sign[p]=-sign[p]; REBUILD(); long long ne=calcE();
      long long de=ne-E;
      if(de<=0 || rnd01()<exp(-(double)de/T)){ E=ne; build(); }
      else { sign[p]=-sign[p]; }
      double el2=(double)(clock()-start)/CLOCKS_PER_SEC;
      T=T0*pow(Tend/T0, el2/timelimit);
      it++;
      if(it%50000==0) track(el);
    }
    REBUILD(); build(); E=calcE(); track((double)(clock()-start)/CLOCKS_PER_SEC);
    fprintf(stderr,"done best=%lld it=%lld\n",bestE,it);
  }
  return 0;
}
