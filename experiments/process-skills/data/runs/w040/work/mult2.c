#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int spf[N+1], primes[200], np;
static int W[N+1];
static int sg[N+1], x[N+1], bx[N+1];
static long long best;
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
long long obj(void){
  for(int n=2;n<=N;n++) x[n]=sg[spf[n]]*x[n/spf[n]];
  long long T=0,tot=0;
  for(int m=1;m<=N;m++){ T+=x[m]; tot+=T*T*W[m]; }
  return tot;
}
int main(int argc,char**argv){
  rs = argc>1? strtoull(argv[1],0,10):12345; if(!rs)rs=1;
  double T0= argc>2? atof(argv[2]):8.0;
  double T1= argc>3? atof(argv[3]):0.05;
  long long iters= argc>4? atoll(argv[4]):20000000LL;
  const char*outf= argc>5? argv[5]:"mult2.txt";
  for(int i=2;i<=N;i++) spf[i]=i;
  for(int i=2;i*i<=N;i++) if(spf[i]==i) for(int j=i*i;j<=N;j+=i) if(spf[j]==j) spf[j]=i;
  np=0; for(int n=2;n<=N;n++) if(spf[n]==n) primes[np++]=n;
  for(int m=1;m<=N;m++) W[m]=N/m;
  // init random
  for(int i=0;i<np;i++) sg[primes[i]] = (rnd()&1)?1:-1;
  x[1]=1;
  long long cur=obj(); best=cur; memcpy(bx,x,sizeof x);
  for(long long it=0;it<iters;it++){
    double t = T0*pow(T1/T0, (double)it/(double)iters);
    int p = primes[rnd()%np];
    sg[p]=-sg[p];
    long long v=obj();
    if(v<=cur || (double)(v-cur) < t*(-log((double)(rnd()%1000000+1)/1000000.0)) ){ cur=v;
      if(v<best){ best=v; memcpy(bx,x,sizeof x); }
    } else sg[p]=-sg[p];
  }
  printf("best mult %lld\n",best);
  FILE*f=fopen(outf,"w"); for(int i=1;i<=N;i++) fputc(bx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  return 0;
}
