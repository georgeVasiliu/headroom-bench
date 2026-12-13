#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int primes[200],np;
static int plist[200][20],pcnt[200]; // for prime p: list of indices i divisible by p (with sign flip of c_p)
static int x[N+1],P[N+1],w[N+1];
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline double rndd(){ return (rnd()>>11)*(1.0/9007199254740992.0);}
static int c[200];
static long long bestE; static int bestc[200]; static const char* outp;
static long long energy(){
  int s=0; long long E=0;
  for(int m=1;m<=N;m++){ s+=x[m]; E+=(long long)w[m]*s*s; }
  return E;
}
static void save(){
  FILE*fo=fopen(outp,"wb"); for(int t=1;t<=N;t++) fputc(x[t]==1?'+':'-',fo); fputc('\n',fo); fclose(fo);
}
static void applyp(int pi){ int p=primes[pi]; for(int k=0;k<pcnt[pi];k++) x[plist[pi][k]]=-x[plist[pi][k]]; }
int main(int argc,char**argv){
  double tlimit=argc>1?atof(argv[1]):10.0;
  double T0=argc>2?atof(argv[2]):100.0, T1=argc>3?atof(argv[3]):0.01;
  rs=argc>4?strtoull(argv[4],0,10):12345;
  outp=argc>5?argv[5]:"best_pm.txt";
  for(int i=2;i<=N;i++){int ok=1;for(int j=2;j*j<=i;j++)if(i%j==0){ok=0;break;}
    if(ok){primes[np]=i;np++;}}
  for(int pi=0;pi<np;pi++){int p=primes[pi],cnt=0;
    for(int i=p;i<=N;i+=p){ // need divisibility by p, not just multiple: i%p==0 ok
      plist[pi][cnt++]=i; }
    pcnt[pi]=cnt;}
  for(int m=1;m<=N;m++) w[m]=N/m;
  for(int pi=0;pi<np;pi++) c[pi]=-1;
  memset(x,0,sizeof(x)); for(int i=1;i<=N;i++)x[i]=1;
  for(int pi=0;pi<np;pi++) applyp(pi);
  bestE=energy(); memcpy(bestc,c,sizeof(c)); save();
  fprintf(stderr,"start E=%lld\n",bestE);
  clock_t start=clock();
  long long it=0,acc=0;
  double T=T0;
  for(;;){
    if((it&0x3FF)==0){ double el=(double)(clock()-start)/CLOCKS_PER_SEC; if(el>tlimit)break; T=T0*pow(T1/T0,el/tlimit);}
    int pi=(int)(rndd()*np); if(pi>=np)pi=np-1;
    applyp(pi); long long e2=energy();
    long long dE=e2-(long long)0;
    // need current E
    static long long cur=-1; if(cur<0)cur=bestE;
    dE=e2-cur;
    if(dE<=0 || rndd()<exp(-(double)dE/T)){ cur=e2; acc++; c[pi]=-c[pi];
      if(cur<bestE){bestE=cur;memcpy(bestc,c,sizeof(c));save();}
    } else { applyp(pi); }
    it++;
  }
  printf("best=%lld iters=%lld acc=%lld\n",bestE,it,acc);
  return 0;
}
