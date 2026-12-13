#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int spf[N+1], primes[200], np=0;
static int fs[200];      /* sign of f(p) */
static int f[N+1], A[N+1];
static unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static long long evalE(){
  for(int i=2;i<=N;i++){ int p=spf[i]; f[i]=f[i/p]*f[p]; }
  f[1]=1;
  long long e=0; int a=0;
  for(int m=1;m<=N;m++){ a+=f[m]; e += (long long)(N/m)*a*a; }
  return e;
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):10.0;
  rs=argc>2?strtoull(argv[2],0,10)*2654435761ULL+88172645463325252ULL:99;
  for(int i=0;i<=N;i++) spf[i]=i;
  for(int i=2;i*i<=N;i++) if(spf[i]==i) for(int j=i*i;j<=N;j+=i) if(spf[j]==j) spf[j]=i;
  for(int i=2;i<=N;i++) if(spf[i]==i) primes[np++]=i;
  fprintf(stderr,"np=%d\n",np);
  clock_t t0=clock();
  int bestf[200]; long long bestE=1LL<<62;
  int iters=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tl) break;
    for(int i=0;i<np;i++) fs[i]=(rnd()&1)?1:-1;
    for(int i=0;i<np;i++) f[primes[i]]=fs[i];
    f[1]=1;
    long long E=evalE();
    /* SA over primes */
    double T=30.0;
    for(int it=0;it<200000;it++){
      T=30.0*pow(0.05/30.0,(double)(it%4000)/4000.0);
      int k=rndi(np);
      fs[k]=-fs[k]; f[primes[k]]=fs[k];
      long long E2=evalE(); iters++;
      long long dE=E2-E;
      if(dE>0 && (double)(rnd()>>11)/9007199254740992.0 >= exp(-(double)dE/T)){
        fs[k]=-fs[k]; f[primes[k]]=fs[k];
      } else E=E2;
      if(E<bestE){bestE=E;memcpy(bestf,fs,sizeof(fs));
        FILE*fp=fopen("bestmult.txt","w");
        for(int i=1;i<=N;i++) fputc(f[i]>0?'+':'-',fp); fputc('\n',fp); fclose(fp);
        fprintf(stderr,"best %lld at %.1fs\n",bestE,(double)(clock()-t0)/CLOCKS_PER_SEC);}
      if((it&255)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tl) break;
    }
  }
  printf("BEST %lld iters %d\n",bestE,iters);
  return 0;
}
