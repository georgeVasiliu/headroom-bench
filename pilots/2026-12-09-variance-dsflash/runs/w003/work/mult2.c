#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int spf[N+1], primes[200], np=0;
static int fs[200], f[N+1];
static unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static long long evalE(){
  f[1]=1;
  for(int i=2;i<=N;i++) f[i]=f[i/spf[i]]*f[spf[i]];
  long long e=0; int a=0;
  for(int m=1;m<=N;m++){ a+=f[m]; e += (long long)(N/m)*a*a; }
  return e;
}
static void setsigns(int*fs2){ for(int i=0;i<np;i++){fs[i]=fs2[i]; f[primes[i]]=fs[i];} }
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):20.0;
  rs=argc>2?strtoull(argv[2],0,10)*2654435761ULL+88172645463325252ULL:99;
  for(int i=0;i<=N;i++) spf[i]=i;
  for(int i=2;i*i<=N;i++) if(spf[i]==i) for(int j=i*i;j<=N;j+=i) if(spf[j]==j) spf[j]=i;
  for(int i=2;i<=N;i++) if(spf[i]==i) primes[np++]=i;
  clock_t t0=clock();
  int bestf[200],curf[200]; long long bestE=1LL<<62;
  // start from file if exists
  FILE*fi=fopen("bestmult.txt","r");
  if(fi){char buf[1024]; if(fgets(buf,1024,fi)){ for(int i=1;i<=N;i++) f[i]= buf[i-1]=='+'?1:-1; } fclose(fi);}
  else { for(int i=1;i<=N;i++) f[i]=1; }
  for(int i=0;i<np;i++){ int p=primes[i]; fs[i]=f[p]; }
  long long E=evalE(); memcpy(curf,fs,sizeof(fs)); memcpy(bestf,fs,sizeof(fs)); bestE=E;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tl) break;
    // best-improvement descent
    int improved=1;
    while(improved){
      improved=0;
      for(int k=0;k<np;k++){
        fs[k]=-fs[k]; f[primes[k]]=fs[k];
        long long E2=evalE();
        if(E2<E){ E=E2; improved=1; memcpy(curf,fs,sizeof(fs));
          if(E<bestE){bestE=E;memcpy(bestf,fs,sizeof(fs));}
        } else { fs[k]=-fs[k]; f[primes[k]]=fs[k]; }
        if((double)(clock()-t0)/CLOCKS_PER_SEC>tl) break;
      }
    }
    // perturb
    int cnt=1+rndi(4);
    for(int c=0;c<cnt;c++){int k=rndi(np); curf[k]=-curf[k];}
    setsigns(curf); E=evalE();
    if(E<bestE){bestE=E;memcpy(bestf,curf,sizeof(curf));}
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tl) break;
  }
  setsigns(bestf); evalE();
  printf("BEST %lld\n",bestE);
  FILE*fo=fopen("bestmult.txt","w");
  for(int i=1;i<=N;i++) fputc(f[i]>0?'+':'-',fo); fputc('\n',fo); fclose(fo);
  return 0;
}
