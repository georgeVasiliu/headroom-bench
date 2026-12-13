#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 650
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline double rnd(){return (xr()>>11)*(1.0/9007199254740992.0);}

int w[N+1];
int primes[200],np=0;
int pid[N+1];            // prime index of n if prime else -1
int fac[201][8], fexp[201][8], nfac[201]; // factorization for each prime index
int oddlist[200][700], oddcnt[200];
int f[N+1], Fp[N+1];
int signp[200];

long long EfromF(){long long e=0;for(int m=1;m<=N;m++)e+=(long long)w[m]*Fp[m]*Fp[m];return e;}
void recomputeF(){int t=0;for(int m=1;m<=N;m++){t+=f[m];Fp[m]=t;}}
void buildF(){ f[1]=1;
  for(int n=2;n<=N;n++){int m=n,v=1;
    while(m>1){int j=pid[m]; /* m may be composite? we need smallest prime */ break;}
  }
}
// proper build using spf
int spf[N+1];
void buildF2(){ f[1]=1;
  for(int n=2;n<=N;n++){int m=n,v=1;while(m>1){int p=spf[m];int e=0;while(m%p==0){m/=p;e++;} if(e&1) v*=signp[pid[p]];} f[n]=v;}
  recomputeF();
}
void save_sol(const char*path,int*seq){FILE*fp=fopen(path,"w");for(int i=1;i<=N;i++)fputc(seq[i]>0?'+':'-',fp);fputc('\n',fp);fclose(fp);}

int main(int argc,char**argv){
  for(int m=1;m<=N;m++) w[m]=N/m;
  for(int i=2;i<=N;i++){int ok=1;for(int j=2;j*j<=i;j++)if(i%j==0){ok=0;break;}if(ok){pid[i]=np;primes[np++]=i;}}
  for(int i=2;i<=N;i++) spf[i]=i;
  for(int i=2;i*i<=N;i++) if(spf[i]==i) for(int j=i*i;j<=N;j+=i) if(spf[j]==j) spf[j]=i;
  for(int j=0;j<np;j++){int p=primes[j];oddcnt[j]=0;for(int n=p;n<=N;n+=p){int m=n,e=0;while(m%p==0){m/=p;e++;}if(e&1)oddlist[j][oddcnt[j]++]=n;}}
  double T0=atof(argv[1]),T1=atof(argv[2]); long long iters=atoll(argv[3]); int restarts=atoi(argv[4]);
  long long seed=atoll(argv[5]); rngs^=seed*2654435761ULL+12345;
  long long bestglobal=1LL<<60; int bestseq[N+1]; int bestsign[200];
  for(int r=0;r<restarts;r++){
    for(int j=0;j<np;j++) signp[j]=(rnd()<0.5)?1:-1;
    buildF2(); long long e=EfromF();
    long long beste=e; int besign[200]; memcpy(besign,signp,sizeof(signp));
    for(long long it=0;it<iters;it++){
      double T=T0*pow(T1/T0,(double)it/(double)iters);
      int j=(int)(rnd()*np); if(j>=np)j=np-1;
      for(int k=0;k<oddcnt[j];k++) f[oddlist[j][k]]=-f[oddlist[j][k]];
      signp[j]=-signp[j];
      recomputeF(); long long e2=EfromF();
      if(e2<=e||rnd()<exp(-(double)(e2-e)/T)){ e=e2; }
      else { for(int k=0;k<oddcnt[j];k++) f[oddlist[j][k]]=-f[oddlist[j][k]]; signp[j]=-signp[j]; recomputeF(); }
      if(e<beste){beste=e;memcpy(besign,signp,sizeof(signp));}
    }
    // restore best of this restart, then local search
    memcpy(signp,besign,sizeof(signp)); buildF2(); e=EfromF();
    int improved=1;
    while(improved){improved=0;
      for(int j=0;j<np;j++){
        for(int k=0;k<oddcnt[j];k++) f[oddlist[j][k]]=-f[oddlist[j][k]]; signp[j]=-signp[j];
        recomputeF(); long long e2=EfromF();
        if(e2<e){e=e2;improved=1;} else {for(int k=0;k<oddcnt[j];k++) f[oddlist[j][k]]=-f[oddlist[j][k]];signp[j]=-signp[j];recomputeF();}
      }
    }
    if(e<bestglobal){bestglobal=e;memcpy(bestseq+1,f+1,sizeof(int)*N);save_sol("best_prime.txt",f);printf("r=%d E=%lld\n",r,bestglobal);fflush(stdout);}
  }
  printf("FINAL %lld\n",bestglobal);
  return 0;
}
