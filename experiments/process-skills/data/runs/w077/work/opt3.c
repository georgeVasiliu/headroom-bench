#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline double rnd(){return (xr()>>11)*(1.0/9007199254740992.0);}
int w[N+1],primes[200],np=0,pid[N+1],spf[N+1];
int oddlist[200][700],oddcnt[200];
int f[N+1],Fp[N+1],signp[200];
long long EfromF(){long long e=0;for(int m=1;m<=N;m++)e+=(long long)w[m]*Fp[m]*Fp[m];return e;}
void recomputeF(){int t=0;for(int m=1;m<=N;m++){t+=f[m];Fp[m]=t;}}
void buildF(){f[1]=1;for(int n=2;n<=N;n++){int m=n,v=1;while(m>1){int p=spf[m],e=0;while(m%p==0){m/=p;e++;}if(e&1)v*=signp[pid[p]];}f[n]=v;}recomputeF();}
void flipj(int j){for(int k=0;k<oddcnt[j];k++)f[oddlist[j][k]]=-f[oddlist[j][k]];signp[j]=-signp[j];}
void save_sol(const char*path,int*seq){FILE*fp=fopen(path,"w");for(int i=1;i<=N;i++)fputc(seq[i]>0?'+':'-',fp);fputc('\n',fp);fclose(fp);}
long long bestglobal; int bestsign[200];
void report(int tag){
  buildF(); long long e=EfromF();
  if(e<bestglobal){bestglobal=e;memcpy(bestsign,signp,sizeof(signp));save_sol("best_prime.txt",f);printf("NEW %lld (tag %d)\n",e,tag);fflush(stdout);}
}
int main(int argc,char**argv){
  double timelimit=atof(argv[1]);
  for(int m=1;m<=N;m++)w[m]=N/m;
  for(int i=2;i<=N;i++){int ok=1;for(int j=2;j*j<=i;j++)if(i%j==0){ok=0;break;}if(ok){pid[i]=np;primes[np++]=i;}}
  for(int i=2;i<=N;i++)spf[i]=i;
  for(int i=2;i*i<=N;i++)if(spf[i]==i)for(int j=i*i;j<=N;j+=i)if(spf[j]==j)spf[j]=i;
  for(int j=0;j<np;j++){int p=primes[j];oddcnt[j]=0;for(int n=p;n<=N;n+=p){int m=n,e=0;while(m%p==0){m/=p;e++;}if(e&1)oddlist[j][oddcnt[j]++]=n;}}
  // load best known if exists
  FILE*fp=fopen("best_prime.txt","r");
  bestglobal=1LL<<60;
  if(fp){int c,i=1;int seq[N+1];while((c=fgetc(fp))!=EOF&&i<=N){if(c=='+'){seq[i]=1;i++;}else if(c=='-'){seq[i]=-1;i++;}}fclose(fp);
    if(i==N+1){ // derive signs: sign_p = seq[p]  (complete multiplicative, prime p)
      for(int j=0;j<np;j++)signp[j]=seq[primes[j]];
      buildF(); long long e=EfromF(); bestglobal=e; memcpy(bestsign,signp,sizeof(signp)); printf("loaded E=%lld\n",e);}
  }
  clock_t t0=clock();
  long long iter=0;
  // start signs
  if(bestglobal>=(1LL<<59)) for(int j=0;j<np;j++)signp[j]=(rnd()<0.5)?1:-1; else memcpy(signp,bestsign,sizeof(signp));
  while((double)(clock()-t0)/CLOCKS_PER_SEC<timelimit){
    iter++;
    // perturbation: flip 1..5 random primes
    int k=1+(int)(rnd()*4);
    int flipd[8]; for(int a=0;a<k;a++){int j=(int)(rnd()*np);if(j>=np)j=np-1;flipd[a]=j;flipj(j);}
    // brief annealing
    buildF(); long long e=EfromF();
    int steps=2000+(int)(rnd()*8000);
    double T0=2.0+rnd()*4, T1=0.05;
    for(int it=0;it<steps;it++){
      double T=T0*pow(T1/T0,(double)it/steps);
      int j=(int)(rnd()*np); if(j>=np)j=np-1;
      flipj(j); recomputeF(); long long e2=EfromF();
      if(e2<=e||rnd()<exp(-(double)(e2-e)/T)){e=e2;} else {flipj(j);recomputeF();}
    }
    // local search: 1-flip, then 2-flip, then 3-flip
    int improved=1;
    while(improved){improved=0;
      for(int a=0;a<np;a++){flipj(a);recomputeF();long long e2=EfromF();if(e2<e){e=e2;improved=1;}else{flipj(a);recomputeF();}}
      for(int a=0;a<np;a++)for(int b=a+1;b<np;b++){flipj(a);flipj(b);recomputeF();long long e2=EfromF();if(e2<e){e=e2;improved=1;}else{flipj(a);flipj(b);recomputeF();}}
      if(!improved) for(int a=0;a<np;a++)for(int b=a+1;b<np;b++)for(int c=b+1;c<np;c++){flipj(a);flipj(b);flipj(c);recomputeF();long long e2=EfromF();if(e2<e){e=e2;improved=1;}else{flipj(a);flipj(b);flipj(c);recomputeF();}}
    }
    if(e<bestglobal){bestglobal=e;memcpy(bestsign,signp,sizeof(signp));save_sol("best_prime.txt",f);printf("iter %lld NEW %lld\n",iter,e);fflush(stdout);}
    else { memcpy(signp,bestsign,sizeof(signp)); buildF(); }
  }
  printf("FINAL %lld\n",bestglobal);
  return 0;
}
