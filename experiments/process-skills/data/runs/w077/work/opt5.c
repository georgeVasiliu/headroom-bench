#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
#define MAXP 200
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline double rnd(){return (xr()>>11)*(1.0/9007199254740992.0);}
int w[N+1],primes[MAXP],np=0,pid[N+1],spf[N+1];
int oddlist[MAXP][700],oddcnt[MAXP];
unsigned char isodd[MAXP][N+1];
int f[N+1],Fp[N+1],signp[MAXP];
int D[MAXP][N+1];
long long A[MAXP],B[MAXP],G[MAXP][MAXP];
long long Ecur;
void rebuild(){
  f[1]=1;for(int n=2;n<=N;n++){int m=n,v=1;while(m>1){int p=spf[m],e=0;while(m%p==0){m/=p;e++;}if(e&1)v*=signp[pid[p]];}f[n]=v;}
  int t=0;for(int m=1;m<=N;m++){t+=f[m];Fp[m]=t;}
  Ecur=0;for(int m=1;m<=N;m++)Ecur+=(long long)w[m]*Fp[m]*Fp[m];
  for(int j=0;j<np;j++){int s=0;D[j][0]=0;for(int m=1;m<=N;m++){if(isodd[j][m])s+=f[m];D[j][m]=s;}}
  for(int j=0;j<np;j++){long long a=0,b=0;for(int m=1;m<=N;m++){a+=(long long)w[m]*Fp[m]*D[j][m];b+=(long long)w[m]*D[j][m]*D[j][m];}A[j]=a;B[j]=b;}
  for(int j=0;j<np;j++)for(int k=j+1;k<np;k++){long long g=0;for(int m=1;m<=N;m++)g+=(long long)w[m]*D[j][m]*D[k][m];G[j][k]=g;}
}
void save_sol(const char*path,int*seq){FILE*fp=fopen(path,"w");for(int i=1;i<=N;i++)fputc(seq[i]>0?'+':'-',fp);fputc('\n',fp);fclose(fp);}
void applymove(int*S,int k){for(int a=0;a<k;a++){int j=S[a];for(int t=0;t<oddcnt[j];t++)f[oddlist[j][t]]=-f[oddlist[j][t]];signp[j]=-signp[j];}}
// delta for subset S (size k): -4*sumA + 4*(sumB + 2*sumG)
long long delta(int*S,int k){long long sa=0,sb=0,sg=0;for(int a=0;a<k;a++){sa+=A[S[a]];sb+=B[S[a]];}for(int a=0;a<k;a++)for(int b=a+1;b<k;b++)sg+=G[S[a]][S[b]];return -4*sa+4*(sb+2*sg);}
long long bestglobal; int bestsign[MAXP];
int main(int argc,char**argv){
  double timelimit=atof(argv[1]); int maxk=atoi(argv[2]);
  for(int m=1;m<=N;m++)w[m]=N/m;
  for(int i=2;i<=N;i++){int ok=1;for(int j=2;j*j<=i;j++)if(i%j==0){ok=0;break;}if(ok){pid[i]=np;primes[np++]=i;}}
  for(int i=2;i<=N;i++)spf[i]=i;
  for(int i=2;i*i<=N;i++)if(spf[i]==i)for(int j=i*i;j<=N;j+=i)if(spf[j]==j)spf[j]=i;
  memset(isodd,0,sizeof(isodd));
  for(int j=0;j<np;j++){int p=primes[j];oddcnt[j]=0;for(int n=p;n<=N;n+=p){int m=n,e=0;while(m%p==0){m/=p;e++;}if(e&1){oddlist[j][oddcnt[j]++]=n;isodd[j][n]=1;}}}
  FILE*fp=fopen("best_prime.txt","r"); bestglobal=1LL<<60;
  if(fp){int c,i=1,seq[N+1];while((c=fgetc(fp))!=EOF&&i<=N){if(c=='+'){seq[i]=1;i++;}else if(c=='-'){seq[i]=-1;i++;}}fclose(fp);
    if(i==N+1){for(int j=0;j<np;j++)signp[j]=seq[primes[j]];rebuild();bestglobal=Ecur;memcpy(bestsign,signp,sizeof(signp));printf("loaded E=%lld\n",Ecur);}}
  if(bestglobal>=(1LL<<59)){for(int j=0;j<np;j++)signp[j]=(rnd()<0.5)?1:-1;rebuild();}
  clock_t t0=clock(); long long iters=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<timelimit){
    iters++;
    // kick: flip 1..3 random primes
    int nk; if(rnd()<0.35){for(int j=0;j<np;j++)signp[j]=(rnd()<0.5)?1:-1;}else{nk=3+(int)(rnd()*12); for(int a=0;a<nk;a++){int j=(int)(rnd()*np);if(j>=np)j=np-1;signp[j]=-signp[j];}}
    rebuild();
    // descent
    int S[8];
    for(;;){
      long long bestd=0; int bestk=0,bestS[8];
      for(int j=0;j<np;j++){S[0]=j;long long d=delta(S,1);if(d<bestd){bestd=d;bestk=1;bestS[0]=j;}}
      for(int a=0;a<np;a++)for(int b=a+1;b<np;b++){S[0]=a;S[1]=b;long long d=delta(S,2);if(d<bestd){bestd=d;bestk=2;bestS[0]=a;bestS[1]=b;}}
      if(maxk>=3)for(int a=0;a<np;a++)for(int b=a+1;b<np;b++)for(int c=b+1;c<np;c++){S[0]=a;S[1]=b;S[2]=c;long long d=delta(S,3);if(d<bestd){bestd=d;bestk=3;bestS[0]=a;bestS[1]=b;bestS[2]=c;}}
      if(maxk>=4)for(int a=0;a<np;a++)for(int b=a+1;b<np;b++)for(int c=b+1;c<np;c++)for(int d4=c+1;d4<np;d4++){S[0]=a;S[1]=b;S[2]=c;S[3]=d4;long long d=delta(S,4);if(d<bestd){bestd=d;bestk=4;bestS[0]=a;bestS[1]=b;bestS[2]=c;bestS[3]=d4;}}
      if(bestk==0)break;
      applymove(bestS,bestk); rebuild();
    }
    if(Ecur<bestglobal){bestglobal=Ecur;memcpy(bestsign,signp,sizeof(signp));save_sol("best_prime.txt",f);printf("iter %lld NEW %lld\n",iters,Ecur);fflush(stdout);}
    else memcpy(signp,bestsign,sizeof(signp));
  }
  printf("FINAL %lld iters %lld\n",bestglobal,iters);
  return 0;
}
