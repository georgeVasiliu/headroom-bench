#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define N 650
int x[N+2],w[N+2];
int np,mlen[200],mask[200][700],bit[200];
static unsigned long long rs=999999999999ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd01(){return (rnd()>>11)*(1.0/9007199254740992.0);}
void build(){np=0;
  for(int p=2;p<=N;p++){int is=1;for(int q=2;q*q<=p;q++)if(p%q==0){is=0;break;}
    if(is){mlen[np]=0;
      for(int n=p;n<=N;n+=p){int t=n,e=0;while(t%p==0){t/=p;e++;}if(e&1)mask[np][mlen[np]++]=n;}
      np++;}}
  for(int m=1;m<=N;m++)w[m]=N/m;}
void setx(){for(int n=1;n<=N;n++)x[n]=1;
  for(int i=0;i<np;i++)if(bit[i])for(int t=0;t<mlen[i];t++)x[mask[i][t]]=-x[mask[i][t]];}
long long energy(){long long s=0,e=0;for(int m=1;m<=N;m++){s+=x[m];e+=(long long)w[m]*s*s;}return e;}
long long gbest;int gx[N+2];
void tryrec(long long e){if(e<gbest){gbest=e;memcpy(gx,x,sizeof(x));
  FILE*f=fopen("/work/mult_best.txt","w");for(int i=1;i<=N;i++)fputc(gx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
  printf("  new best %lld\n",gbest);fflush(stdout);}}
long long descend1(){setx();long long e=energy();int imp=1;
  while(imp){imp=0;for(int i=0;i<np;i++){bit[i]^=1;setx();long long e2=energy();
      if(e2<e){e=e2;imp=1;}else{bit[i]^=1;setx();}}}return e;}
long long twoopt(){setx();long long e=energy();int imp=1;
  while(imp){imp=0;
    for(int i=0;i<np&&!imp;i++)for(int j=i+1;j<np;j++){
      bit[i]^=1;bit[j]^=1;setx();long long e2=energy();
      if(e2<e){e=e2;imp=1;break;}else{bit[i]^=1;bit[j]^=1;setx();}
    }}
  return e;}
int main(int argc,char**argv){
  build();
  long long restarts=argc>1?atoll(argv[1]):4000;
  long long sait=argc>2?atoll(argv[2]):3000000;
  int nsa=argc>3?atoi(argv[3]):8;
  gbest=1LL<<60;
  for(long long r=0;r<restarts;r++){
    for(int i=0;i<np;i++)bit[i]=(rnd()&1);
    long long e=descend1();tryrec(e);
  }
  printf("multistart best %lld\n",gbest);fflush(stdout);
  for(int s=0;s<nsa;s++){
    if(s==0){/* start from gbest bits */ 
      /* reconstruct bits from gx: not stored; instead start random-with-bias: use best found bits via file? simpler: random */
      for(int i=0;i<np;i++)bit[i]=(rnd()&1);
    } else for(int i=0;i<np;i++)bit[i]=(rnd()&1);
    setx();long long e=energy();
    double T0=300,T1=0.4;
    for(long long it=0;it<sait;it++){
      double T=T0*pow(T1/T0,(double)it/sait);
      int i=(int)(rnd()%np);bit[i]^=1;setx();long long e2=energy();
      if(e2<=e||rnd01()<exp(-(double)(e2-e)/T)){e=e2;if(e<gbest)tryrec(e);}
      else{bit[i]^=1;setx();}
    }
    e=descend1();if(e<gbest)tryrec(e);
    e=twoopt();if(e<gbest)tryrec(e);
    e=descend1();if(e<gbest)tryrec(e);
    printf("sa%d -> %lld best %lld\n",s,e,gbest);fflush(stdout);
  }
  printf("BEST %lld\n",gbest);return 0;}
