#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define N 650
int x[N+2],w[N+2];
int np,pr[200],mlen[200],mask[200][700],bit[200];
static unsigned long long rs=12345678901234567ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd01(){return (rnd()>>11)*(1.0/9007199254740992.0);}
void build(){
  np=0;
  for(int p=2;p<=N;p++){int is=1;for(int q=2;q*q<=p;q++)if(p%q==0){is=0;break;}
    if(is){pr[np]=p;mlen[np]=0;
      for(int n=p;n<=N;n+=p){int t=n,e=0;while(t%p==0){t/=p;e++;} if(e&1)mask[np][mlen[np]++]=n;}
      np++;}}
  for(int m=1;m<=N;m++)w[m]=N/m;
}
void setx(){for(int n=1;n<=N;n++)x[n]=1;
  for(int i=0;i<np;i++)if(bit[i])for(int t=0;t<mlen[i];t++)x[mask[i][t]]=-x[mask[i][t]];}
long long energy(){long long s=0,e=0;for(int m=1;m<=N;m++){s+=x[m];e+=(long long)w[m]*s*s;}return e;}
long long gbest;int gx[N+2];int gbit[200];
void sav(const char*fn){FILE*f=fopen(fn,"w");for(int i=1;i<=N;i++)fputc(gx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
void tryrec(long long e){if(e<gbest){gbest=e;memcpy(gx,x,sizeof(x));memcpy(gbit,bit,sizeof(bit));}}
int main(int argc,char**argv){
  build();
  long long restarts=argc>1?atoll(argv[1]):2000;
  long long sait=argc>2?atoll(argv[2]):2000000;
  gbest=1LL<<60;
  for(long long r=0;r<restarts;r++){
    for(int i=0;i<np;i++)bit[i]=(rnd()&1);
    setx();long long e=energy();
    int imp=1;
    while(imp){imp=0;
      for(int i=0;i<np;i++){bit[i]^=1;setx();long long e2=energy();
        if(e2<e){e=e2;imp=1;}else{bit[i]^=1;setx();}}
    }
    tryrec(e);
    if((r&255)==0){printf("r%lld best %lld cur %lld\n",r,gbest,e);fflush(stdout);}
  }
  sav("/work/mult_best.txt");
  printf("after multistart BEST %lld\n",gbest);fflush(stdout);
  /* SA from best */
  memcpy(bit,gbit,sizeof(bit));setx();long long e=energy();
  double T0=400,T1=0.7;
  for(long long it=0;it<sait;it++){
    double T=T0*pow(T1/T0,(double)it/sait);
    int i=(int)(rnd()%np);
    bit[i]^=1;setx();long long e2=energy();
    if(e2<=e||rnd01()<exp(-(double)(e2-e)/T)){e=e2;tryrec(e);}else{bit[i]^=1;setx();}
    if((it&0xFFFFF)==0){printf("sa it%lld cur %lld best %lld\n",it,e,gbest);fflush(stdout);sav("/work/mult_best.txt");}
  }
  /* final hillclimb */
  {int imp=1;while(imp){imp=0;for(int i=0;i<np;i++){bit[i]^=1;setx();long long e2=energy();if(e2<e){e=e2;imp=1;tryrec(e);}else{bit[i]^=1;setx();}}}}
  sav("/work/mult_best.txt");
  printf("BEST %lld\n",gbest);
  return 0;
}
