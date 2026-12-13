#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+1], M[N+1], off[N+1];
static int *Qbase;
static int divs[N+1][40], ndiv[N+1];
static int MAXQ;
static long long Ecur;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}

static void initseq(){
  M[0]=0;
  for(int d=1;d<=N;d++){M[d]=N/d;ndiv[d]=0;}
  for(int d=1;d<=N;d++)for(int j=d;j<=N;j+=d)divs[j][ndiv[j]++]=d;
  off[0]=0;for(int d=1;d<=N;d++)off[d]=off[d-1]+M[d-1]+1;
  MAXQ=off[N]+M[N]+1;
  Qbase=malloc(sizeof(int)*MAXQ);
}
// rebuild Q from x
static void rebuild(){
  for(int d=1;d<=N;d++){
    int *q=Qbase+off[d]; int t=0; long long s=0;
    q[0]=0;
    for(int m=1;m<=M[d];m++){t+=x[m*d]; s+=t; q[m]=t; /*store P*/}
    // convert to prefix sums of P
    long long acc=0; for(int m=1;m<=M[d];m++){acc+=q[m]; q[m]=acc;}
  }
  Ecur=0;
  for(int d=1;d<=N;d++){
    int *q=Qbase+off[d];
    for(int m=1;m<=M[d];m++){
      long long P = q[m] - (m>1?q[m-1]:0);
      Ecur += P*P;
    }
  }
}
static long long calcE(){
  long long e=0;
  for(int d=1;d<=N;d++){
    int *q=Qbase+off[d];
    for(int m=1;m<=M[d];m++){
      long long P = q[m] - (m>1?q[m-1]:0);
      e += P*P;
    }
  }
  return e;
}
// returns delta E for flipping j and applies it
static long long flip(int j){
  int delta = -2*x[j];
  long long dE=0;
  int *dv=divs[j]; int nd=ndiv[j];
  for(int i=0;i<nd;i++){
    int d=dv[i]; int k=j/d; int *q=Qbase+off[d]; int Md=M[d];
    long long T = (long long)q[Md] - (k>1?(long long)q[k-1]:0);
    dE += 2LL*delta*T + 4LL*(Md-k+1);
    // Q[i] += delta*(i-k+1) for i>=k
    for(int m=k;m<=Md;m++) q[m] += (int)(delta*(m-k+1));
  }
  x[j]=-x[j];
  Ecur+=dE;
  return dE;
}
int main(int argc,char**argv){
  double tl = argc>1?atof(argv[1]):20.0;
  unsigned long long seed = argc>2?strtoull(argv[2],0,10):12345;
  rs = seed*2654435761ULL+88172645463325252ULL;
  initseq();
  int *bestx=malloc(sizeof(int)*(N+1));
  long long bestE=1LL<<62;
  clock_t t0=clock();
  int restart=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tl) break;
    // random init
    for(int i=1;i<=N;i++) x[i]= (rnd()&1)?1:-1;
    rebuild();
    if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(int)*(N+1));}
    // SA cycles
    double T0=8.0, T1=0.3;
    int cyc=4000000;
    for(int it=0;it<cyc;it++){
      double frac=(double)(it%200000)/200000.0;
      double T=T0*pow(T1/T0,frac);
      int j=1+rndi(N);
      long long before=Ecur;
      long long dE=flip(j);
      if(dE>0){
        double p=exp(-(double)dE/T);
        if((double)(rnd()>>11)/9007199254740992.0 >= p){
          // revert
          flip(j);
        }
      }
      if(Ecur<bestE){bestE=Ecur;memcpy(bestx,x,sizeof(int)*(N+1));
        FILE*f=fopen("best.txt","w");
        for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
        fputc('\n',f); fclose(f);
        fprintf(stderr,"new best %lld at %.1fs\n",bestE,(double)(clock()-t0)/CLOCKS_PER_SEC);
      }
      if((it&1023)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tl){break;}
    }
  }
  printf("BEST %lld\n",bestE);
  FILE*f=fopen("best.txt","w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  return 0;
}
