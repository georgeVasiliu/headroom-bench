#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+1], L[N+1], S[N+1][N+2];
static long long E;
static int divs[N+1][24], ndiv[N+1];
static unsigned long long rngstate;
static inline unsigned long long rnd64(void){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline double rnd01(void){return (rnd64()>>11)*(1.0/9007199254740992.0);}
static void build(void){E=0;for(int d=1;d<=N;d++){int l=L[d],t=0;for(int m=1;m<=l;m++){t+=x[m*d];S[d][m]=t;E+=(long long)t*t;}}}
static inline long long delta(int i){long long dl=0;int xi=x[i];
  for(int k=0;k<ndiv[i];k++){int d=divs[i][k],st=i/d,l=L[d],*sd=S[d];
    for(int m=st;m<=l;m++){int s=sd[m],ns=s-2*xi;dl+=(long long)(ns*ns-s*s);}}
  return dl;}
static inline void doflip(int i,long long dl){int xi=x[i];
  for(int k=0;k<ndiv[i];k++){int d=divs[i][k],st=i/d,l=L[d],*sd=S[d];
    for(int m=st;m<=l;m++)sd[m]-=2*xi;}
  x[i]=-xi;E+=dl;}
static void writebest(const char*fn,const int*bx){FILE*f=fopen(fn,"w");for(int i=1;i<=N;i++)fputc(bx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static int bestx[N+1]; static long long bestE;
static inline void trybest(void){if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));}}
static void descend(void){for(int pass=0;pass<300;pass++){int imp=0;for(int i=1;i<=N;i++){long long dl=delta(i);if(dl<0){doflip(i,dl);imp=1;trybest();}}if(!imp)break;}}
int main(int argc,char**argv){
  double tb=argc>1?atof(argv[1]):20.0;
  rngstate=argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
  if(!rngstate)rngstate=99;
  double T0=argc>3?atof(argv[3]):60.0;
  for(int d=1;d<=N;d++)L[d]=N/d;
  for(int i=1;i<=N;i++){ndiv[i]=0;for(int d=1;d<=i;d++)if(i%d==0)divs[i][ndiv[i]++]=d;}
  bestE=2000000000LL;clock_t t0=clock();long long steps=0;int run=0;
  double T1=0.02;long long iters=800000;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tb){
    run++;
    if(run%2==1 || bestE>1000000){
      int mode=run%6;
      for(int i=1;i<=N;i++){
        if(mode==0)x[i]=(rnd64()&1)?1:-1;
        else if(mode==1)x[i]=(i&1)?1:-1;
        else if(mode==2)x[i]=((i%4)<2)?1:-1;
        else if(mode==3)x[i]=((i%8)<4)?1:-1;
        else if(mode==4)x[i]=((i%16)<8)?1:-1;
        else x[i]=(rnd64()&1)?1:-1;
      }
      if(mode>=1&&mode<=4){for(int t=0;t<N/8;t++){int i=1+(int)(rnd64()%N);x[i]=-x[i];}}
      build();
      double Tt=T0,cool=pow(T1/T0,1.0/iters);
      for(long long it=0;it<iters;it++){
        int i=1+(int)(rnd64()%N);
        long long dl=delta(i);
        if(dl<=0||rnd01()<exp(-(double)dl/Tt))doflip(i,dl);
        Tt*=cool;steps++;trybest();
      }
      descend();trybest();
    } else {
      /* ILS from best */
      memcpy(x,bestx,sizeof(x)); build();
      int k=2+(int)(rnd64()%12);
      for(int t=0;t<k;t++){int i=1+(int)(rnd64()%N);long long dl=delta(i);doflip(i,dl);}
      descend();trybest();
    }
    if(run<=3||run%20==0){fprintf(stderr,"run %d E=%lld best=%lld t=%.1f\n",run,E,bestE,(double)(clock()-t0)/CLOCKS_PER_SEC);writebest("best.txt",bestx);}
  }
  writebest("best.txt",bestx);
  fprintf(stderr,"FINAL bestE=%lld steps=%lld runs=%d\n",bestE,steps,run);
  printf("%lld\n",bestE);return 0;
}
