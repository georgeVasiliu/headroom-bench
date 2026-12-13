#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int W[N+1][N+1];
static int g_[N+1];
static signed char x[N+1];
static signed char bestx[N+1];
static long long bestE=(long long)1e18;
static unsigned long long rs;
static inline unsigned int rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>33); }
static inline double rndd(){ return (rnd()&0xFFFFFF)*(1.0/16777216.0); }
#define TAB 20000
static double probs[TAB];
static inline void rebuild(double T){ for(int k=0;k<TAB;k++) probs[k]=exp(-(double)k/T); }
static inline int acc(int delta,double T){ if(delta<=0)return 1; if(delta<TAB) return rndd()<probs[delta]; return rndd()<exp(-(double)delta/T); }
static long long curE;
static void flip(int p){ int xp=x[p]; int delta=-4*(xp*g_[p]-W[p][p]); x[p]=-xp; int d2=2*x[p]; int*Wp=W[p]; for(int q=1;q<=N;q++) g_[q]+=d2*Wp[q]; curE+=delta; }
static long long computeE(void){ long long E=0; for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];E+=(long long)t*t;}} return E; }
static void descend(void){ int im=1; while(im){im=0;for(int p=1;p<=N;p++){int delta=-4*(x[p]*g_[p]-W[p][p]); if(delta<0){flip(p);im=1;}}}}
static void descend2(void){ int im=1; while(im){im=0;for(int p=1;p<=N;p++){int xp=x[p],gp=g_[p];for(int q=p+1;q<=N;q++){int d=-4*(xp*gp-W[p][p]+x[q]*g_[q]-W[q][q])+8*xp*x[q]*W[p][q]; if(d<0){flip(p);flip(q);im=1;goto nx;}} nx:;}}}
static void savebest(void){ FILE*f=fopen("best.txt","w"); for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); fprintf(stderr,"E=%lld score=%lld\n",bestE,1000000000LL/bestE); }
int main(int argc,char**argv){
  rs=argc>1?strtoull(argv[1],0,10):12345; if(!rs)rs=88172645463325252ULL;
  long long total=argc>2?atoll(argv[2]):10000000;
  long long per=argc>3?atoll(argv[3]):2000000;
  double T0=argc>4?atof(argv[4]):40000;
  double T1=argc>5?atof(argv[5]):100;
  for(int d=1;d<=N;d++){int L=N/d;for(int i=1;i<=L;i++)for(int j=1;j<=L;j++){int mx=i>j?i:j;W[i*d][j*d]+=L-mx+1;}}
  long long done=0; int r=0;
  while(done<total){
    for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;
    for(int p=1;p<=N;p++){int s=0;for(int q=1;q<=N;q++)s+=x[q]*W[p][q];g_[p]=s;}
    curE=computeE();
    double T=T0,cool=pow(T1/T0,1.0/per); rebuild(T);
    for(long long it=0;it<per;it++){
      int p=1+rnd()%N; int xp=x[p];
      int delta=-4*(xp*g_[p]-W[p][p]);
      if(acc(delta,T)){ x[p]=-xp; int d2=2*x[p]; int*Wp=W[p]; for(int q=1;q<=N;q++)g_[q]+=d2*Wp[q]; curE+=delta; }
      T*=cool; if((it&4095)==4095) rebuild(T);
    }
    descend(); descend2(); descend();
    if(curE<bestE){bestE=curE;memcpy(bestx,x,N+1);savebest();}
    done+=per; r++;
  }
  printf("BEST %lld score=%lld\n",bestE,1000000000LL/bestE);
  return 0;
}
