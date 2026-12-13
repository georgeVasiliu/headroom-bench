#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
static int N=178; static int8_t a[256]; static int C[256]; static long long E;
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static void recompute(void){E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=(int)a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}}
static inline void doflip(int i){int ai=a[i];for(int k=1;k<N;k++){int s=0;if(i+k<N)s+=a[i+k];if(i-k>=0)s+=a[i-k];int nc=C[k]-2*ai*s;E+=(long long)nc*nc-(long long)C[k]*C[k];C[k]=nc;}a[i]=-ai;}
static inline long long evald(int i){long long dE=0;for(int k=1;k<N;k++){int d=0;if(i+k<N)d+=a[i]*a[i+k];if(i-k>=0)d+=a[i-k]*a[i];d=-2*d;int nc=C[k]+d;dE+=(long long)nc*nc-(long long)C[k]*C[k];}return dE;}
static uint64_t rs;static inline uint64_t rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
int main(int argc,char**argv){
 double tl=atof(argv[1]); rs=atoll(argv[2]); int tmin=atoi(argv[3]),tspan=atoi(argv[4]);
 double t0=now(); static int tabu[256];
 for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;
 recompute(); long long bE=E; long long iter=0; long long sumE=0;
 while(now()-t0<tl){ iter++;
   long long bd=1LL<<62;int bi=-1;
   for(int i=0;i<N;i++){long long d=evald(i);
     if(tabu[i]>iter&&!(E+d<bE))continue;
     if(d<bd||(d==bd&&(rnd()&1))){bd=d;bi=i;}}
   if(bi<0)bi=rnd()%N;
   doflip(bi); tabu[bi]=(int)(iter+tmin+(int)(rnd()%tspan));
   sumE+=E;
   if(E<bE){bE=E;fprintf(stderr,"iter=%lld new best=%lld\n",iter,bE);}
 }
 fprintf(stderr,"END iter=%lld best=%lld F=%.4f avgE=%.0f\n",iter,bE,(double)N*N/(2.0*bE),(double)sumE/iter);
 return 0;}
