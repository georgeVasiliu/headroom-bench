#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
static int N=178,M=89; static int8_t a[256]; static int C[256]; static long long E; static int skew;
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static void recompute(void){E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=(int)a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}}
static inline void doflip(int i){int ai=a[i];for(int k=1;k<N;k++){int s=0;if(i+k<N)s+=a[i+k];if(i-k>=0)s+=a[i-k];int nc=C[k]-2*ai*s;E+=(long long)nc*nc-(long long)C[k]*C[k];C[k]=nc;}a[i]=-ai;}
static inline int partner(int i){return N-1-i;}
static inline long long evalpair(int i,int p){
 long long dE=0;
 if(!skew){for(int k=1;k<N;k++){int d=0;if(i+k<N)d+=a[i]*a[i+k];if(i-k>=0)d+=a[i-k]*a[i];d=-2*d;int nc=C[k]+d;dE+=(long long)nc*nc-(long long)C[k]*C[k];}return dE;}
 for(int k=2;k<N;k+=2){int d=0;if(i+k<N&&i+k!=p)d+=a[i]*a[i+k];if(i-k>=0)d+=a[i-k]*a[i];if(p+k<N)d+=a[p]*a[p+k];if(p-k>=0&&p-k!=i)d+=a[p-k]*a[p];d=-2*d;int nc=C[k]+d;dE+=(long long)nc*nc-(long long)C[k]*C[k];}
 return dE;}
static void applyflip(int i,int p){doflip(i);if(p>=0)doflip(p);}
static uint64_t rs; static inline uint64_t rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
int main(int argc,char**argv){
 double tl=atof(argv[1]); rs=atoll(argv[2]); skew=atoi(argv[3]); int tmin=atoi(argv[4]), tspan=atoi(argv[5]);
 int nfree=skew?M:N; double t0=now(); static int tabu[256];
 for(int i=0;i<M;i++)a[i]=(rnd()&1)?1:-1;
 if(skew)for(int i=0;i<M;i++){int p=partner(i);int e=(p-M+1)&1;a[p]=(int8_t)((e?-1:1)*a[i]);}
 else for(int i=M;i<N;i++)a[i]=(rnd()&1)?1:-1;
 recompute(); long long bE=E; long long iter=0;
 while(now()-t0<tl){
   iter++;
   long long bd=1LL<<62;int bi=-1;
   for(int i=0;i<nfree;i++){int p=skew?partner(i):-1;long long d=evalpair(i,p);
     if(tabu[i]>iter&&!(E+d<bE))continue;
     if(d<bd||(d==bd&&(rnd()&1))){bd=d;bi=i;}}
   if(bi<0)bi=rnd()%nfree;
   int p=skew?partner(bi):-1; applyflip(bi,p); tabu[bi]=(int)(iter+tmin+(int)(rnd()%tspan));
   if(E<bE){bE=E; if(iter%2000<2000){} }
   if((iter%20000)==0) fprintf(stderr,"iter=%lld E=%lld best=%lld\n",iter,E,bE);
 }
 fprintf(stderr,"END iter=%lld best=%lld F=%.4f\n",iter,bE,(double)N*N/(2.0*bE));
 return 0;}
