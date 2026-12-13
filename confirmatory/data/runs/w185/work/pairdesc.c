#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include <unistd.h>
#define N 178
static int a[N],C[N];static long long E;
static unsigned long long rngs=123456789ULL;
static inline unsigned long long xrand(void){rngs^=rngs<<7;rngs^=rngs>>9;return rngs;}
static inline int rnd(int m){return (int)(xrand()%(unsigned)m);}
static void recompute(void){E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}}
static inline int dcflip(int r,int k){int s=0;if(r+k<N)s+=a[r+k];if(r-k>=0)s+=a[r-k];return -2*a[r]*s;}
static inline long long dpair(int p,int q){long long d=0;int corr=abs(p-q),cv=4*a[p]*a[q];for(int k=1;k<N;k++){int dc=dcflip(p,k)+dcflip(q,k);if(k==corr)dc+=cv;d+=dc*(2*C[k]+dc);}return d;}
static inline void applypair(int p,int q){int corr=abs(p-q),cv=4*a[p]*a[q];for(int k=1;k<N;k++){int dc=dcflip(p,k)+dcflip(q,k);if(k==corr)dc+=cv;C[k]+=dc;}a[p]=-a[p];a[q]=-a[q];}
static long long energy(void){long long e=0;for(int k=1;k<N;k++)e+=(long long)C[k]*C[k];return e;}
static int besta[N];static long long bestE=LLONG_MAX;
static void savebest(const char*path){FILE*f=fopen(path,"w");for(int i=0;i<N;i++)fputc(besta[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void load(const char*path){FILE*f=fopen(path,"r");if(!f)return;int ch,i=0;while((ch=fgetc(f))!=EOF&&i<N){if(ch=='+')a[i++]=1;else if(ch=='-')a[i++]=-1;}fclose(f);}
int main(int argc,char**argv){
 long long seconds=argc>1?atoll(argv[1]):10;const char*out=argc>2?argv[2]:"/work/pairbest.txt";const char*seed=argc>3?argv[3]:"";if(argc>4)rngs^=(unsigned long long)atoll(argv[4])*0x9e3779b97f4a7c15ULL;rngs^=(unsigned long long)time(NULL)*2654435761ULL+getpid();
 time_t start=time(NULL);long long sweeps=0,apps=0,restarts=0;
 if(seed[0])load(seed);else for(int i=0;i<N;i++)a[i]=rnd(2)?1:-1;
 recompute();bestE=E;memcpy(besta,a,sizeof(a));savebest(out);
 while(time(NULL)-start<seconds){
  // from best or perturbed
  if(restarts==0){memcpy(a,besta,sizeof(a));}
  else {memcpy(a,besta,sizeof(a));int fl=2+rnd(8);for(int t=0;t<fl;t++)a[rnd(N)]*=-1;}
  recompute();
  int improved=1;
  while(improved && time(NULL)-start<seconds){
   improved=0;
   // single flip descent
   while(time(NULL)-start<seconds){
    int bj=-1;long long bd=0;
    for(int i=0;i<N;i++){long long d=0;int m=i<N-1-i?i:N-1-i;for(int k=1;k<=m;k++){int s=a[i-k]+a[i+k];int dc=-2*a[i]*s;d+=dc*(2*C[k]+dc);}if(i<N-1-i){for(int k=m+1;k<=N-1-i;k++){int s=a[i+k];int dc=-2*a[i]*s;d+=dc*(2*C[k]+dc);}}else{for(int k=m+1;k<=i;k++){int s=a[i-k];int dc=-2*a[i]*s;d+=dc*(2*C[k]+dc);}}if(d<bd){bd=d;bj=i;}}
    if(bj<0)break;
    int i=bj;int ai=a[i];int m=i<N-1-i?i:N-1-i;for(int k=1;k<=m;k++)C[k]+=-2*ai*(a[i-k]+a[i+k]);if(i<N-1-i){for(int k=m+1;k<=N-1-i;k++)C[k]+=-2*ai*a[i+k];}else{for(int k=m+1;k<=i;k++)C[k]+=-2*ai*a[i-k];}a[i]=-ai;E+=bd;apps++;improved=1;
   }
   // pair descent best improving
   while(time(NULL)-start<seconds){
    int bi=-1,bj=-1;long long bd=0;
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){long long d=dpair(i,j);if(d<bd){bd=d;bi=i;bj=j;}}
    if(bi<0)break;
    E+=bd;applypair(bi,bj);apps++;improved=1;sweeps++;
   }
  }
  E=energy();
  if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));savebest(out);fprintf(stderr,"NEW E=%lld t=%ld apps=%lld\n",bestE,(long)(time(NULL)-start),apps);}
  restarts++;
 }
 fprintf(stderr,"DONE bestE=%lld sweeps=%lld apps=%lld restarts=%lld\n",bestE,sweeps,apps,restarts);
 return 0;
}
