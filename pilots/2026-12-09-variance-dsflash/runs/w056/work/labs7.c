#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#define N 178
#define PAD N
static int a[N],b[3*N],C[N],G[N],Hh[N],dl[N];
static long long E,bestE=LLONG_MAX,iters=0;
static int bestA[N];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static void computeAll(void){for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}E=0;for(int k=1;k<N;k++)E+=(long long)C[k]*C[k];}
static void setSeq(void){memset(b,0,sizeof(b));for(int i=0;i<N;i++)b[PAD+i]=a[i];}
static void saveBest(void){FILE*f=fopen("/work/best.txt","w");for(int i=0;i<N;i++)fputc(bestA[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
 fprintf(stderr,"best E=%lld merit=%.4f it=%lld\n",bestE,178.0*178.0/(2.0*(double)bestE),iters);}
static void scanAll(void){
  for(int i=0;i<N;i++){G[i]=0;Hh[i]=0;}
  for(int k=1;k<N;k++){int ck=C[k];const int*p1=b+PAD-k,*p2=b+PAD+k;
    for(int i=0;i<N;i++){int s=p1[i]+p2[i];G[i]+=ck*s;Hh[i]+=s*s;}}
  for(int i=0;i<N;i++)dl[i]=-4*a[i]*G[i]+4*Hh[i];
}
static inline void applyFlip(int i,long long d){
  int ai=a[i];const int*bb=b+PAD;
  for(int k=1;k<N;k++)C[k]+=-2*ai*(bb[i-k]+bb[i+k]);
  a[i]=-ai;b[PAD+i]=-ai;E+=d;
}
static inline void noteE(void){if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));saveBest();}}
int main(int argc,char**argv){
  double tlimit=argc>1?atof(argv[1]):10.0;
  int tenure=argc>2?atoi(argv[2]):12;
  int seed=argc>3?atoi(argv[3]):1;
  rs^=(unsigned long long)seed*0x9E3779B97F4A7C15ULL;for(int i=0;i<20;i++)rnd();
  FILE*f=fopen("/work/best.txt","r");
  if(!f){fprintf(stderr,"no best.txt\n");return 1;}
  char buf[4096]; int n=0; int ch;
  while((ch=fgetc(f))!=EOF&&n<N){ if(ch=='+')a[n++]=1; else if(ch=='-')a[n++]=-1; }
  fclose(f);
  if(n!=N){fprintf(stderr,"bad load n=%d\n",n);return 1;}
  setSeq();computeAll();
  bestE=E;memcpy(bestA,a,sizeof(a));
  fprintf(stderr,"loaded E=%lld\n",E);
  clock_t t0=clock();
  int tabu[N];for(int i=0;i<N;i++)tabu[i]=0;
  long long runBest=E,stag=0;
  while(1){
    iters++;
    scanAll();
    long long bd=LLONG_MAX;int bi=-1;int it=(int)(iters&0x7fffffff);
    for(int i=0;i<N;i++){long long d=dl[i];if(tabu[i]>it&&E+d>=runBest)continue;if(d<bd){bd=d;bi=i;}}
    applyFlip(bi,bd);
    tabu[bi]=it+tenure+(int)(rnd()%7);
    if(E<runBest){runBest=E;stag=0;noteE();}
    else stag++;
    if(stag>200000){ /* perturb around global best */
      memcpy(a,bestA,sizeof(a));
      for(int t=0;t<5;t++){int p=(int)(rnd()%(unsigned)N);a[p]=-a[p];}
      setSeq();computeAll();runBest=E;stag=0;
      for(int i=0;i<N;i++)tabu[i]=0;
    }
    if((iters&4095)==0&&(double)(clock()-t0)/CLOCKS_PER_SEC>tlimit)break;
  }
  fprintf(stderr,"done best E=%lld it=%lld\n",bestE,iters);
  return 0;
}
