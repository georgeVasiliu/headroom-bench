#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#include <time.h>
#define N 178
#define PAD N
static int a[N],b[3*N],C[N],G[N],Hh[N],dl[N],lam[N];
static long long E,bestE=LLONG_MAX,iters=0;
static int bestA[N];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
static void computeAll(void){for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}E=0;for(int k=1;k<N;k++)E+=(long long)C[k]*C[k];}
static void setSeq(void){memset(b,0,sizeof(b));for(int i=0;i<N;i++)b[PAD+i]=a[i];}
static void saveBest(void){FILE*f=fopen("/work/best.txt","w");for(int i=0;i<N;i++)fputc(bestA[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
 fprintf(stderr,"best E=%lld merit=%.4f score=%lld it=%lld\n",bestE,178.0*178.0/(2.0*(double)bestE),15842000000LL/bestE,iters);}
static void scanAll(void){
  for(int i=0;i<N;i++){G[i]=0;Hh[i]=0;}
  for(int k=1;k<N;k++){int ck=C[k];const int*p1=b+PAD-k,*p2=b+PAD+k;
    for(int i=0;i<N;i++){int s=p1[i]+p2[i];G[i]+=ck*s;Hh[i]+=s*s;}}
  for(int i=0;i<N;i++){dl[i]=-4*a[i]*G[i]+4*Hh[i];lam[i]=a[i]*G[i];}
}
static inline void applyFlip(int i,long long d){
  int ai=a[i];const int*bb=b+PAD;
  for(int k=1;k<N;k++)C[k]+=-2*ai*(bb[i-k]+bb[i+k]);
  a[i]=-ai;b[PAD+i]=-ai;E+=d;
}
static inline void noteE(void){ if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));saveBest();} }
int main(int argc,char**argv){
  int seed=argc>1?atoi(argv[1]):1;
  double tlimit=argc>2?atof(argv[2]):30.0;
  double tau=argc>3?atof(argv[3]):1.4;
  long long stagLimit=argc>4?atoll(argv[4]):150000;
  int KR=argc>5?atoi(argv[5]):16;
  int P=argc>6?atoi(argv[6]):6;
  rs^=(unsigned long long)seed*0x9E3779B97F4A7C15ULL;for(int i=0;i<20;i++)rnd();
  clock_t t0=clock();
  double w[64],cum[65];double wsum=0;
  for(int k=1;k<=KR;k++){w[k]=pow((double)k,-tau);wsum+=w[k];}
  double c=0;cum[0]=0;for(int k=1;k<=KR;k++){c+=w[k]/wsum;cum[k]=c;}
  for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;
  setSeq();computeAll();
  if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));saveBest();}
  long long runBest=E,stag=0;
  int resets=0;
  while(1){
    iters++;
    scanAll();
    double u=rndd();int k=1;while(k<KR&&cum[k]<u)k++;
    int chosen=-1;
    { char used[N]; memset(used,0,sizeof(used));
      for(int t=0;t<k;t++){int bi=-1,bv=INT_MIN;
        for(int i=0;i<N;i++) if(!used[i]&&lam[i]>bv){bv=lam[i];bi=i;}
        used[bi]=1;chosen=bi;}
    }
    applyFlip(chosen,dl[chosen]);
    if(E<runBest){runBest=E;stag=0;noteE();}
    else stag++;
    if(stag>stagLimit){
      resets++;
      memcpy(a,bestA,sizeof(a));
      for(int t=0;t<P;t++) a[rnd()%N]=-a[rnd()%N];
      setSeq();computeAll();
      /* polish by steepest descent */
      for(int t=0;t<40;t++){
        scanAll();int bi=-1;int bv=INT_MAX;
        for(int i=0;i<N;i++) if(dl[i]<bv){bv=dl[i];bi=i;}
        if(bv>=0) break;
        applyFlip(bi,bv);noteE();
      }
      runBest=E;stag=0;
    }
    if((iters&8191)==0&&(double)(clock()-t0)/CLOCKS_PER_SEC>tlimit)break;
  }
  fprintf(stderr,"done resets=%d best E=%lld merit=%.4f it=%lld\n",resets,bestE,178.0*178.0/(2.0*(double)bestE),iters);
  return 0;
}
