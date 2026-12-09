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
int main(int argc,char**argv){
  int seed=argc>1?atoi(argv[1]):1;
  int algo=(argc>2)?atoi(argv[2]):0; /* 0 tabu 1 eo */
  double tlimit=argc>3?atof(argv[3]):30.0;
  int tenureBase=argc>4?atoi(argv[4]):12;
  long long stagLimit=argc>5?atoll(argv[5]):150000;
  double tau=argc>6?atof(argv[6]):1.4;
  rs^=(unsigned long long)seed*0x9E3779B97F4A7C15ULL;for(int i=0;i<20;i++)rnd();
  clock_t t0=clock();
  int tabu[N];int KR=48;double w[64],cum[65];
  double wsum=0;for(int k=1;k<=KR;k++){w[k]=pow((double)k,-tau);wsum+=w[k];}
  double c=0;cum[0]=0;for(int k=1;k<=KR;k++){c+=w[k]/wsum;cum[k]=c;}
  int restarts=0;
  while(1){
    for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;
    a[0]=1;setSeq();computeAll();
    long long runBest=E,stag=0;
    for(int i=0;i<N;i++)tabu[i]=0;
    while(1){
      iters++;
      scanAll();
      if(algo==0){
        long long bd=LLONG_MAX;int bi=-1;int it=(int)(iters&0x7fffffff);
        for(int i=0;i<N;i++){long long d=dl[i];if(tabu[i]>it&&E+d>=runBest)continue;if(d<bd){bd=d;bi=i;}}
        applyFlip(bi,bd);tabu[bi]=it+tenureBase+(int)(rnd()%9);
      } else {
        double u=rndd();int k=1;while(k<KR&&cum[k]<u)k++;
        int chosen=-1;
        { char used[N]; memset(used,0,sizeof(used));
          for(int t=0;t<k;t++){int bi=-1,bv=INT_MIN;
            for(int i=0;i<N;i++) if(!used[i]&&lam[i]>bv){bv=lam[i];bi=i;}
            used[bi]=1;chosen=bi;}
        }
        applyFlip(chosen,dl[chosen]);
      }
      if((iters%1000000)==0) fprintf(stderr,"it=%lld E=%lld runBest=%lld best=%lld\n",iters,E,runBest,bestE);
      if(E<runBest){runBest=E;stag=0;if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));saveBest();}}
      else stag++;
      if(stag>stagLimit)break;
      if((iters&4095)==0&&(double)(clock()-t0)/CLOCKS_PER_SEC>tlimit)goto done;
    }
    restarts++;
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit)break;
  }
 done:
  fprintf(stderr,"done algo=%d restarts=%d best E=%lld merit=%.4f it=%lld\n",algo,restarts,bestE,178.0*178.0/(2.0*(double)bestE),iters);
  return 0;
}
