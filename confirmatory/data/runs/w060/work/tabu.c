#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#define N 650
static int32_t Qc[N*N];
static int32_t Dg[N];
static int32_t g[N];
static int64_t dl[N];
static int8_t  x[N], bestx[N];
static int64_t E, bestE;
static char bestfile[256];
static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static int igcd(int a,int b){ while(b){int t=a%b;a=b;b=t;} return a; }
static void buildQ(void){
  int i,j,d,m;
  static int32_t sigma[N+1], S1[N+1];
  for(i=0;i<=N;i++){ sigma[i]=0; S1[i]=0; }
  for(d=1; d<=N; d++){ int L=N/d; for(m=d; m<=N; m+=d){ sigma[m]+=d; S1[m]+= L+1; } }
  for(i=1;i<=N;i++) for(j=1;j<=N;j++){
    int gg=igcd(i,j); int mx = i>j?i:j;
    Qc[(i-1)*N+(j-1)] = S1[gg] - (mx/gg)*sigma[gg];
  }
  for(i=1;i<=N;i++) Dg[i-1]=Qc[(i-1)*N+(i-1)];
}
static void init_state(void){
  int i,j; int64_t e=0;
  for(i=0;i<N;i++) g[i]=0;
  for(i=0;i<N;i++){ int32_t *row=Qc+i*N; int xi=x[i];
    if(xi>0){ for(j=0;j<N;j++) g[j]+=row[j]; } else { for(j=0;j<N;j++) g[j]-=row[j]; } }
  for(i=0;i<N;i++) e += (int64_t)x[i]*g[i];
  E=e;
  for(i=0;i<N;i++) dl[i] = -4LL*x[i]*g[i] + 4LL*Dg[i];
}
static void savebest(void){
  if(E<bestE){ bestE=E; memcpy(bestx,x,N);
    FILE*f=fopen(bestfile,"w");
    for(int i=0;i<N;i++) fputc(x[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
  }
}
static inline void doflip(int i){
  int32_t *row=Qc+i*N; int old=x[i]; int j;
  if(old>0){ for(j=0;j<N;j++) g[j]-=2*row[j]; } else { for(j=0;j<N;j++) g[j]+=2*row[j]; }
  x[i]=-old;
  for(j=0;j<N;j++) dl[j] = -4LL*x[j]*g[j] + 4LL*Dg[j];
}
static void loadfile(const char*p){
  FILE*f=fopen(p,"r"); int c,k=0; if(!f) return;
  while((c=fgetc(f))!=EOF && k<N){ if(c=='+')x[k++]=1; else if(c=='-')x[k++]=-1; }
  fclose(f);
}
/* tabu search phase; returns after maxstall non-improving steps */
static void tabu_run(long maxsteps,long maxstall,int tt_lo,int tt_hi){
  static long tabu[N];
  for(int i=0;i<N;i++) tabu[i]=0;
  int64_t localbest=E; long stall=0;
  for(long step=1; step<=maxsteps; step++){
    int64_t bd=INT64_MAX; int bi=-1;
    for(int i=0;i<N;i++){
      int64_t d=dl[i];
      if(tabu[i]>step && !(E+d<bestE)) continue;
      if(d<bd){ bd=d; bi=i; }
    }
    if(bi<0){ /* all tabu: pick best anyway */
      for(int i=0;i<N;i++) if(dl[i]<bd){ bd=dl[i]; bi=i; }
    }
    E+=bd; doflip(bi);
    tabu[bi]=step + tt_lo + (int)(rnd()%(uint64_t)(tt_hi-tt_lo+1));
    if(E<bestE) savebest();
    if(E<localbest){ localbest=E; stall=0; } else { stall++; if(stall>maxstall) return; }
  }
}
int main(int argc,char**argv){
  unsigned long seed = argc>1?strtoul(argv[1],0,10):1;
  const char*startf = argc>2?argv[2]:"-";
  double tlimit = argc>3?atof(argv[3]):30.0;
  int tt_lo = argc>4?atoi(argv[4]):6;
  int tt_hi = argc>5?atoi(argv[5]):14;
  long maxstall = argc>6?atol(argv[6]):20000;
  rs = seed*2654435761ULL + 88172645463325252ULL; if(!rs) rs=99991;
  snprintf(bestfile,sizeof(bestfile),"/work/tb_%lu.txt",seed);
  buildQ();
  bestE=(int64_t)1<<62;
  if(strcmp(startf,"-")!=0) loadfile(startf);
  else for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1;
  init_state(); savebest();
  clock_t t0=clock(); long runs=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit) break;
    /* start from global best with perturbation */
    memcpy(x,bestx,N);
    if(runs>0){
      int k=3+(int)(rnd()%10);
      for(int t=0;t<k;t++){ int i=(int)(rnd()%N); x[i]=-x[i]; }
      if(rnd()%2){ int p=2+(int)(rnd()%50); for(int m=p;m<=N;m+=p) x[m-1]=-x[m-1]; }
    }
    init_state();
    tabu_run(2000000,maxstall,tt_lo,tt_hi);
    runs++;
  }
  fprintf(stderr,"tabu runs=%ld bestE=%lld\n",runs,(long long)bestE);
  printf("%lld\n",(long long)bestE);
  return 0;
}
