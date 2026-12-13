#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
static int x[N+1], best[N+1];
static int delta[N+1];
static long long curE, bestE;
static int S[N+2], U[N+2];
static long long computeE(void){
  long long E=0;
  for(int d=1; d<=N; d++){ int L=N/d; int s=0; for(int i=1;i<=L;i++){ s+=x[i*d]; E += (long long)s*s; } }
  return E;
}
static void computeDeltas(void){
  memset(delta,0,sizeof(int)*(N+1));
  for(int d=1; d<=N; d++){
    int L=N/d; int s=0;
    for(int i=1;i<=L;i++){ s+=x[i*d]; S[i]=s; }
    int u=0;
    for(int i=L;i>=1;i--){ u+=S[i]; U[i]=u; }
    int *xp=x;
    for(int i=1;i<=L;i++){ int k=i*d; delta[k] += -4*xp[k]*U[i] + 4*(L-i+1); }
  }
}
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void save(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
  double tlim = argc>1? atof(argv[1]) : 10.0;
  int seed = argc>2? atoi(argv[2]) : 1;
  int mode = argc>3? atoi(argv[3]) : 0;
  int perturbmax = argc>4? atoi(argv[4]) : 10;
  rs = 0x9E3779B97F4A7C15ULL*(seed+1);
  for(int i=0;i<10;i++) rnd();
  // start: liouville
  { int spf[N+1]; for(int i=0;i<=N;i++) spf[i]=i;
    for(int i=2;i*i<=N;i++) if(spf[i]==i) for(int j=i*i;j<=N;j+=i) if(spf[j]==j) spf[j]=i;
    for(int i=1;i<=N;i++){ int c=0,t=i; while(t>1){ t/=spf[t]; c++; } x[i] = (c&1)?-1:1; } }
  if(mode==1) for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
  curE=computeE(); bestE=curE; memcpy(best,x,sizeof(x));
  int tabu[N+1]; memset(tabu,0,sizeof(tabu));
  clock_t t0=clock();
  long long it=0, lastImp=0;
  while(1){
    it++;
    if((it&255)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break; }
    computeDeltas();
    int bk=-1,bd=1<<30;
    for(int k=1;k<=N;k++){
      int dv=delta[k];
      if(tabu[k]>it && curE+dv>=bestE) continue;
      if(dv<bd||(dv==bd&&(rnd()&1))){bd=dv;bk=k;}
    }
    if(bk<0) for(int k=1;k<=N;k++) if(delta[k]<bd){bd=delta[k];bk=k;}
    x[bk]=-x[bk]; curE+=bd; tabu[bk]=it+5+(int)(rnd()%11);
    if(curE<bestE){ bestE=curE; memcpy(best,x,sizeof(x)); save(); lastImp=it; }
    if(it-lastImp> (long long) 3000+ (rnd()%2000)){
      // restart from best with perturbation
      memcpy(x,best,sizeof(x)); curE=bestE; memset(tabu,0,sizeof(tabu)); it=0; lastImp=0;
      int r=1+(int)(rnd()%perturbmax);
      for(int q=0;q<r;q++){ int k=1+(int)(rnd()%N); x[k]=-x[k]; }
      curE=computeE();
    }
  }
  printf("seed=%d mode=%d bestE=%lld score=%lld iters=%lld\n",seed,mode,bestE,1000000000LL/bestE,it);
  return 0;
}
