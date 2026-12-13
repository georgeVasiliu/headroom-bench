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
  for(int d=1; d<=N; d++){
    int L=N/d; int s=0;
    for(int i=1;i<=L;i++){ s+=x[i*d]; E += (long long)s*s; }
  }
  return E;
}
static void computeDeltas(void){
  memset(delta,0,sizeof(int)*(N+1));
  for(int d=1; d<=N; d++){
    int L=N/d; int s=0;
    for(int i=1;i<=L;i++){ s+=x[i*d]; S[i]=s; }
    int u=0;
    for(int i=L;i>=1;i--){ u+=S[i]; U[i]=u; }
    for(int i=1;i<=L;i++){
      int k=i*d;
      delta[k] += -4*x[k]*U[i] + 4*(L-i+1);
    }
  }
}
static void save(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static unsigned long long rs=88172645463325252ULL;
static unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

int main(int argc,char**argv){
  long long iters = argc>1? atoll(argv[1]) : 200000;
  int tenure = argc>2? atoi(argv[2]) : 12;
  int start = argc>3? atoi(argv[3]) : 0; // 0 liouville,1 random,2 thuemorse
  int seed = argc>4? atoi(argv[4]) : 1;
  rs = 88172645463325252ULL * (seed+1) + 12345;
  // init
  if(start==0){
    int spf[N+1]; for(int i=0;i<=N;i++) spf[i]=i;
    for(int i=2;i*i<=N;i++) if(spf[i]==i) for(int j=i*i;j<=N;j+=i) if(spf[j]==j) spf[j]=i;
    for(int i=1;i<=N;i++){ int c=0,t=i; while(t>1){ t/=spf[t]; c++; } x[i] = (c&1)?-1:1; }
  } else if(start==2){
    for(int i=1;i<=N;i++){ int b=__builtin_popcount(i); x[i]=(b&1)?-1:1; }
  } else {
    for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
  }
  curE=computeE(); bestE=curE; memcpy(best,x,sizeof(x)); save();
  printf("start E=%lld\n",curE); fflush(stdout);
  int tabu[N+1]; memset(tabu,0,sizeof(tabu));
  for(long long it=1; it<=iters; it++){
    computeDeltas();
    int bk=-1, bd=1<<30;
    for(int k=1;k<=N;k++){
      int dv=delta[k];
      if(tabu[k]>it && curE+dv>=bestE) continue;
      if(dv<bd || (dv==bd && (rnd()&1))){ bd=dv; bk=k; }
    }
    if(bk<0){ // all tabu
      for(int k=1;k<=N;k++) if(delta[k]<bd){bd=delta[k];bk=k;}
    }
    x[bk]=-x[bk]; curE+=bd; tabu[bk]=it+tenure+(int)(rnd()%5);
    if(curE<bestE){ bestE=curE; memcpy(best,x,sizeof(x)); save();
      if((it&1023)==0||1) ; }
    // perturbation if stuck too long? handled by tabu
    if((it%20000)==0){ printf("it=%lld cur=%lld best=%lld\n",it,curE,bestE); fflush(stdout);}
  }
  printf("FINAL bestE=%lld score=%lld\n",bestE,1000000000LL/bestE);
  return 0;
}
