#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#define N 178
#define PAD 256
static int bp_arr[2*PAD+N+8];
static int *bp=bp_arr+PAD;
static int a[N+2]; static int C[N]; static long long E;
static int bestA[N+2]; static long long bestE;
static unsigned long long rs=777;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)((rnd()>>11)%(unsigned)m); }
static long long fullE(void){ long long e=0; for(int k=1;k<N;k++){int s=0;for(int i=1;i+k<=N;i++)s+=a[i]*a[i+k];C[k]=s;e+=(long long)s*s;} return e; }
static inline int deltaOf(int i){ int ai=bp[i]; int d=0; for(int k=1;k<N;k++){ int t=ai*(bp[i-k]+bp[i+k]); d+=t*(t-C[k]); } return 4*d; }
static inline void rawFlip(int i){ int ai=bp[i]; for(int k=1;k<N;k++){ C[k]+= -2*ai*(bp[i-k]+bp[i+k]); } bp[i]=-ai; a[i]=-ai; }
static int f[91];
static void buildFromFree(void){
  memset(bp_arr,0,sizeof bp_arr);
  for(int i=1;i<=90;i++){ a[i]=f[i]; bp[i]=f[i]; }
  for(int p=91;p<=178;p++){ int i=p-90; int v=((i&1)?-1:1)*f[90-i]; a[p]=v; bp[p]=v; }
  E=fullE();
}
static inline void moveFlip(int j,int on){
  int k2=180-j;
  if(k2>=91&&k2<=178&&k2!=j){ rawFlip(j); rawFlip(k2); }
  else rawFlip(j);
}
static void saveBest(void){
  FILE*fp=fopen("/work/best.txt","w");
  for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-',fp);
  fputc('\n',fp); fclose(fp);
}
int main(int argc,char**argv){
  rs = 88172645463325252ull ^ (strtoull(argv[1],0,10)*0x9E3779B97F4A7C15ull);
  if(!rs) rs=12345;
  double tlim=atof(argv[2]);
  int tb=atoi(argv[3]),tr=atoi(argv[4]);
  int maxIter=atoi(argv[5]), stall=atoi(argv[6]);
  clock_t t0=clock();
  bestE=1LL<<60;
  int tabu[91]; int bRunA[N+2]; long long bRunE;
  long long runs=0, steps=0;
  while((double)(clock()-t0)<tlim*CLOCKS_PER_SEC){
    runs++;
    for(int i=1;i<=90;i++) f[i]=(rnd()&1)?1:-1;
    buildFromFree();
    bRunE=E; memcpy(bRunA,a,sizeof a);
    memset(tabu,0,sizeof tabu);
    int noimp=0;
    for(int step=1;step<=maxIter;step++){
      steps++;
      int bj=-1,bd=INT_MAX;
      for(int j=1;j<=90;j++){
        int k2=180-j;
        int d1=deltaOf(j); int tot;
        if(k2>=91&&k2<=178&&k2!=j){ rawFlip(j); int d2=deltaOf(k2); rawFlip(j); tot=d1+d2; }
        else tot=d1;
        if(tabu[j]>step && E+tot>=bRunE) continue;
        if(tot<bd){bd=tot;bj=j;}
        else if(tot==bd && (rnd()&1)) bj=j;
      }
      if(bj<0) break;
      moveFlip(bj,1); E+=bd;
      tabu[bj]=step+tb+rndint(tr);
      if(E<bRunE){ bRunE=E; memcpy(bRunA,a,sizeof a); noimp=0;
        if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof a); saveBest(); }
      } else if(++noimp>stall) break;
    }
  }
  fprintf(stderr,"bestE=%lld runs=%lld steps=%lld\n",bestE,runs,steps);
  saveBest();
  printf("%lld\n",bestE);
  return 0;
}
