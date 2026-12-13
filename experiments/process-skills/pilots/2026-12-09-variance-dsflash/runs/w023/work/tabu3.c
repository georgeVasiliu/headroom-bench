#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 650
static int C[N+1][N+1];
static int A[N+1];
static int xx[N+1];
static int tabu[N+1];
static int bestx[N+1];
static long long bestE;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void savebest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void loadx(const char*p){
  FILE*f=fopen(p,"r"); if(!f) return; int c,i=1;
  while((c=fgetc(f))!=EOF && i<=N){ if(c=='+') xx[i++]=1; else if(c=='-') xx[i++]=-1; }
  fclose(f);
}
static void buildC(void){
  for(int d=1;d<=N;d++){
    int L=N/d;
    for(int j=1;j<=L;j++){ int *row=C[j*d];
      for(int k=1;k<=L;k++) row[k*d] += L - (j>k?j:k) + 1; }
  }
}
static void setA(void){
  for(int i=1;i<=N;i++){ long long s=0; int *row=C[i];
    for(int j=1;j<=N;j++) s+=(long long)row[j]*xx[j]; A[i]=(int)s; }
}
static long long calcE(void){ long long e=0; for(int i=1;i<=N;i++) e+=(long long)xx[i]*A[i]; return e; }

int main(int argc,char**argv){
  double timelimit = argc>1? atof(argv[1]) : 10.0;
  rs = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
  int tenure = argc>3? atoi(argv[3]) : 12;
  long long stag = argc>4? atoll(argv[4]) : 400000;
  const char*initfile = argc>5? argv[5] : 0;
  buildC();
  clock_t start=clock();
  bestE=(long long)1e18;
  for(int i=1;i<=N;i++) xx[i]=(rnd()&1)?1:-1;
  if(initfile) loadx(initfile);
  setA(); long long E=calcE();
  memcpy(bestx,xx,sizeof(xx)); bestE=E; savebest();
  fprintf(stderr,"init E=%lld\n",E);
  long long iter=0, since=0; int restarts=0; long long total=0;
  memset(tabu,0,sizeof(tabu));
  while(1){
    double el=(double)(clock()-start)/CLOCKS_PER_SEC;
    if(el>timelimit) break;
    int bi=-1; long long bde=LLONG_MAX;
    for(int i=1;i<=N;i++){
      long long de = 4LL*C[i][i] - 4LL*xx[i]*A[i];
      if(tabu[i]>iter && E+de>=bestE) continue;
      if(de<bde){ bde=de; bi=i; }
    }
    if(bi<0){ memset(tabu,0,sizeof(tabu)); continue; }
    int s=-2*xx[bi]; xx[bi]=-xx[bi]; E+=bde;
    int *row=C[bi];
    for(int j=1;j<=N;j++) if(row[j]) A[j]+=row[j]*s;
    tabu[bi]=(int)(iter+tenure);
    iter++; since++; total++;
    if(E<bestE){ bestE=E; memcpy(bestx,xx,sizeof(xx)); savebest();
      fprintf(stderr,"best E=%lld t=%.1f it=%lld\n",bestE,el,total); since=0; }
    if(since>stag){
      fprintf(stderr,"restart %d local=%lld\n",restarts,E);
      memcpy(xx,bestx,sizeof(xx));
      int kick= 8 + (int)(rnd()%90);
      for(int k=0;k<kick;k++){ int i=1+(int)(rnd()%(unsigned)N); xx[i]=-xx[i]; }
      setA(); E=calcE(); memset(tabu,0,sizeof(tabu));
      iter=0; since=0; restarts++;
      tenure = 4 + (int)(rnd()%22);
    }
  }
  fprintf(stderr,"done best=%lld iter=%lld restarts=%d\n",bestE,total,restarts);
  return 0;
}
