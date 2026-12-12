#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int a[N+1];
static int r[N+1];
static long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }
static void recompute(void){
  for(int k=1;k<N;k++){int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; r[k]=c;}
  long e=0; for(int k=1;k<N;k++) e+=(long)r[k]*r[k]; E=e;
}
static inline long gain(int i){
  long g=0; int ai=a[i];
  for(int k=1;k<N;k++){
    int ak=0;
    if(i+k<=N) ak+=a[i+k];
    if(i-k>=1) ak+=a[i-k];
    g += 4*ak*ak - 4*ai*r[k]*ak;
  }
  return g;
}
static inline void doflip(int i){
  int ai=a[i];
  for(int k=1;k<N;k++){
    int ak=0;
    if(i+k<=N) ak+=a[i+k];
    if(i-k>=1) ak+=a[i-k];
    r[k] -= 2*ai*ak;
  }
  a[i]=-ai;
}
static long fullscan(int *besti){ // returns min gain, sets index (random tie break)
  long bg=1L<<60; int bi=-1; int ties=0;
  for(int i=1;i<=N;i++){
    long g=gain(i);
    if(g<bg){bg=g;bi=i;ties=1;}
    else if(g==bg){ ties++; if(rnd()%(unsigned)ties==0) bi=i; }
  }
  *besti=bi; return bg;
}
static void descend(void){
  int bi; long g;
  for(;;){ g=fullscan(&bi); if(g>=0) break; doflip(bi); E+=g; }
}
int main(int argc,char**argv){
  double tlim = argc>1? atof(argv[1]) : 5.0;
  clock_t t0=clock();
  long bestE=1L<<60; int besta[N+1];
  long descents=0; long scans=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
    for(int i=1;i<=N;i++) a[i]=(rnd()&1)?1:-1;
    recompute(); descend(); descents++;
    long curE=E;
    // ILS
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
      // perturb
      int kk = 1 + rnd()%8;
      int saved[N+1]; memcpy(saved,a,sizeof(a)); long savedE=E; int savedr[N+1]; memcpy(savedr,r,sizeof(r));
      for(int t=0;t<kk;t++){ int i=1+rnd()%N; long g=gain(i); doflip(i); E+=g; }
      descend();
      if(E<curE){ curE=E; }
      else { memcpy(a,saved,sizeof(a)); memcpy(r,savedr,sizeof(r)); E=savedE; }
      if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a));
        printf("best E=%ld F=%.4f time=%.1f\n",bestE,(double)N*N/(2.0*bestE),(double)(clock()-t0)/CLOCKS_PER_SEC);
        fflush(stdout);
        FILE*f=fopen("/work/best1.txt","w"); for(int i=1;i<=N;i++) fputc(besta[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
        char cmd[256]; snprintf(cmd,sizeof cmd,"echo %ld > /work/best1.E",bestE); system(cmd);
      }
      // escape if stuck long: restart
      static int stuck=0; if(E>=curE) stuck++; else stuck=0;
      if(stuck>300) break;
    }
  }
  printf("done descents=%ld bestE=%ld\n",descents,bestE);
  return 0;
}
