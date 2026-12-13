#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXN 700
static int N;
static int C[MAXN][MAXN];
static int x[MAXN], bestx[MAXN], savex[MAXN];
static long long h[MAXN];
static long long bestE;
static double T0;
static double now(){ return (double)clock()/CLOCKS_PER_SEC; }
long long computeE(){
  long long E=0;
  for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=x[i]; E+=t*t; } }
  return E;
}
void savebest(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=1;i<=N;i++) fputc(savex[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
void recompute_h(){
  for(int i=1;i<=N;i++){ long long s=0; for(int j=1;j<=N;j++) if(j!=i) s+=(long long)C[i][j]*x[j]; h[i]=s; }
}
long long descend(){
  recompute_h();
  for(;;){
    int bi=0; long long bd=0;
    for(int i=1;i<=N;i++){ long long d=-4LL*x[i]*h[i]; if(d<bd){bd=d;bi=i;} }
    if(!bi) break;
    int i=bi, old=x[i]; x[i]=-old;
    for(int j=1;j<=N;j++) if(j!=i) h[j]+= -2LL*old*C[j][i];
  }
  return computeE();
}
static int S[MAXN];
static int el[64];
static long long xx[64];
static long long dlt[1<<21];
static long long lns_block(long long Ecur,int s){
  for(int q=0;q<s;q++){ el[q]=S[q]; xx[q]=x[S[q]]; }
  dlt[0]=0;
  long long bd=0; int bmask=0;
  long long tot=1LL<<s;
  for(long long m=1;m<tot;m++){
    int b=__builtin_ctzll(m);
    long long rest = m ^ (1LL<<b);
    long long v = dlt[rest] - 4LL*xx[b]*h[el[b]];
    long long r2=rest;
    while(r2){ int r=__builtin_ctzll(r2); r2&=r2-1; v += 8LL*C[el[b]][el[r]]*xx[b]*xx[r]; }
    dlt[m]=v;
    if(v<bd){ bd=v; bmask=(int)m; }
  }
  if(bd<0){
    for(int b=0;b<s;b++) if((bmask>>b)&1){ int i=el[b]; int old=x[i]; x[i]=-old; for(int j=1;j<=N;j++) if(j!=i) h[j]+= -2LL*old*C[j][i]; }
    return Ecur+bd;
  }
  return Ecur;
}
long long lns_local(long long E){
  int s = 16;
  int fails=0;
  for(;;){
    // choose random subset
    for(int q=0;q<s;q++) S[q]=1+rand()%N;
    long long E2=lns_block(E,s);
    if(E2<E){ E=E2; fails=0; } else { fails++; if(fails>60) break; }
    if(now()-T0>1e9) break;
  }
  return E;
}
int main(int argc,char**argv){
  N=atoi(argv[1]); double tl=atof(argv[2]);
  const char* out = argc>3?argv[3]:"/work/best.txt";
  const char* seedf = argc>4?argv[4]:NULL;
  T0=now();
  for(int d=1;d<=N;d++){ int M=N/d;
    for(int k=1;k<=M;k++) for(int l=1;l<=M;l++){ int w=M+1-(k>l?k:l); C[k*d][l*d]+=w; } }
  srand(987654321);
  bestE=1LL<<60;
  if(seedf){
    FILE*f=fopen(seedf,"r"); char buf[100000]; int n=0; int ch;
    while((ch=fgetc(f))!=EOF){ if(ch=='+'||ch=='-'){ if(n<N) x[++n]= ch=='+'?1:-1; } }
    fclose(f);
    if(n==N){ long long E=descend(); printf("seed E=%lld\n",E); bestE=E; memcpy(savex,x,sizeof(x)); savebest(out); }
  }
  long long iters=0;
  while(now()-T0<tl){
    for(int i=1;i<=N;i++) x[i]= (rand()&1)?1:-1;
    long long E=descend();
    E=lns_local(E);
    for(int round=0; round<300 && now()-T0<tl; round++){
      if(E<bestE){ bestE=E; memcpy(savex,x,sizeof(x)); savebest(out);
        printf("t=%.1f it=%lld bestE=%lld\n", now()-T0, iters, bestE); fflush(stdout); }
      // kick
      int k=4+rand()%10;
      for(int q=0;q<k;q++){ int i=1+rand()%N; x[i]=-x[i]; }
      E=descend();
      E=lns_local(E);
      iters++;
    }
  }
  printf("FINAL N=%d bestE=%lld\n",N,bestE);
  return 0;
}
