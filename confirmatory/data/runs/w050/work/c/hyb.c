#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXN 700
static int N;
static int C[MAXN][MAXN];
static int x[MAXN], savex[MAXN];
static long long h[MAXN];
static long long bestE;
static double T0;
static double now(){ return (double)clock()/CLOCKS_PER_SEC; }
static long long computeE(){
  long long E=0;
  for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=x[i]; E+=t*t; } }
  return E;
}
static void save(){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=1;i<=N;i++) fputc(savex[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void recompute_h(){
  for(int i=1;i<=N;i++){ long long s=0; for(int j=1;j<=N;j++) if(j!=i) s+=(long long)C[i][j]*x[j]; h[i]=s; }
}
static void flipi(int i){ int old=x[i]; x[i]=-old; for(int j=1;j<=N;j++) if(j!=i) h[j]+=-2LL*old*C[j][i]; }
static long long descend(){
  recompute_h();
  for(;;){
    int bi=0; long long bd=0;
    for(int i=1;i<=N;i++){ long long d=-4LL*x[i]*h[i]; if(d<bd){bd=d;bi=i;} }
    if(!bi) break;
    flipi(bi);
  }
  return computeE();
}
static int S[MAXN], el[64];
static long long xx[64], dlt[1<<21];
static long long lns_block(long long E,int s){
  for(int q=0;q<s;q++){ el[q]=S[q]; xx[q]=x[S[q]]; }
  dlt[0]=0; long long bd=0; int bmask=0; long long tot=1LL<<s;
  for(long long m=1;m<tot;m++){
    int b=__builtin_ctzll(m); long long rest=m^(1LL<<b);
    long long v=dlt[rest]-4LL*xx[b]*h[el[b]]; long long r2=rest;
    while(r2){ int r=__builtin_ctzll(r2); r2&=r2-1; v+=8LL*C[el[b]][el[r]]*xx[b]*xx[r]; }
    dlt[m]=v;
    if(v<bd){ bd=v; bmask=(int)m; }
  }
  if(bd<0){
    for(int b=0;b<s;b++) if((bmask>>b)&1) flipi(el[b]);
    return E+bd;
  }
  return E;
}
static void pick_block(int s,int type){
  if(type==0){ for(int q=0;q<s;q++) S[q]=1+rand()%N; }
  else if(type==1){ int a=rand()%(N-s+1)+1; for(int q=0;q<s;q++) S[q]=a+q; }
  else { int d=1+rand()%N; int M=N/d; if(M<s){ for(int q=0;q<s;q++) S[q]=1+rand()%N; } else { for(int q=0;q<s;q++) S[q]=(1+rand()%M)*d; } }
}
static long long lns_polish(long long E,int s,int maxfail){
  int fails=0;
  for(;;){
    pick_block(s,rand()%3);
    long long E2=lns_block(E,s);
    if(E2<E){ E=E2; fails=0; } else if(++fails>maxfail) break;
    if(now()-T0>1e12) break;
  }
  return E;
}
static int tabu[MAXN];
static long long tabu_run(double until){
  recompute_h(); long long E=computeE();
  memset(tabu,0,sizeof(tabu));
  int iter=0; long long locbest=E;
  int stall=0; int stallmax=20000;
  while(now()-T0<until){
    iter++;
    int bi=-1; long long bd=1LL<<60;
    for(int i=1;i<=N;i++){
      long long d=-4LL*x[i]*h[i];
      if(tabu[i]>iter){ if(E+d<bestE && d<bd){bd=d;bi=i;} continue; }
      if(d<bd){bd=d;bi=i;}
    }
    if(bi<0){ iter++; continue; }
    flipi(bi); E+=bd;
    tabu[bi]=iter+4+rand()%14;
    if(E<bestE){ bestE=E; memcpy(savex,x,sizeof(x)); save();
      printf("t=%.1f bestE=%lld (tabu)\n",now()-T0,bestE); fflush(stdout); }
    if(E<locbest){ locbest=E; stall=0; } else stall++;
    if(stall>stallmax){
      // restart from best with kick
      memcpy(x,savex,sizeof(x)); recompute_h();
      int k=N/10; for(int q=0;q<k;q++) x[1+rand()%N]*=-1;
      recompute_h(); E=computeE(); locbest=E; stall=0; memset(tabu,0,sizeof(tabu)); iter=0;
    }
  }
  return E;
}
int main(int argc,char**argv){
  N=atoi(argv[1]); double tl=atof(argv[2]);
  const char* seedf = argc>3?argv[3]:NULL;
  T0=now(); bestE=1LL<<60;
  for(int d=1;d<=N;d++){ int M=N/d;
    for(int k=1;k<=M;k++) for(int l=1;l<=M;l++){ int w=M+1-(k>l?k:l); C[k*d][l*d]+=w; } }
  srand(1234);
  if(seedf){
    FILE*f=fopen(seedf,"r"); int ch,n=0;
    while((ch=fgetc(f))!=EOF){ if(ch=='+'||ch=='-'){ if(n<N) x[++n]=ch=='+'?1:-1; } }
    fclose(f);
    if(n==N){ long long E=descend(); E=lns_polish(E,16,80); bestE=E; memcpy(savex,x,sizeof(x)); save();
      printf("seed E=%lld\n",E); }
  }
  if(bestE==(1LL<<60)){ for(int i=1;i<=N;i++) x[i]=1; bestE=descend(); memcpy(savex,x,sizeof(x)); save(); }
  while(now()-T0<tl){
    memcpy(x,savex,sizeof(x));
    long long E=tabu_run(now()-T0+ (tl-(now()-T0))*0.4);
    E=lns_polish(E,16,80);
    E=lns_polish(E,18,40);
    if(E<bestE){ bestE=E; memcpy(savex,x,sizeof(x)); save(); printf("t=%.1f bestE=%lld (lns)\n",now()-T0,bestE); fflush(stdout);}
  }
  printf("FINAL N=%d bestE=%lld\n",N,bestE);
  return 0;
}
