#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
static int x[N+1], best[N+1], cur[N+1];
static int delta[N+1];
static long long curE, bestE, curLoc;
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
    for(int i=1;i<=L;i++){ int k=i*d; delta[k] += -4*x[k]*U[i] + 4*(L-i+1); }
  }
}
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void save(const char*p){
  FILE*f=fopen(p,"w"); for(int i=1;i<=N;i++) fputc(best[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static int tabu[N+1]; static long long it=0;
static void descend(int pat){
  int lastImp=0;
  for(int t=0;t<200000;t++){
    it++; computeDeltas();
    int bk=-1,bd=1<<30;
    for(int k=1;k<=N;k++){ int dv=delta[k];
      if(tabu[k]>it && curE+dv>=bestE) continue;
      if(dv<bd||(dv==bd&&(rnd()&1))){bd=dv;bk=k;} }
    if(bk<0) for(int k=1;k<=N;k++) if(delta[k]<bd){bd=delta[k];bk=k;}
    x[bk]=-x[bk]; curE+=bd; tabu[bk]=it+5+(int)(rnd()%11);
    if(curE<bestE){ bestE=curE; memcpy(best,x,sizeof(x)); lastImp=it; }
    if(bd>=0 && it-lastImp>pat) break;
  }
}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):10.0;
  int seed=argc>2?atoi(argv[2]):1;
  const char*inp=argc>3?argv[3]:"c14.txt";
  const char*outp=argc>4?argv[4]:"/work/s4out.txt";
  int pmax=argc>5?atoi(argv[5]):20;
  int pat=argc>6?atoi(argv[6]):300;
  int thr=argc>7?atoi(argv[7]):3;
  rs=0x9E3779B97F4A7C15ULL*(seed+1)+0xabcdef; for(int i=0;i<10;i++) rnd();
  { FILE*f=fopen(inp,"r"); int c,n=0; while((c=fgetc(f))!=EOF){ if(c=='+')x[++n]=1; else if(c=='-')x[++n]=-1;} fclose(f); if(n!=N){fprintf(stderr,"bad\n");return 1;} }
  curE=computeE(); bestE=curE; memcpy(best,x,sizeof(x)); memcpy(cur,x,sizeof(x));
  memset(tabu,0,sizeof(tabu));
  clock_t t0=clock();
  descend(pat); curLoc=curE; memcpy(cur,x,sizeof(x));
  long long nacc=0;
  while(1){
    if((it&255)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
    memcpy(x,cur,sizeof(x)); curE=curLoc;
    int r=1+(int)(rnd()%pmax);
    for(int q=0;q<r;q++){ int k=1+(int)(rnd()%N); x[k]=-x[k]; }
    curE=computeE();
    descend(pat);
    if(curE<=curLoc+ (long long)(rnd()%(thr+1))){ memcpy(cur,x,sizeof(x)); curLoc=curE; nacc++; }
    if(curLoc>bestE+150){ memcpy(cur,best,sizeof(cur)); curLoc=bestE; }
  }
  save(outp);
  printf("seed=%d pmax=%d bestE=%lld score=%lld acc=%lld\n",seed,pmax,bestE,1000000000LL/bestE,nacc);
  return 0;
}
