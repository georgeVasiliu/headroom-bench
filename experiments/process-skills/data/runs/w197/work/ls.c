#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 650
static int C[N+1][N+1];
static int x[N+1];
static long long g[N+1];   /* g_i = sum_j C_ij x_j */
static long long E;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void buildC(void){
  int L[N+1]; for(int d=1;d<=N;d++) L[d]=N/d;
  memset(C,0,sizeof(C));
  for(int d=1;d<=N;d++){ int l=L[d]+1;
    for(int j=1;j*d<=N;j++) for(int j2=1;j2*d<=N;j2++){
      int n=j*d,n2=j2*d; int mx = j>j2?j:j2;
      C[n][n2]+= l-mx; } }
}
static void recompute(void){
  for(int i=1;i<=N;i++){ long long s=0; for(int j=1;j<=N;j++) s+=(long long)C[i][j]*x[j]; g[i]=s; }
  E=0; for(int i=1;i<=N;i++) E+=(long long)x[i]*g[i];
}
static long long directE(void){
  long long e=0; for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=x[i]; e+=(long long)t*t; } } return e;
}
static inline void doflip(int i){ long long v=x[i]; x[i]=-v; E += -4*v*g[i] + 4*C[i][i]; for(int j=1;j<=N;j++) g[j] -= 2*v*C[j][i]; }
/* careful: update g using old v and old g_i; E delta computed before g update. ok */

/* best-improvement descent over 1-flips and 2-flips */
static void descend(void){
  for(;;){
    long long bestd=0; int bi=0;
    for(int i=1;i<=N;i++){ long long d=-4*(long long)x[i]*g[i]+4*(long long)C[i][i]; if(d<bestd){bestd=d;bi=i;} }
    if(bi){ doflip(bi); continue; }
    long long b2=0; int ai=0,aj=0;
    for(int i=1;i<=N;i++){
      long long base=-4*(long long)x[i]*g[i]+4*(long long)C[i][i];
      for(int j=i+1;j<=N;j++){
        long long d=base -4*(long long)x[j]*g[j]+4*(long long)C[j][j]+8*(long long)x[i]*x[j]*C[i][j];
        if(d<b2){ b2=d; ai=i; aj=j; }
      }
    }
    if(ai){ doflip(ai); doflip(aj); continue; }
    break;
  }
}
static void save(const char*path,long long e){
  FILE*f=fopen(path,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static void load(const char*path){
  FILE*f=fopen(path,"r"); if(!f){fprintf(stderr,"cannot open %s\n",path);exit(1);} int c,i=1; while(i<=N && (c=fgetc(f))!=EOF){ if(c=='+') x[i++]=1; else if(c=='-') x[i++]=-1; } fclose(f);
}
int main(int argc,char**argv){
  rs=argc>1? strtoull(argv[1],0,10)*2654435761ULL+88172645463325252ULL : 999;
  if(!rs) rs=1;
  buildC();
  const char*out = argc>2? argv[2] : "/tmp/best.txt";
  const char*in  = argc>3? argv[3] : 0;
  int iters = argc>4? atoi(argv[4]) : 200;
  int kick  = argc>5? atoi(argv[5]) : 4;
  if(in) load(in); else { for(int i=1;i<=N;i++) x[i]= rnd()&1?1:-1; }
  recompute();
  fprintf(stderr,"start E=%lld direct=%lld\n",E,directE());
  descend();
  long long best=E; save(out,best);
  int since=0;
  for(int it=0;it<iters;it++){
    /* perturb */
    int k = 1 + rnd()%kick;
    for(int q=0;q<k;q++) doflip(rnd()%N+1);
    descend();
    if(E<=best){ best=E; save(out,best); since=0; }
    else { /* revert to best: reload */
      load(out); recompute(); since++;
      if(since>20){ since=0; }
    }
  }
  printf("%lld\n",best);
  return 0;
}
