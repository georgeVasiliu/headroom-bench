#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#include <math.h>

#define N 650
#define MAXN (N+2)

static int Q[MAXN][MAXN];
static long long g[MAXN];
static long long bestE = LLONG_MAX;
static int bestx[MAXN];
static double t0, tlimit;

static double now(void){
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  return ts.tv_sec + 1e-9*ts.tv_nsec;
}
static unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long xr(void){
  rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17;
  return rngstate;
}
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }

static void save(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int n=1;n<=N;n++) fputc(bestx[n]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  f=fopen("/work/bestE.txt","w"); fprintf(f,"%lld\n",bestE); fclose(f);
}
static void recompute(int *xx){
  for(int n=1;n<=N;n++){
    long long s=0; int *row=Q[n];
    for(int m=1;m<=N;m++) s += (long long)row[m]*xx[m];
    g[n]=s;
  }
}
static long long energy(int *xx){
  long long e=0; for(int n=1;n<=N;n++) e += (long long)xx[n]*g[n]; return e;
}
static void offer(int *xx,long long E){
  if(E<bestE){ bestE=E; memcpy(bestx,xx,sizeof(int)*MAXN); save(); }
}
static void flipvar(int *cur,int n,long long *E){
  int old=cur[n]; cur[n]=-old;
  int *row=Q[n];
  *E += -4LL*old*g[n] + 4LL*Q[n][n];
  for(int m=1;m<=N;m++) g[m] -= 2LL*old*row[m];
}

/* LNS on subset with maintained gradient; returns gain, updates cur/g/E if improved */
static long long lns(int *cur,int k,int *idx,long long *Ep){
  static long long a[64], b[64][64], h[64];
  static int inS[MAXN];
  for(int i=0;i<k;i++) inS[idx[i]]=1;
  for(int i=0;i<k;i++){
    int n=idx[i]; long long s=g[n];
    for(int j=0;j<k;j++) s -= (long long)Q[n][idx[j]]*cur[idx[j]];
    a[i]=2*s;
  }
  for(int i=0;i<k;i++){ b[i][i]=0; for(int j=0;j<k;j++) if(i!=j) b[i][j]=2LL*Q[idx[i]][idx[j]]; }
  int y[64]; for(int i=0;i<k;i++) y[i]=cur[idx[i]];
  for(int i=0;i<k;i++){ long long s=a[i]; for(int j=0;j<k;j++) if(j!=i) s+=b[i][j]*y[j]; h[i]=s; }
  long long val=*Ep, bestv=*Ep; unsigned long long bestmask=0;
  unsigned long long total=1ULL<<k;
  for(unsigned long long t=1;t<total;t++){
    int i=__builtin_ctzll(t);
    val += -2LL*y[i]*h[i];
    y[i]=-y[i];
    long long dy=2LL*y[i];
    for(int j=0;j<k;j++) if(j!=i) h[j]+=b[j][i]*dy;
    if(val<bestv){ bestv=val; bestmask=t^(t>>1); }
  }
  for(int i=0;i<k;i++) inS[idx[i]]=0;
  if(bestv<*Ep){
    for(int bb=0;bb<k;bb++) if((bestmask>>bb)&1){
      int n=idx[bb]; int old=cur[n]; cur[n]=-old;
      int *row=Q[n];
      for(int m=1;m<=N;m++) g[m] -= 2LL*old*row[m];
    }
    *Ep=bestv;
    return 1;
  }
  return 0;
}

static long long tabu(int *cur, long long *Ep, int tenLo, int tenHi, int pat){
  static int tabuList[MAXN]; static int bl[MAXN];
  long long E=*Ep;
  memset(tabuList,0,sizeof(tabuList));
  long long bestLocal=E; memcpy(bl,cur,sizeof(int)*MAXN);
  int sinceImp=0;
  for(int it=1; it<=1000000; it++){
    long long bd=LLONG_MAX; int bn=-1;
    for(int n=1;n<=N;n++){
      long long dlt = -4LL*cur[n]*g[n] + 4LL*Q[n][n];
      if((tabuList[n]<=it || E+dlt<bestE) && dlt<bd){ bd=dlt; bn=n; }
    }
    if(bn<0) break;
    flipvar(cur,bn,&E);
    tabuList[bn]= it + tenLo + rnd(tenHi-tenLo+1);
    if(E<bestLocal){ bestLocal=E; memcpy(bl,cur,sizeof(int)*MAXN); sinceImp=0; offer(cur,E);}
    else sinceImp++;
    if(sinceImp>pat) break;
  }
  /* restore best local */
  memcpy(cur,bl,sizeof(int)*MAXN); recompute(cur); *Ep=energy(cur);
  return bestLocal;
}

int main(int argc,char**argv){
  tlimit = argc>1? atof(argv[1]) : 30.0;
  if(argc>2) rngstate = (unsigned long long)atoll(argv[2])*2654435761ULL+12345ULL;
  int k = argc>3? atoi(argv[3]) : 16;
  int kickEvery = argc>4? atoi(argv[4]) : 400;
  int tenLo = argc>5? atoi(argv[5]) : 30;
  int tenHi = argc>6? atoi(argv[6]) : 60;
  int pat = argc>7? atoi(argv[7]) : 2000;
  int strat = argc>8? atoi(argv[8]) : 0;
  t0=now();
  for(int d=1;d<=N;d++){
    int Nd=N/d;
    for(int a=1;a<=Nd;a++) for(int b=1;b<=Nd;b++){
      int mx = a>b?a:b;
      Q[a*d][b*d] += Nd-mx+1;
    }
  }
  FILE *fp=fopen("/work/best.txt","r");
  if(fp){ char buf[2000]; if(fgets(buf,2000,fp)){ int ok=1;
      for(int n=1;n<=N;n++){ char c=buf[n-1]; if(c=='+') bestx[n]=1; else if(c=='-') bestx[n]=-1; else ok=0; }
      if(ok){ recompute(bestx); bestE=energy(bestx); }
    } fclose(fp); }
  if(bestE==LLONG_MAX){ for(int n=1;n<=N;n++) bestx[n]=(xr()&1)?1:-1; recompute(bestx); bestE=energy(bestx); }
  long long startBest=bestE;
  int cur[MAXN]; memcpy(cur,bestx,sizeof(int)*MAXN); recompute(cur); long long E=energy(cur);
  int idx[64]; int used[MAXN];
  long long steps=0, noimp=0;
  while(now()-t0<tlimit){
    steps++;
    memset(used,0,sizeof(used));
    for(int i=0;i<k;i++){
      int n;
      do{
        int r=rnd(100);
        if(strat==0){ n = (r<35)? 1+rnd(80) : (r<55? 1+rnd(220) : 1+rnd(N)); }
        else if(strat==1){ n=1+rnd(N); }
        else if(strat==2){ /* consecutive block */
          static int base=-1;
          if(i==0) base=1+rnd(N-k);
          n=base+i;
        } else if(strat==3){ /* multiples of a random base */
          static int base=-1;
          if(i==0) base=1+rnd(N/k>0?N/k:1);
          n=base*(i+1); if(n>N) n=1+rnd(N);
        } else { /* mixed: 50% structured block, 50% random */
          static int base=-1;
          if(i==0){ if(rnd(2)) base=1+rnd(N-k>0?N-k:1); else base=0; }
          if(base>0) n=base+i; else n=1+rnd(N);
        }
      } while(used[n]);
      used[n]=1; idx[i]=n;
    }
    long long gain=lns(cur,k,idx,&E);
    if(gain){ noimp=0; offer(cur,E); }
    else {
      noimp++;
      if(noimp>=kickEvery){
        noimp=0;
        /* kick: perturb current best and run short tabu */
        memcpy(cur,bestx,sizeof(int)*MAXN);
        int kk=3+rnd(8)+rnd(15);
        for(int i=0;i<kk;i++){ int n=1+rnd(N); cur[n]=-cur[n]; }
        recompute(cur); E=energy(cur);
        tabu(cur,&E,tenLo,tenHi,pat);
        offer(cur,E);
      }
    }
  }
  printf("steps %lld best %lld (start %lld) k=%d t=%.1f\n",steps,bestE,startBest,k,now()-t0);
  save();
  return 0;
}
