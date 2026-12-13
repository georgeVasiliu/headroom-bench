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
static double t0;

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
static inline double rndd(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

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

static long long tabu(int *cur, int tenLo, int tenHi, int maxIter, int pat){
  static int tabuList[MAXN];
  static int bl[MAXN];
  recompute(cur);
  long long E=energy(cur);
  memset(tabuList,0,sizeof(tabuList));
  long long bestLocal=E; memcpy(bl,cur,sizeof(int)*MAXN);
  offer(cur,E);
  int sinceImp=0;
  for(int it=1; it<=maxIter; it++){
    long long bd=LLONG_MAX; int bn=-1;
    for(int n=1;n<=N;n++){
      long long dlt = -4LL*cur[n]*g[n] + 4LL*Q[n][n];
      if((tabuList[n]<=it || E+dlt<bestE) && dlt<bd){ bd=dlt; bn=n; }
    }
    if(bn<0) break;
    int old=cur[bn];
    cur[bn]=-old; E+=bd;
    tabuList[bn]= it + tenLo + rnd(tenHi-tenLo+1);
    int *row=Q[bn];
    for(int m=1;m<=N;m++) g[m] -= 2LL*old*row[m];
    if(E<bestLocal){ bestLocal=E; memcpy(bl,cur,sizeof(int)*MAXN); sinceImp=0; offer(cur,E);}
    else sinceImp++;
    if(sinceImp>pat) break;
  }
  memcpy(cur,bl,sizeof(int)*MAXN);
  return bestLocal;
}

/* exact optimization over subset idx[0..k-1]; returns gain (0 if none) and updates cur */
static long long lns(int *cur, int k, int *idx){
  static long long a[64], b[64][64], h[64];
  static int inS[MAXN];
  for(int n=1;n<=N;n++) inS[n]=0;
  for(int i=0;i<k;i++) inS[idx[i]]=1;
  recompute(cur);
  long long E0=energy(cur);
  for(int i=0;i<k;i++){
    int n=idx[i]; long long s=0;
    for(int m=1;m<=N;m++) if(!inS[m]) s += (long long)Q[n][m]*cur[m];
    a[i]=2*s;
  }
  for(int i=0;i<k;i++){ b[i][i]=0; for(int j=0;j<k;j++) if(i!=j) b[i][j]=2LL*Q[idx[i]][idx[j]]; }
  int y[64]; for(int i=0;i<k;i++) y[i]=cur[idx[i]];
  for(int i=0;i<k;i++){ long long s=a[i]; for(int j=0;j<k;j++) if(j!=i) s+=b[i][j]*y[j]; h[i]=s; }
  long long val=E0, bestv=E0; unsigned long long bestmask=0;
  unsigned long long total=1ULL<<k;
  for(unsigned long long t=1;t<total;t++){
    int i=__builtin_ctzll(t);
    val += -2LL*y[i]*h[i];
    y[i]=-y[i];
    long long dy=2LL*y[i];
    for(int j=0;j<k;j++) if(j!=i) h[j]+=b[j][i]*dy;
    if(val<bestv){ bestv=val; bestmask=t^(t>>1); }
  }
  if(bestv<E0){
    for(int bb=0;bb<k;bb++) if((bestmask>>bb)&1) cur[idx[bb]]=-cur[idx[bb]];
    recompute(cur);
    return E0-bestv;
  }
  return 0;
}

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 30.0;
  int mode = argc>2? atoi(argv[2]) : 0;
  if(argc>3) rngstate = (unsigned long long)atoll(argv[3])*2654435761ULL+12345ULL;
  int tenLo = argc>4? atoi(argv[4]) : 30;
  int tenHi = argc>5? atoi(argv[5]) : 60;
  int pat = argc>6? atoi(argv[6]) : 4000;
  int lnsK = argc>7? atoi(argv[7]) : 16;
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
  long long startBest=bestE;
  int cur[MAXN];
  if(mode==0){
    long long run=0;
    while(now()-t0<tlimit){
      run++;
      for(int n=1;n<=N;n++) cur[n]=(xr()&1)?1:-1;
      tabu(cur,tenLo,tenHi,1000000,pat);
    }
    printf("mode0 runs %lld best %lld (start %lld) t=%.1f\n",run,bestE,startBest,now()-t0);
  } else if(mode==1){
    while(now()-t0<tlimit){
      for(int n=1;n<=N;n++) cur[n]=(xr()&1)?1:-1;
      recompute(cur);
      long long E=energy(cur); offer(cur,E);
      double T=8.0, Tmin=0.3;
      for(int it=0;;it++){
        if((it&255)==0){
          double frac=(now()-t0)/tlimit;
          if(frac>=1.0) break;
          T = 8.0*pow(Tmin/8.0, frac);
        }
        int n=1+rnd(N);
        long long dlt=-4LL*cur[n]*g[n]+4LL*Q[n][n];
        if(dlt<=0 || rndd()<exp(-(double)dlt/T)){
          int old=cur[n]; cur[n]=-old; E+=dlt;
          int *row=Q[n];
          for(int m=1;m<=N;m++) g[m]-=2LL*old*row[m];
          if(E<bestE) offer(cur,E);
        }
      }
    }
    printf("mode1 best %lld (start %lld) t=%.1f\n",bestE,startBest,now()-t0);
  } else if(mode==2){
    long long run=0;
    while(now()-t0<tlimit){
      run++;
      if(run%4==1){ for(int n=1;n<=N;n++) cur[n]=(xr()&1)?1:-1; }
      else { memcpy(cur,bestx,sizeof(int)*MAXN); int k=2+rnd(6)+rnd(12); for(int i=0;i<k;i++){int n=1+rnd(N);cur[n]=-cur[n];} }
      tabu(cur,tenLo,tenHi,1000000,pat);
    }
    printf("mode2 runs %lld best %lld (start %lld) t=%.1f\n",run,bestE,startBest,now()-t0);
  } else {
    /* mode 3: LNS from best, repeatedly */
    memcpy(cur,bestx,sizeof(int)*MAXN);
    recompute(cur); long long E=energy(cur);
    int idx[64]; int used[MAXN]; long long steps=0;
    while(now()-t0<tlimit){
      steps++;
      memset(used,0,sizeof(used));
      for(int i=0;i<lnsK;i++){
        int n;
        do { int r=rnd(10); n = (r<3)? 1+rnd(60) : (r<5? 1+rnd(200) : 1+rnd(N)); } while(used[n]);
        used[n]=1; idx[i]=n;
      }
      long long gain=lns(cur,lnsK,idx);
      if(gain>0){ E-=gain; offer(cur,E); }
    }
    printf("mode3 steps %lld best %lld (start %lld) t=%.1f\n",steps,bestE,startBest,now()-t0);
  }
  save();
  return 0;
}
