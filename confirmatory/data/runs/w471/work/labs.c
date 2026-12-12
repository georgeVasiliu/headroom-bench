#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>

#define N 178
#define M 89

static signed char A[3*N+16];
static signed char *a = A + N;   /* a[1..N] valid, zeros outside */
static int C[N+1];
static long E, bestE;
static int tabu[N+1];
static long delta[N+1];
static uint64_t rs = 88172645463325252ULL;

static inline uint32_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (uint32_t)(rs>>32); }

static double now(void){
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  return ts.tv_sec + 1e-9*ts.tv_nsec;
}

static void fullEval(void){
  E=0;
  for(int k=1;k<N;k++){
    int c=0;
    for(int i=1;i<=N-k;i++) c += a[i]*a[i+k];
    C[k]=c; E += (long)c*c;
  }
}

static void saveSeq(const char *path){
  char buf[N+2];
  for(int i=1;i<=N;i++) buf[i-1] = a[i]>0?'+':'-';
  buf[N]='\n'; buf[N+1]=0;
  FILE*f=fopen(path,"w");
  if(f){ fwrite(buf,1,N+1,f); fclose(f); }
}

static void initRandom(void){
  for(int i=-N;i<=2*N;i++) A[N+i]=0;
  for(int i=1;i<=N;i++) a[i] = (rnd()&1)?1:-1;
  fullEval();
}

static void initSkewRandom(void){
  for(int i=-N;i<=2*N;i++) A[N+i]=0;
  for(int i=1;i<=M;i++) a[i] = (rnd()&1)?1:-1;
  for(int i=1;i<=M;i++) a[N+1-i] = ((i+1)&1) ? a[i] : -a[i]; /* a_{N+1-i}=(-1)^{i+1}a_i */
  fullEval();
}

/* Legendre seed: prime p, length N = p-1 rotated Legendre */
static void initLegendre(int rot){
  /* find prime p = N+1 = 179 */
  int p = N+1;
  int leg[N+2];
  for(int i=1;i<=p;i++) leg[i] = 0;
  for(long x=1;x<p;x++) leg[(int)((x*x)%p)] = 1;
  for(int i=-N;i<=2*N;i++) A[N+i]=0;
  /* sequence s_j = legendre symbol of (j+rot) mod p, mapped +1/-1, skip one element */
  int cnt=0;
  for(int j=1;j<=p;j++){
    int idx = ((j+rot-1)%p)+1;
    int v;
    if(idx==0) v=1; /* never: idx in 1..p */
    if(idx==p) { continue; } /* skip element p (the 0 residue) */
    v = leg[idx]? -1 : 1; /* legendre +1 -> -1?? use standard: chi(0)=0 skipped */
    a[++cnt]=v;
    if(cnt==N) break;
  }
  while(cnt<N){ /* fallback fill */ a[++cnt]=1; }
  fullEval();
}

/* ---------------- tabu search, general bits ---------------- */
static void runTS(long maxiter, double tlimit, int tenlo, int tenhi, long stall,
                  const char *out, int verbose, long *iterOut)
{
  long iter=0, noimp=0;
  int tenure_span = tenhi-tenlo+1;
  while(iter<maxiter){
    if((iter & 255)==0){ if(now()>tlimit) break; }
    /* deltas for all single-bit flips */
    for(int i=1;i<=N;i++) delta[i]=0;
    for(int k=1;k<N;k++){
      int c=C[k];
      int p[5], q[5];
      for(int s=-2;s<=2;s++){ p[s+2] = -4*c*s; q[s+2] = 4*s*s; }
      signed char *am=a-k, *ap=a+k;
      for(int i=1;i<=N;i++){
        int s = am[i]+ap[i];
        delta[i] += a[i]*p[s+2] + q[s+2];
      }
    }
    long bd = 0x7fffffffffffffffL; int bi=-1;
    for(int i=1;i<=N;i++){
      long d = delta[i];
      int istabu = (tabu[i] > iter);
      if(istabu && E+d >= bestE) continue;
      if(d < bd || (d==bd && (rnd()&1))){ bd=d; bi=i; }
    }
    if(bi<0){ /* all tabu: pick best anyway */
      bd = 0x7fffffffffffffffL;
      for(int i=1;i<=N;i++){ if(delta[i]<bd){bd=delta[i];bi=i;} }
    }
    /* apply flip bi */
    {
      int i=bi, ai=a[i], t=-2*ai;
      for(int k=1;k<N;k++){
        int dC = t*(a[i-k]+a[i+k]);
        C[k]+=dC;
      }
      a[i] = -ai;
      E += bd;
      tabu[i] = (int)(iter + tenlo + (int)(rnd()%tenure_span));
    }
    iter++;
    if(E<bestE){
      bestE=E; noimp=0;
      saveSeq(out);
      if(verbose) fprintf(stderr,"iter %ld E=%ld t=%.1f\n",iter,E,now());
    } else {
      noimp++;
      if(noimp>stall){ /* restart */
        initRandom();
        memset(tabu,0,sizeof(tabu));
        noimp=0;
      }
    }
  }
  *iterOut = iter;
}

/* ---------------- tabu search, skew-symmetric (M free vars) ---------------- */
static void runTSskew(long maxiter, double tlimit, int tenlo, int tenhi, long stall,
                      const char *out, int verbose, long *iterOut)
{
  long iter=0, noimp=0;
  int tenure_span = tenhi-tenlo+1;
  long dsk[M+1];
  int tab[M+1];
  memset(tab,0,sizeof(tab));
  while(iter<maxiter){
    if((iter & 255)==0){ if(now()>tlimit) break; }
    for(int v=1;v<=M;v++) dsk[v]=0;
    for(int k=1;k<N;k++){
      int c=C[k];
      for(int v=1;v<=M;v++){
        int i=v, j=N+1-v;
        int dC = -2*(a[i]*(a[i-k]+a[i+k]) + a[j]*(a[j-k]+a[j+k]));
        if(k == (j-i)) dC += 4*a[i]*a[j];
        dsk[v] += 2*c*dC + dC*dC;
      }
    }
    long bd = 0x7fffffffffffffffL; int bv=-1;
    for(int v=1;v<=M;v++){
      long d=dsk[v];
      if(tab[v] > iter && E+d >= bestE) continue;
      if(d<bd || (d==bd && (rnd()&1))){ bd=d; bv=v; }
    }
    if(bv<0){ bd=0x7fffffffffffffffL; for(int v=1;v<=M;v++) if(dsk[v]<bd){bd=dsk[v];bv=v;} }
    {
      int v=bv, i=v, j=N+1-v;
      int ai=a[i], aj=a[j];
      for(int k=1;k<N;k++){
        int dC = -2*(ai*(a[i-k]+a[i+k]) + aj*(a[j-k]+a[j+k]));
        if(k == (j-i)) dC += 4*ai*aj;
        C[k]+=dC;
      }
      a[i]=-ai; a[j]=-aj;
      E += bd;
      tab[v] = (int)(iter + tenlo + (int)(rnd()%tenure_span));
    }
    iter++;
    if(E<bestE){
      bestE=E; noimp=0; saveSeq(out);
      if(verbose) fprintf(stderr,"iter %ld E=%ld t=%.1f\n",iter,E,now());
    } else {
      noimp++;
      if(noimp>stall){ initSkewRandom(); memset(tab,0,sizeof(tab)); noimp=0; }
    }
  }
  *iterOut=iter;
}

int main(int argc,char**argv){
  if(argc<6){ fprintf(stderr,"usage: %s seed seconds mode outfile [tenlo tenhi stall] [init]\n",argv[0]); return 1; }
  rs = (uint64_t)strtoull(argv[1],0,10)*2862933555777941757ULL + 3037000493ULL;
  if(rs==0) rs=1;
  double secs = atof(argv[2]);
  int mode = atoi(argv[3]);
  const char *out = argv[4];
  int tenlo=6, tenhi=14; long stall=3000;
  if(argc>7){ tenlo=atoi(argv[5]); tenhi=atoi(argv[6]); stall=atol(argv[7]); }
  int init = (argc>8)? atoi(argv[8]) : 0;

  if(mode==1) initSkewRandom();
  else if(init==1) initLegendre(0);
  else initRandom();
  bestE = E;
  saveSeq(out);
  double t0=now(), tlimit=t0+secs;
  long iters=0;
  if(mode==1) runTSskew(100000000000L,tlimit,tenlo,tenhi,stall,out,1,&iters);
  else runTS(100000000000L,tlimit,tenlo,tenhi,stall,out,1,&iters);
  fprintf(stderr,"done mode=%d iters=%ld bestE=%ld\n",mode,iters,bestE);
  return 0;
}
