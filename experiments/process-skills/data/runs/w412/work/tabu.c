#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <limits.h>

#define MAXN 256

static int n = 178;
static int a[MAXN], C[MAXN], del[MAXN], tabu[MAXN];
static int bA[MAXN];
static long long E, bestE;
static uint64_t rs;
static int mode = 0;      /* 0 = general single flips, 1 = quasi-skew pair flips */
static char outfile[256];

static inline uint64_t rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static inline int ri(int m){ return (int)(rnd() % (uint64_t)m); }

static void computeC(void){
  E = 0;
  for(int k=1;k<n;k++){
    int c=0;
    for(int i=0;i+k<n;i++) c += a[i]*a[i+k];
    C[k]=c; E += (long long)c*c;
  }
}

static void saveBest(void){
  FILE *f = fopen(outfile, "w");
  if(!f) return;
  for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-', f);
  fputc('\n', f);
  fclose(f);
}

/* fast delta for single flip (general mode) */
static void computeDeltas(void){
  const int base = 4*(n-1);
  for(int j=0;j<n;j++){
    int s0=0,s1=0,s2=0,s3=0,i;
    for(i=0;i+3<j;i+=4){
      s0 += C[j-i]*a[i];
      s1 += C[j-i-1]*a[i+1];
      s2 += C[j-i-2]*a[i+2];
      s3 += C[j-i-3]*a[i+3];
    }
    for(;i<j;i++) s0 += C[j-i]*a[i];
    for(i=j+1;i+3<n;i+=4){
      s0 += C[i-j]*a[i];
      s1 += C[i-j+1]*a[i+1];
      s2 += C[i-j+2]*a[i+2];
      s3 += C[i-j+3]*a[i+3];
    }
    for(;i<n;i++) s0 += C[i-j]*a[i];
    int s = s0+s1+s2+s3;
    int m = (j < n-1-j) ? j : n-1-j;
    int T0=0,T1=0,T2=0,T3=0,k;
    for(k=1;k+3<=m;k+=4){
      T0 += a[j-k]*a[j+k];
      T1 += a[j-k-1]*a[j+k+1];
      T2 += a[j-k-2]*a[j+k+2];
      T3 += a[j-k-3]*a[j+k+3];
    }
    for(;k<=m;k++) T0 += a[j-k]*a[j+k];
    int T = T0+T1+T2+T3;
    del[j] = -4*a[j]*s + base + 8*T;
  }
}

static void flip1(int j){
  int aj = a[j];
  a[j] = -aj;
  for(int k=1;k<n;k++){
    int d = 0;
    if(j-k>=0) d += a[j-k];
    if(j+k<n) d += a[j+k];
    d *= -2*aj;
    E += 2LL*C[k]*d + (long long)d*d;
    C[k] += d;
  }
}

/* pair delta for quasi-skew mode: flip j and p = n-1-j */
static long long deltaPair(int j, int p){
  int aj = a[j], ap = a[p];
  int dist = p - j;
  long long dE = 0;
  for(int k=1;k<n;k++){
    int d = -2*aj*(( (j-k>=0)?a[j-k]:0 ) + ( (j+k<n)?a[j+k]:0 ))
        -2*ap*(( (p-k>=0)?a[p-k]:0 ) + ( (p+k<n)?a[p+k]:0 ));
    if(k==dist) d += 4*aj*ap;   /* both endpoints flipped: pair cancels */
    dE += 2LL*C[k]*d + (long long)d*d;
  }
  return dE;
}

static void applyPair(int j, int p){
  int aj = a[j], ap = a[p];
  int dist = p - j;
  a[j] = -aj; a[p] = -ap;
  for(int k=1;k<n;k++){
    int d = -2*aj*(( (j-k>=0)?a[j-k]:0 ) + ( (j+k<n)?a[j+k]:0 ))
            -2*ap*(( (p-k>=0)?a[p-k]:0 ) + ( (p+k<n)?a[p+k]:0 ));
    if(k==dist) d += 4*aj*ap;
    E += 2LL*C[k]*d + (long long)d*d;
    C[k] += d;
  }
}

static int cmpd(const void *x, const void *y){
  int i = *(const int*)x, j = *(const int*)y;
  if(del[i] < del[j]) return -1;
  if(del[i] > del[j]) return 1;
  return 0;
}

int main(int argc, char **argv){
  uint64_t seed = (argc>1) ? strtoull(argv[1],0,10) : 1;
  long long maxIter = (argc>2) ? atoll(argv[2]) : 1000000;
  mode = (argc>3) ? atoi(argv[3]) : 0;
  const char *initf = (argc>4) ? argv[4] : 0;
  rs = seed*88172645463325252ULL + 1234567ULL;
  for(int i=0;i<20;i++) rnd();
  snprintf(outfile, sizeof(outfile), "res_%llu.txt", (unsigned long long)seed);

  bestE = LLONG_MAX;
  if(initf){
    FILE *f=fopen(initf,"r");
    if(f){
      int i=0,c;
      while((c=fgetc(f))!=EOF && i<n){ if(c=='+') a[i++]=1; else if(c=='-') a[i++]=-1; }
      fclose(f);
      if(i==n){
        computeC();
        bestE = E; memcpy(bA,a,sizeof(int)*n); saveBest();
      }
    }
  }

  long long it = 0;
  int half = n/2;
  while(it < maxIter){
    /* random start */
    if(mode==0){
      for(int i=0;i<n;i++) a[i] = (rnd()&1)?1:-1;
    } else {
      for(int j=0;j<half;j++){
        int v = (rnd()&1)?1:-1;
        a[j] = v;
        a[n-1-j] = ((j+1)&1) ? -v : v;
      }
    }
    computeC();
    memset(tabu,0,sizeof(tabu));
    long long runBest = E;
    int runA[MAXN]; memcpy(runA,a,sizeof(int)*n);
    long long lastImp = it;
    long long stag = 2000 + ri(2000);
    while(it < maxIter){
      int bj = -1; long long bd = LLONG_MAX;
      if(mode==0){
        computeDeltas();
        for(int j=0;j<n;j++){
          if(tabu[j] > it && E + del[j] >= bestE) continue;
          if(del[j] < bd){ bd = del[j]; bj = j; }
        }
        if(bj < 0){
          bd = LLONG_MAX;
          for(int j=0;j<n;j++) if(del[j]<bd){ bd=del[j]; bj=j; }
        }
        flip1(bj);
        tabu[bj] = it + 6 + ri(12);
      } else {
        for(int j=0;j<half;j++){
          long long d = deltaPair(j, n-1-j);
          del[j] = (int)d;
          if(tabu[j] > it && E + d >= bestE) continue;
          if(d < bd){ bd = d; bj = j; }
        }
        if(bj < 0){
          bd = LLONG_MAX;
          for(int j=0;j<half;j++) if(del[j]<bd){ bd=del[j]; bj=j; }
        }
        applyPair(bj, n-1-bj);
        tabu[bj] = it + 6 + ri(12);
      }
      it++;
      if(E < bestE){
        bestE = E; memcpy(bA,a,sizeof(int)*n); saveBest();
        fprintf(stderr, "iter %lld new best E=%lld\n", it, bestE);
        fflush(stderr);
      }
      if(E < runBest){ runBest = E; memcpy(runA,a,sizeof(int)*n); lastImp = it; }
      if(it - lastImp > stag){
        memcpy(a,runA,sizeof(int)*n);
        if(mode==0){
          int k = 3 + ri(10);
          for(int t=0;t<k;t++){ int jj = ri(n); a[jj] = -a[jj]; }
        } else {
          int k = 2 + ri(6);
          for(int t=0;t<k;t++){
            int j = ri(half);
            a[j] = -a[j];
            a[n-1-j] = -a[n-1-j];
          }
        }
        computeC();
        memset(tabu,0,sizeof(tabu));
        lastImp = it;
      }
    }
  }
  fprintf(stderr, "done seed=%llu mode=%d bestE=%lld\n", (unsigned long long)seed, mode, bestE);
  return 0;
}
