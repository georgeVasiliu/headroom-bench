#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <limits.h>

#define MAXN 256
#define MBITS 22
#define LMAX 16384

static int n = 178;
static int a[MAXN], C[MAXN], del[MAXN];
static int blocked[MAXN];
static long long E, bestE;
static uint64_t rs;
static char outfile[256];

static uint32_t mem[1u<<(MBITS-5)];
static uint64_t ring[LMAX];
static int ringpos=0, ringcnt=0, Lmem=1000;
static uint64_t Z[MAXN];
static uint64_t H;

static inline uint64_t rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static inline int ri(int m){ return (int)(rnd() % (uint64_t)m); }
static inline uint32_t memidx(uint64_t h){ return (uint32_t)((h*0x9E3779B97F4A7C15ULL)>>(64-MBITS)); }
static inline int memHas(uint64_t h){ uint32_t i=memidx(h); return (mem[i>>5]>>(i&31))&1; }
static void memClear(void){ memset(mem,0,sizeof(mem)); ringcnt=0; ringpos=0; }
static void memAdd(uint64_t h){
  if(ringcnt == Lmem){
    uint32_t oi = memidx(ring[ringpos]);
    mem[oi>>5] &= ~(1u<<(oi&31));
    ring[ringpos] = h; ringpos++; if(ringpos==Lmem) ringpos=0;
  } else {
    ring[ringcnt++] = h;
  }
  uint32_t i = memidx(h);
  mem[i>>5] |= 1u<<(i&31);
}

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
  H ^= Z[j];
  for(int k=1;k<n;k++){
    int d = 0;
    if(j-k>=0) d += a[j-k];
    if(j+k<n) d += a[j+k];
    d *= -2*aj;
    E += 2LL*C[k]*d + (long long)d*d;
    C[k] += d;
  }
}

int main(int argc, char **argv){
  uint64_t seed = (argc>1) ? strtoull(argv[1],0,10) : 1;
  long long maxIter = (argc>2) ? atoll(argv[2]) : 1000000;
  Lmem = (argc>3) ? atoi(argv[3]) : 1000;
  long long stag = (argc>4) ? atoll(argv[4]) : 100000;
  int pert = (argc>5) ? atoi(argv[5]) : 8;
  const char *initf = (argc>6) ? argv[6] : 0;
  if(Lmem > LMAX) Lmem = LMAX;
  rs = seed*88172645463325252ULL + 1234567ULL;
  for(int i=0;i<20;i++) rnd();
  for(int j=0;j<n;j++) Z[j] = rnd();
  snprintf(outfile, sizeof(outfile), "res_%llu.txt", (unsigned long long)seed);

  bestE = LLONG_MAX;
  long long it = 0;
  while(it < maxIter){
    if(initf && bestE==LLONG_MAX){
      FILE *f=fopen(initf,"r"); int i=0,c;
      if(f){ while((c=fgetc(f))!=EOF && i<n){ if(c=='+') a[i++]=1; else if(c=='-') a[i++]=-1; } fclose(f); }
      if(i!=n) for(int t=0;t<n;t++) a[t]=(rnd()&1)?1:-1;
    } else {
      for(int t=0;t<n;t++) a[t]=(rnd()&1)?1:-1;
    }
    computeC();
    H = 0;
    for(int j=0;j<n;j++) if(a[j]<0) H ^= Z[j];
    memClear();
    memAdd(H);
    long long runBest = E;
    int runA[MAXN]; memcpy(runA,a,sizeof(int)*n);
    long long lastImp = it;
    while(it < maxIter){
      computeDeltas();
      memset(blocked,0,sizeof(blocked));
      int bj = -1;
      for(;;){
        long long bd = LLONG_MAX; bj = -1;
        for(int j=0;j<n;j++){
          if(blocked[j]) continue;
          if(del[j] < bd){ bd = del[j]; bj = j; }
        }
        if(bj < 0) break;
        if(!memHas(H ^ Z[bj])) break;
        blocked[bj] = 1;
      }
      if(bj < 0){ memClear(); /* take best unblocked-less move */
        long long bd = LLONG_MAX;
        for(int j=0;j<n;j++) if(del[j]<bd){ bd=del[j]; bj=j; }
      }
      flip1(bj);
      memAdd(H);
      it++;
      if(E < bestE){
        bestE = E; saveBest();
        fprintf(stderr, "iter %lld new best E=%lld\n", it, bestE); fflush(stderr);
      }
      if(E < runBest){ runBest = E; memcpy(runA,a,sizeof(int)*n); lastImp = it; }
      if(it - lastImp > stag){
        memcpy(a,runA,sizeof(int)*n);
        int k = 2 + ri(pert);
        for(int t=0;t<k;t++){ int jj = ri(n); a[jj] = -a[jj]; }
        computeC();
        H = 0;
        for(int j=0;j<n;j++) if(a[j]<0) H ^= Z[j];
        memClear(); memAdd(H);
        lastImp = it;
      }
    }
  }
  fprintf(stderr, "done seed=%llu bestE=%lld\n", (unsigned long long)seed, bestE);
  return 0;
}
