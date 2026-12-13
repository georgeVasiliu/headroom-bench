#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <limits.h>
#include <math.h>

#define MAXN 256

static int n = 178;
static int a[MAXN], C[MAXN], del[MAXN], tabu[MAXN];
static long long E, bestE;
static uint64_t rs;
static char outfile[256];

static inline uint64_t rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static inline int ri(int m){ return (int)(rnd() % (uint64_t)m); }
static inline double rd(void){ return (rnd() >> 11) * (1.0/9007199254740992.0); }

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
  int mode = (argc>3) ? atoi(argv[3]) : 0;   /* 0 tabu, 1 SA */
  int tlo = (argc>4) ? atoi(argv[4]) : 6;
  int thi = (argc>5) ? atoi(argv[5]) : 18;
  long long stag = (argc>6) ? atoll(argv[6]) : 3000;
  int pert = (argc>7) ? atoi(argv[7]) : 8;
  double T0 = (argc>8) ? atof(argv[8]) : 200.0;
  double T1 = (argc>9) ? atof(argv[9]) : 1.0;
  rs = seed*88172645463325252ULL + 1234567ULL;
  for(int i=0;i<20;i++) rnd();
  snprintf(outfile, sizeof(outfile), "res_%llu.txt", (unsigned long long)seed);

  bestE = LLONG_MAX;
  long long it = 0;

  while(it < maxIter){
    for(int i=0;i<n;i++) a[i] = (rnd()&1)?1:-1;
    computeC();
    memset(tabu,0,sizeof(tabu));
    long long runBest = E;
    int runA[MAXN]; memcpy(runA,a,sizeof(int)*n);
    long long lastImp = it;
    long long startIt = it;
    if(mode==0){
      while(it < maxIter){
        int bj = -1; long long bd = LLONG_MAX;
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
        tabu[bj] = it + tlo + ri(thi-tlo+1);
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
          memset(tabu,0,sizeof(tabu));
          lastImp = it;
        }
      }
    } else {
      /* simulated annealing / threshold accepting with random single-bit moves */
      double frac0 = (double)(it - startIt) / (double)(maxIter > 0 ? maxIter : 1);
      double T = T0;
      long long chunk = maxIter/50; if(chunk < 1000) chunk = 1000;
      while(it < maxIter){
        double frac = (double)(it - startIt) / (double)(maxIter > 0 ? maxIter : 1);
        if(frac > 1.0) frac = 1.0;
        T = T0 * pow(T1/T0, frac);
        int j = ri(n);
        int aj = a[j];
        long long d = 0;
        for(int k=1;k<n;k++){
          int dd = 0;
          if(j-k>=0) dd += a[j-k];
          if(j+k<n) dd += a[j+k];
          dd *= -2*aj;
          d += 2LL*C[k]*dd + (long long)dd*dd;
        }
        if(d <= 0 || rd() < exp(-(double)d / T)){
          flip1(j);
          if(E < bestE){
            bestE = E; saveBest();
            fprintf(stderr, "iter %lld new best E=%lld\n", it, bestE); fflush(stderr);
          }
          if(E < runBest){ runBest = E; memcpy(runA,a,sizeof(int)*n); lastImp = it; }
        }
        it++;
        if(it - lastImp > stag){
          memcpy(a,runA,sizeof(int)*n);
          int k = 2 + ri(pert);
          for(int t=0;t<k;t++){ int jj = ri(n); a[jj] = -a[jj]; }
          computeC();
          lastImp = it; startIt = it;
        }
      }
    }
  }
  fprintf(stderr, "done seed=%llu mode=%d bestE=%lld\n", (unsigned long long)seed, mode, bestE);
  return 0;
}
