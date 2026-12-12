#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <limits.h>
#include <time.h>

#define MAXN 256
static int n = 178;
static int a[MAXN], C[MAXN], del[MAXN], bA[MAXN];
static long long E, bestE;
static uint64_t rs;
static char outfile[256];
static inline uint64_t rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static inline int ri(int m){ return (int)(rnd() % (uint64_t)m); }

static void computeC(void){
  E = 0;
  for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c += a[i]*a[i+k]; C[k]=c; E += (long long)c*c; }
}
static void saveBest(void){
  for(int pass=0;pass<2;pass++){
    const char *fn = pass? outfile : "solution.txt";
    FILE *f = fopen(fn,"w"); if(!f) continue;
    for(int i=0;i<n;i++) fputc(bA[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
  }
}
static void computeDeltas(void){
  const int base = 4*(n-1);
  for(int j=0;j<n;j++){
    int s=0,T=0;
    for(int i=0;i<j;i++) s += C[j-i]*a[i];
    for(int i=j+1;i<n;i++) s += C[i-j]*a[i];
    int m = (j < n-1-j) ? j : n-1-j;
    for(int k=1;k<=m;k++) T += a[j-k]*a[j+k];
    del[j] = -4*a[j]*s + base + 8*T;
  }
}
static void applyPair(int p,int q){
  int ap=a[p], aq=a[q]; int dist=q-p;
  a[p]=-ap; a[q]=-aq;
  for(int k=1;k<n;k++){
    int d = -2*ap*(( (p-k>=0)?a[p-k]:0 ) + ( (p+k<n)?a[p+k]:0 ))
            -2*aq*(( (q-k>=0)?a[q-k]:0 ) + ( (q+k<n)?a[q+k]:0 ));
    if(k==dist) d += 4*ap*aq;
    E += 2LL*C[k]*d + (long long)d*d;
    C[k] += d;
  }
}
static long long deltaPair(int p,int q){
  int ap=a[p], aq=a[q]; int dist=q-p;
  long long dE=0;
  for(int k=1;k<n;k++){
    int d = -2*ap*(( (p-k>=0)?a[p-k]:0 ) + ( (p+k<n)?a[p+k]:0 ))
            -2*aq*(( (q-k>=0)?a[q-k]:0 ) + ( (q+k<n)?a[q+k]:0 ));
    if(k==dist) d += 4*ap*aq;
    dE += 2LL*C[k]*d + (long long)d*d;
  }
  return dE;
}
static void applyFlip(int j){
  int aj=a[j]; a[j]=-aj;
  for(int k=1;k<n;k++){
    int d=0;
    if(j-k>=0) d += a[j-k];
    if(j+k<n) d += a[j+k];
    d *= -2*aj;
    E += 2LL*C[k]*d + (long long)d*d;
    C[k] += d;
  }
}

int main(int argc,char**argv){
  uint64_t seed = (argc>1)? strtoull(argv[1],0,10) : 1;
  double limit = (argc>2)? atof(argv[2]) : 20.0;
  const char *initf = (argc>3)? argv[3] : "solution.txt";
  rs = seed*88172645463325252ULL + 1234567ULL;
  for(int i=0;i<20;i++) rnd();
  snprintf(outfile,sizeof(outfile),"res_%llu.txt",(unsigned long long)seed);
  clock_t t0 = clock();
  bestE = LLONG_MAX;
  {
    FILE *f=fopen(initf,"r"); int i=0,c;
    if(f){ while((c=fgetc(f))!=EOF && i<n){ if(c=='+') a[i++]=1; else if(c=='-') a[i++]=-1; } fclose(f); }
    if(i!=n){ for(int t=0;t<n;t++) a[t]=(rnd()&1)?1:-1; }
    computeC(); bestE=E; memcpy(bA,a,sizeof(int)*n);
    fprintf(stderr,"loaded E=%lld\n",bestE);
  }
  long long cycles=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < limit){
    cycles++;
    /* 1-flip steepest descent to local optimum */
    for(;;){
      computeDeltas();
      int bj=-1; long long bd=0;
      for(int j=0;j<n;j++) if(del[j]<bd){ bd=del[j]; bj=j; }
      if(bj<0) break;
      applyFlip(bj);
      if(E < bestE){ bestE=E; memcpy(bA,a,sizeof(int)*n); saveBest();
        fprintf(stderr,"t=%.1f 1flip E=%lld\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestE); fflush(stderr); }
    }
    /* best 2-flip move */
    long long bd2=0; int bp=-1,bq=-1;
    for(int p=0;p<n;p++) for(int q=p+1;q<n;q++){
      long long d = deltaPair(p,q);
      if(d<bd2){ bd2=d; bp=p; bq=q; }
    }
    if(bp>=0){
      applyPair(bp,bq);
      if(E < bestE){ bestE=E; memcpy(bA,a,sizeof(int)*n); saveBest();
        fprintf(stderr,"t=%.1f 2flip E=%lld\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestE); fflush(stderr); }
    } else {
      /* perturb: random 3..7 flips from best */
      memcpy(a,bA,sizeof(int)*n);
      int k = 3 + ri(5);
      for(int t=0;t<k;t++){ int j=ri(n); a[j]=-a[j]; }
      computeC();
    }
  }
  fprintf(stderr,"done bestE=%lld cycles=%lld\n",bestE,cycles);
  return 0;
}
