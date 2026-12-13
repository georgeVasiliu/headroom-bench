#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 256
static int n = 178;
static int a[MAXN];
static int C[MAXN];
static long long E;
static int best_a[MAXN];
static long long best_E;
static unsigned long long rngstate = 88172645463325252ULL;
static int tabu[MAXN];
static int delta_arr[MAXN];

static inline unsigned long long xrand(void){
  rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17; return rngstate;
}
static inline int rnd(int m){ return (int)(xrand() % (unsigned long long)m); }

static void recompute(void){
  E = 0;
  for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c += a[i]*a[i+k]; C[k]=c; E += (long long)c*c; }
}

static void save_best(const char *fn){
  FILE *f=fopen(fn,"w");
  for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

static double cpu_now(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
  double tlimit = (argc>1)? atof(argv[1]) : 60.0;
  const char *outfn = (argc>2)? argv[2] : "best.txt";
  if(argc>3) rngstate = (unsigned long long)atoll(argv[3]) * 2654435761ULL + 12345ULL;
  int tenure_base = (argc>4)? atoi(argv[4]) : 10;
  int tenure_span = (argc>5)? atoi(argv[5]) : 10;
  best_E = 1LL<<60;
  double t0 = cpu_now();
  long long total_iter = 0;
  int restarts = 0;
  while(1){
    if(cpu_now()-t0 > tlimit) break;
    /* random init */
    for(int i=0;i<n;i++) a[i] = (rnd(2))?1:-1;
    recompute();
    for(int i=0;i<n;i++) tabu[i]=0;
    long long since_improve = 0;
    long long last_improve_iter = 0;
    int limit = 2000*n;
    for(long long iter=1;;iter++){
      total_iter++;
      /* compute deltas */
      int bj=-1; long long bd=0; long long bE=0;
      for(int j=0;j<n;j++){
        int aj=a[j]; long long d=0;
        for(int k=1;k<n;k++){
          int s=0;
          int jk=j+k; if(jk<n) s+=a[jk];
          jk=j-k; if(jk>=0) s+=a[jk];
          int dk = -2*aj*s;
          d += 2*(long long)C[k]*dk + (long long)dk*dk;
        }
        delta_arr[j]=(int)d;
        long long nE = E + d;
        if(tabu[j] > iter && nE >= best_E) continue; /* tabu & no aspiration */
        if(bj<0 || nE < bE){ bj=j; bE=nE; bd=d; }
      }
      /* apply */
      int j=bj; int aj=a[j];
      for(int k=1;k<n;k++){
        int s=0; int jk=j+k; if(jk<n) s+=a[jk]; jk=j-k; if(jk>=0) s+=a[jk];
        C[k] += -2*aj*s;
      }
      a[j] = -aj;
      E = bE;
      tabu[j] = (int)(iter + tenure_base + rnd(tenure_span));
      if(E < best_E){
        best_E = E; memcpy(best_a,a,sizeof(int)*n);
        save_best(outfn);
        since_improve = 0;
        fprintf(stderr,"E=%lld iter=%lld restarts=%d time=%.1f\n", best_E, total_iter, restarts, cpu_now()-t0);
      } else since_improve++;
      if(since_improve > limit) break;
      if(cpu_now()-t0 > tlimit) break;
    }
    restarts++;
  }
  /* final write */
  for(int i=0;i<n;i++) a[i]=best_a[i];
  save_best(outfn);
  fprintf(stderr,"FINAL best_E=%lld restarts=%d iters=%lld\n", best_E, restarts, total_iter);
  return 0;
}
