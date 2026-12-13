#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <immintrin.h>

#define N 178
#define SZ 2048
#define OFF 512

static float A[SZ];
static float Rev[SZ];
static float C[256];
static float dlt[N];
static int a[N];
static int tabu[N];
static int best_a[N];
static long long best_E;
static long long E;

static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }

static double t0;
static inline double cpu_now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static void init_all(void){
  memset(A,0,sizeof(A)); memset(Rev,0,sizeof(Rev)); memset(C,0,sizeof(C));
  for(int i=0;i<N;i++){ A[OFF+i]=(float)a[i]; Rev[SZ-1-OFF-i]=(float)a[i]; }
  E=0;
  for(int k=1;k<N;k++){
    int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k];
    C[k]=(float)c; E+=(long long)c*c;
  }
}

static void save_best(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++) fputc(best_a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static inline void compute_deltas(void){
  for(int j=0;j<N;j++){
    int base = OFF+j;
    __m512 a1=_mm512_setzero_ps(), a2=_mm512_setzero_ps();
    for(int k=0;k<N;k+=16){
      __m512 x=_mm512_loadu_ps(&A[base+1+k]);
      __m512 y=_mm512_loadu_ps(&Rev[SZ-OFF-j+k]);
      __m512 s=_mm512_add_ps(x,y);
      __m512 c=_mm512_loadu_ps(&C[1+k]);
      a1=_mm512_fmadd_ps(c,s,a1);
      a2=_mm512_fmadd_ps(s,s,a2);
    }
    float s1=_mm512_reduce_add_ps(a1);
    float s2=_mm512_reduce_add_ps(a2);
    dlt[j] = -4.0f*(float)a[j]*s1 + 4.0f*s2;
  }
}

int main_orig(int argc,char**argv){
  double tlimit = (argc>1)? atof(argv[1]) : 60.0;
  const char*outfn = (argc>2)? argv[2] : "best.txt";
  rs = (argc>3)? (unsigned long long)atoll(argv[3]) : 12345ULL;
  rs = rs*6364136223846793005ULL + 1442695040888963407ULL;
  int tlo = (argc>4)? atoi(argv[4]) : 10;
  int thi = (argc>5)? atoi(argv[5]) : 25;
  int stag = (argc>6)? atoi(argv[6]) : 400; /* stagnation limit in units of N iterations */
  best_E = 1LL<<60;
  t0 = cpu_now();
  long long total=0; int restarts=0; int found=0;
  while(cpu_now()-t0 < tlimit){
    for(int i=0;i<N;i++) a[i] = rnd(2)?1:-1;
    init_all();
    for(int i=0;i<N;i++) tabu[i]=0;
    long long last=0; long long limit=(long long)stag*N;
    for(long long it=1;;it++){
      total++;
      compute_deltas();
      int bj=-1; long long bE=0;
      for(int j=0;j<N;j++){
        long long nE = E + (long long)lroundf(dlt[j]);
        if(tabu[j]>(int)it && nE>=best_E) continue;
        if(bj<0 || nE<bE){ bj=j; bE=nE; }
      }
      int p=bj;
      int ap=a[p];
      for(int k=1;k<N;k++) C[k] += -2.0f*(float)ap*(A[OFF+p+k]+A[OFF+p-k]);
      A[OFF+p]=(float)(-ap); Rev[SZ-1-OFF-p]=(float)(-ap);
      a[p]=-ap;
      E=bE;
      tabu[p]=(int)(it+tlo+rnd(thi-tlo+1));
      if(E<best_E){
        best_E=E; memcpy(best_a,a,sizeof(a)); found++;
        save_best(outfn);
        fprintf(stderr,"E=%lld it=%lld total=%lld t=%.1f\n",best_E,it,total,cpu_now()-t0);
        last=it;
      }
      if(it-last>limit) break;
      if((it&255)==0 && cpu_now()-t0>tlimit) break;
    }
    restarts++;
  }
  fprintf(stderr,"FINAL E=%lld restarts=%d total=%lld\n",best_E,restarts,total);
  return 0;
}

int main(){
  srand(7);
  for(int i=0;i<N;i++) a[i]= (rand()&1)?1:-1;
  init_all();
  fprintf(stderr,"E0=%lld\n",E);
  compute_deltas();
  for(int j=0;j<N;j++) printf("%d %lld\n", j, E+(long long)lroundf(dlt[j])-E);
  return 0;
}
