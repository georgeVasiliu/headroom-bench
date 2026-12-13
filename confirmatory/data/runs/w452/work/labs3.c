#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <immintrin.h>

#define N 178
#define OFF 256
#define ASZ (OFF + 2*N + 128)

static float A[ASZ];
static float C[N+16];
static float T[N+16];
static float U[N+16];
static float base_[N];
static int a[N];
static int tabu[N];
static int best_a[N];
static long long best_E, E;

static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }
static double t0;
static inline double cpu_now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static void init_state(void){
  memset(A,0,sizeof(A)); memset(C,0,sizeof(C)); memset(T,0,sizeof(T));
  for(int i=0;i<N;i++) A[OFF+i]=(float)a[i];
  E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=(float)c; E+=(long long)c*c; }
  for(int j=0;j<N;j++){ int s=0; for(int k=1;k<N;k++){ if(j-k>=0&&j+k<N) s+=a[j-k]*a[j+k]; } T[j]=(float)s; }
  for(int j=0;j<N;j++){ int l=j<N-1?j:N-1; int r=N-1-j<N-1?N-1-j:N-1; base_[j]=(float)(l+r); }
}

static void save_best(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++) fputc(best_a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static inline void compute_U(void){
  for(int j0=0;j0<N;j0+=16){
    __m512 acc=_mm512_setzero_ps();
    const float *b=&A[OFF+j0];
    int kp=N-1-j0;
    int km=j0+15; if(km>N-1) km=N-1;
    for(int k=1;k<=kp;k++) acc=_mm512_fmadd_ps(_mm512_set1_ps(C[k]),_mm512_loadu_ps(b+k),acc);
    for(int k=1;k<=km;k++) acc=_mm512_fmadd_ps(_mm512_set1_ps(C[k]),_mm512_loadu_ps(b-k),acc);
    _mm512_storeu_ps(&U[j0],acc);
  }
}

/* brute-force state recompute (for verification) */
static long long bf_E(void){ long long e=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k]; e+=(long long)c*c;} return e; }

int main(int argc,char**argv){
  double tlimit=(argc>1)?atof(argv[1]):60.0;
  const char*outfn=(argc>2)?argv[2]:"best.txt";
  rs=(argc>3)?(unsigned long long)atoll(argv[3]):12345ULL;
  rs=rs*6364136223846793005ULL+1442695040888963407ULL;
  int tlo=(argc>4)?atoi(argv[4]):10;
  int thi=(argc>5)?atoi(argv[5]):20;
  long long stag=(argc>6)?atoll(argv[6]):200000; /* iterations without global improvement -> kick */
  int kickpct=(argc>7)?atoi(argv[7]):12;
  int verify=(argc>8)?atoi(argv[8]):0;
  best_E=1LL<<60; t0=cpu_now();
  long long total=0; int restarts=0;
  while(cpu_now()-t0<tlimit){
    for(int i=0;i<N;i++) a[i]=rnd(2)?1:-1;
    init_state();
    for(int i=0;i<N;i++) tabu[i]=0;
    long long last=0;
    int fresh=1;
    for(long long it=1;;it++){
      total++;
      compute_U();
      int bj=-1; long long bE=0; float bd=1e30f;
      for(int j=0;j<N;j++){
        float d=-4.0f*(float)a[j]*U[j]+4.0f*(base_[j]+2.0f*T[j]);
        long long nE=E+(long long)lroundf(d);
        if(tabu[j]>(int)it && nE>=best_E) continue;
        if(nE<bE||bj<0){ bj=j; bE=nE; bd=d; }
      }
      int p=bj, ap=a[p];
      for(int k=1;k<N;k++) C[k]+=-2.0f*(float)ap*(A[OFF+p+k]+A[OFF+p-k]);
      for(int j=0;j<N;j++){ if(j!=p) T[j]-=2.0f*(float)ap*A[OFF+2*j-p]; }
      A[OFF+p]=(float)(-ap); a[p]=-ap; E=bE;
      tabu[p]=(int)(it+tlo+rnd(thi-tlo+1));
      if(verify && (it%5000)==0){
        long long e2=bf_E();
        if(e2!=E){ fprintf(stderr,"MISMATCH it=%lld E=%lld bf=%lld\n",it,E,e2); return 1; }
      }
      if(E<best_E){
        best_E=E; memcpy(best_a,a,sizeof(a));
        save_best(outfn);
        fprintf(stderr,"E=%lld it=%lld total=%lld t=%.1f\n",best_E,it,total,cpu_now()-t0);
        last=it;
      }
      if(it-last>stag){
        /* kick from best */
        if(rnd(4)==0 || fresh){ for(int i=0;i<N;i++) a[i]=rnd(2)?1:-1; }
        else { memcpy(a,best_a,sizeof(a)); int nk=1+rnd(N*kickpct/100); for(int t=0;t<nk;t++){ int q=rnd(N); a[q]=-a[q]; } }
        init_state(); fresh=0;
        for(int i=0;i<N;i++) tabu[i]=0;
        last=it; restarts++;
      }
      if((it&255)==0 && cpu_now()-t0>tlimit) break;
    }
  }
  fprintf(stderr,"FINAL E=%lld restarts=%d total=%lld\n",best_E,restarts,total);
  return 0;
}
