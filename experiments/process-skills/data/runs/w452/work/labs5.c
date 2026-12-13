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
static int a[N+16];
static int tabu[N+16];
static int nEarr[N+16];
static int best_a[N+16];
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
  for(int j=0;j<N;j++){ int l=(j<N-1?j:N-1); int r=(N-1-j<N-1?N-1-j:N-1); base_[j]=(float)(l+r); }
}

static void save_best(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++) fputc(best_a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static inline void compute_U(void){
  for(int j0=0;j0<N;j0+=16){
    __m512 s0=_mm512_setzero_ps(),s1=s0,s2=s0,s3=s0;
    const float *b=&A[OFF+j0];
    int kp=N-1-j0, km=j0+15; if(km>N-1) km=N-1;
    int k=1;
    for(;k+3<=kp;k+=4){
      s0=_mm512_fmadd_ps(_mm512_set1_ps(C[k]),  _mm512_loadu_ps(b+k),  s0);
      s1=_mm512_fmadd_ps(_mm512_set1_ps(C[k+1]),_mm512_loadu_ps(b+k+1),s1);
      s2=_mm512_fmadd_ps(_mm512_set1_ps(C[k+2]),_mm512_loadu_ps(b+k+2),s2);
      s3=_mm512_fmadd_ps(_mm512_set1_ps(C[k+3]),_mm512_loadu_ps(b+k+3),s3);
    }
    for(;k<=kp;k++) s0=_mm512_fmadd_ps(_mm512_set1_ps(C[k]),_mm512_loadu_ps(b+k),s0);
    k=1;
    for(;k+3<=km;k+=4){
      s0=_mm512_fmadd_ps(_mm512_set1_ps(C[k]),  _mm512_loadu_ps(b-k),  s0);
      s1=_mm512_fmadd_ps(_mm512_set1_ps(C[k+1]),_mm512_loadu_ps(b-k-1),s1);
      s2=_mm512_fmadd_ps(_mm512_set1_ps(C[k+2]),_mm512_loadu_ps(b-k-2),s2);
      s3=_mm512_fmadd_ps(_mm512_set1_ps(C[k+3]),_mm512_loadu_ps(b-k-3),s3);
    }
    for(;k<=km;k++) s0=_mm512_fmadd_ps(_mm512_set1_ps(C[k]),_mm512_loadu_ps(b-k),s0);
    s0=_mm512_add_ps(s0,s1); s2=_mm512_add_ps(s2,s3); s0=_mm512_add_ps(s0,s2);
    _mm512_storeu_ps(&U[j0],s0);
  }
}

static inline int pick(void){
  __m512i itv=_mm512_set1_epi32((int)0);(void)itv;
  return 0;
}

int main(int argc,char**argv){
  double tlimit=(argc>1)?atof(argv[1]):60.0;
  const char*outfn=(argc>2)?argv[2]:"best.txt";
  rs=(argc>3)?(unsigned long long)atoll(argv[3]):12345ULL;
  rs=rs*6364136223846793005ULL+1442695040888963407ULL;
  int tlo=(argc>4)?atoi(argv[4]):10;
  int thi=(argc>5)?atoi(argv[5]):20;
  long long stag=(argc>6)?atoll(argv[6]):200000;
  int kickpct=(argc>7)?atoi(argv[7]):6;
  int kickpct2=(argc>9)?atoi(argv[9]):25;
  int verify=(argc>8)?atoi(argv[8]):0;
  const char*startfile=(argc>10)?argv[10]:NULL;
  int firststart=1;
  best_E=1LL<<60; t0=cpu_now();
  long long total=0; int restarts=0;
  const __m512 c4=_mm512_set1_ps(4.0f), c2=_mm512_set1_ps(2.0f);
  while(cpu_now()-t0<tlimit){
    if(startfile && firststart){
      FILE*f=fopen(startfile,"r"); int i=0,c;
      for(int t=0;t<N+16;t++) a[t]=0;
      while((c=fgetc(f))!=EOF){ if(c=='+'){a[i++]=1;} else if(c=='-'){a[i++]=-1;} if(i>=N)break; }
      fclose(f);
      firststart=0;
      memcpy(best_a,a,sizeof(a));
      init_state(); best_E=E;
      fprintf(stderr,"start E=%lld\n",E);
    } else {
      for(int i=0;i<N+16;i++) a[i]=(i<N)?(rnd(2)?1:-1):0;
      init_state();
    }
    for(int i=0;i<N+16;i++) tabu[i]=0;
    long long last=0;
    int fresh=1;
    for(long long it=1;;it++){
      total++;
      compute_U();
      __m512i itv=_mm512_set1_epi32((int)it);
      __m512i bes=_mm512_set1_epi32((int)best_E);
      __m512i Ev=_mm512_set1_epi32((int)E);
      __m512 vmin=_mm512_set1_ps(1e30f);
      const int valid0 = 0xFFFF;
      for(int j0=0;j0<N;j0+=16){
        __mmask16 validm = (j0+16<=N)? (__mmask16)valid0 : (__mmask16)((1u<<(N-j0))-1u);
        __m512 u=_mm512_loadu_ps(&U[j0]);
        __m512 av=_mm512_cvtepi32_ps(_mm512_loadu_si512((const void*)&a[j0]));
        __m512 tv=_mm512_loadu_ps(&T[j0]);
        __m512 bv=_mm512_loadu_ps(&base_[j0]);
        __m512 d=_mm512_fnmadd_ps(c4,_mm512_mul_ps(av,u),_mm512_mul_ps(c4,_mm512_fmadd_ps(c2,tv,bv)));
        __m512i ne=_mm512_add_epi32(_mm512_cvtps_epi32(d),Ev);
        _mm512_storeu_si512((void*)&nEarr[j0],ne);
        __m512i tb=_mm512_loadu_si512((const void*)&tabu[j0]);
        __mmask16 tmask=_mm512_cmpgt_epi32_mask(tb,itv);
        __mmask16 amask=_mm512_cmplt_epi32_mask(ne,bes);
        __mmask16 allow=((~tmask)|amask)&validm;
        vmin=_mm512_mask_min_ps(vmin,allow,vmin,_mm512_cvtepi32_ps(ne));
      }
      int minv=(int)_mm512_reduce_min_ps(vmin);
      int p=-1;
      for(int j=0;j<N;j++){ if(nEarr[j]==minv){ if(tabu[j]>(int)it && nEarr[j]>=best_E) continue; p=j; break; } }
      if(p<0){ for(int j=0;j<N;j++){ if(nEarr[j]==minv){ p=j; break; } } }
      int ap=a[p];
      for(int k=1;k<N;k++) C[k]+=-2.0f*(float)ap*(A[OFF+p+k]+A[OFF+p-k]);
      for(int j=0;j<N;j++){ if(j!=p) T[j]-=2.0f*(float)ap*A[OFF+2*j-p]; }
      A[OFF+p]=(float)(-ap); a[p]=-ap; E=minv;
      tabu[p]=(int)(it+tlo+rnd(thi-tlo+1));
      if(verify && (it%20000)==0){
        long long e2=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k]; e2+=(long long)c*c;}
        if(e2!=E){ fprintf(stderr,"MISMATCH it=%lld E=%lld bf=%lld\n",it,E,e2); return 1; }
      }
      if(E<best_E){
        best_E=E; memcpy(best_a,a,sizeof(a));
        save_best(outfn);
        fprintf(stderr,"E=%lld it=%lld total=%lld t=%.1f\n",best_E,it,total,cpu_now()-t0);
        last=it;
      }
      if(it-last>stag){
        int r=rnd(100);
        if(r<(startfile?6:20) || fresh){ for(int i=0;i<N;i++) a[i]=rnd(2)?1:-1; }
        else { memcpy(a,best_a,sizeof(a)); int pct=(r<60)?kickpct:kickpct2; int nk=1+rnd(N*pct/100); for(int t=0;t<nk;t++){ int q=rnd(N); a[q]=-a[q]; } }
        init_state();
        for(int i=0;i<N+16;i++) tabu[i]=0;
        last=it; restarts++; fresh=0;
      }
      if((it&255)==0 && cpu_now()-t0>tlimit) break;
    }
  }
  fprintf(stderr,"FINAL E=%lld restarts=%d total=%lld\n",best_E,restarts,total);
  return 0;
}
