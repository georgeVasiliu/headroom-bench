#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <immintrin.h>

#define MAXN 256
#define OFF  256
static int n = 178;
static int a[MAXN];
static int C[MAXN];
static long long E;
static unsigned long long rs;
static int best_a[MAXN];
static long long best_E;
static const char *outpath;
static int bpad[3*MAXN+256];
static __attribute__((aligned(64))) int dEbuf[192+32];
static int tabu_until[MAXN];

static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }
static double now_s(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void init_C(void){
  for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c+=a[i]*a[i+k]; C[k]=c; }
  E=0; for(int k=1;k<n;k++) E+=(long long)C[k]*C[k];
  memset(bpad,0,sizeof(bpad));
  for(int i=0;i<n;i++) bpad[OFF+i]=a[i];
}
static inline void apply_flip(int i){
  const int ai=a[i]; long long dE=0;
  int m = (i < n-1-i) ? i : (n-1-i);
  int kmax = (i > n-1-i) ? i : (n-1-i);
  int k=1;
  for(; k<=m; k++){ int dc = -2*ai*(a[i-k]+a[i+k]); dE += (long long)dc*(2*C[k]+dc); C[k]+=dc; }
  if(i < n-1-i){ for(; k<=kmax; k++){ int dc=-2*ai*a[i+k]; dE += (long long)dc*(2*C[k]+dc); C[k]+=dc; } }
  else { for(; k<=kmax; k++){ int dc=-2*ai*a[i-k]; dE += (long long)dc*(2*C[k]+dc); C[k]+=dc; } }
  a[i]=-ai; bpad[OFF+i]=a[i]; E+=dE;
}
static void save_best(void){
  FILE*f=fopen(outpath,"w");
  for(int i=0;i<n;i++) fputc(best_a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static inline void note_best(void){
  if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(int)*n); save_best(); }
}

static inline void scan_deltas(void){
  int nv=(n+15)/16;
  __m512i z=_mm512_setzero_si512();
  for(int v=0; v<nv; v++) _mm512_store_si512((void*)(dEbuf+16*v), z);
  for(int k=1;k<n;k++){
    const int *plo=bpad+OFF-k, *phi=bpad+OFF+k;
    __m512i ck=_mm512_set1_epi32(C[k]);
    for(int v=0; v<nv; v++){
      __m512i x=_mm512_loadu_si512((const void*)(plo+16*v));
      __m512i y=_mm512_loadu_si512((const void*)(phi+16*v));
      __m512i av=_mm512_loadu_si512((const void*)(a+16*v));
      __m512i s=_mm512_add_epi32(x,y);
      __m512i u=_mm512_mullo_epi32(av,s);
      __m512i t=_mm512_mullo_epi32(u,_mm512_sub_epi32(u,ck));
      t=_mm512_slli_epi32(t,2);
      __m512i acc=_mm512_load_si512((const void*)(dEbuf+16*v));
      _mm512_store_si512((void*)(dEbuf+16*v), _mm512_add_epi32(acc,t));
    }
  }
}

/* tabu search from current state */
static void tabu_run(long long maxiter,int tmin,int tmax,int stag){
  memset(tabu_until,0,sizeof(tabu_until));
  long long since=0;
  for(long long iter=1; iter<=maxiter; iter++){
    scan_deltas();
    long long bd=0; int bi=-1;
    for(int i=0;i<n;i++){
      int d=dEbuf[i];
      if(tabu_until[i]>(int)iter && E+d>=best_E) continue;
      if(bi<0 || d<bd){ bd=d; bi=i; }
    }
    if(bi<0) bi=(int)(rnd()%(unsigned)n);
    apply_flip(bi);
    tabu_until[bi]=(int)(iter+tmin+(int)(rnd()%(unsigned)(tmax-tmin+1)));
    if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(int)*n); save_best(); since=0; }
    else if(++since>stag) break;
  }
}

#define MAXP 24
static int pop[MAXP][MAXN];
static long long popE[MAXP];
static int P=10;

static void insert_pop(void){
  /* insert current a,E if better than worst and not duplicate */
  if(E>=popE[P-1]) return;
  for(int p=0;p<P;p++) if(popE[p]==E && memcmp(pop[p],a,sizeof(int)*n)==0) return;
  memcpy(pop[P-1],a,sizeof(int)*n); popE[P-1]=E;
  for(int j=P-1;j>0 && popE[j]<popE[j-1];j--){
    long long t=popE[j]; popE[j]=popE[j-1]; popE[j-1]=t;
    int tmp[MAXN]; memcpy(tmp,pop[j],sizeof(int)*n); memcpy(pop[j],pop[j-1],sizeof(int)*n); memcpy(pop[j-1],tmp,sizeof(int)*n);
  }
}

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):5.0;
  rs = argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
  if(argc>3) n=atoi(argv[3]);
  if(argc>4) P=atoi(argv[4]);
  if(rs==0) rs=1;
  best_E=1LL<<60; for(int p=0;p<MAXP;p++) popE[p]=1LL<<60;
  outpath=getenv("OUT"); if(!outpath) outpath="best.txt";
  { const char*st=getenv("START");
    if(st){ FILE*f=fopen(st,"r"); if(f){ int i=0,ch; while((ch=fgetc(f))!=EOF && i<n){ if(ch=='+'){best_a[i]=1;i++;} else if(ch=='-'){best_a[i]=-1;i++;} } fclose(f);
      if(i==n){ long long e=0; for(int k=1;k<n;k++){ long long c=0; for(int j=0;j+k<n;j++) c+=(long long)best_a[j]*best_a[j+k]; e+=c*c; } best_E=e; fprintf(stderr,"START loaded E=%lld\n",e);} } } }
  int tmin = argc>5?atoi(argv[5]):4;
  int tmax = argc>6?atoi(argv[6]):12;
  int stag1 = argc>7?atoi(argv[7]):4000;
  int stag2 = argc>8?atoi(argv[8]):1200;
  double frac_ma = argc>9?atof(argv[9]):0.5;
  memset(bpad,0,sizeof(bpad));
  for(int i=0;i<n;i++) a[i]=0;
  double t0=now_s();
  /* phase 1: fill population */
  for(int p=0;p<P;p++){
    for(int i=0;i<n;i++) a[i]=(rnd()&1)?1:-1;
    init_C();
    tabu_run(200000,tmin,tmax,stag1);
    insert_pop();
    if(now_s()-t0>tlimit*frac_ma) break;
  }
  fprintf(stderr,"phase1 done best=%lld popE0=%lld popElast=%lld t=%.1f\n",best_E,popE[0],popE[P-1],now_s()-t0);
  long long kids=0;
  while(1){
    double el=now_s()-t0;
    if(el>tlimit) break;
    double u=urand();
    if(u<0.12){ /* random restart */
      for(int i=0;i<n;i++) a[i]=(rnd()&1)?1:-1;
      init_C();
      tabu_run(200000,tmin,tmax,stag1);
      insert_pop();
    } else if(u<0.25){ /* intensify from global best with kicks */
      memcpy(a,best_a,sizeof(int)*n); init_C();
      int k=2+(int)(rnd()%6u);
      for(int t=0;t<k;t++){ int i=(int)(rnd()%(unsigned)n); apply_flip(i); }
      tabu_run(200000,tmin,tmax,stag2);
      insert_pop();
    } else { /* crossover */
      int p1=(int)(rnd()%(unsigned)P), p2=(int)(rnd()%(unsigned)P);
      if(p1==p2) p2=(p2+1)%P;
      for(int i=0;i<n;i++) a[i]=(rnd()&1)?pop[p1][i]:pop[p2][i];
      init_C();
      if(urand()<0.25){ int k=1+(int)(rnd()%3u); for(int t=0;t<k;t++){int i=(int)(rnd()%(unsigned)n); apply_flip(i);} }
      tabu_run(200000,tmin,tmax,stag2);
      insert_pop();
      kids++;
    }
  }
  save_best();
  fprintf(stderr,"kids=%lld BEST E=%lld F=%.3f score=%lld\n",kids,best_E,(double)n*n/(2.0*best_E),15842000000LL/best_E);
  return 0;
}
