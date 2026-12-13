#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>
#include <immintrin.h>

#define N 178
#define PAD 192

static int8_t a[N];
static int16_t C16[PAD] __attribute__((aligned(64)));
static int16_t S[N][PAD] __attribute__((aligned(64)));
static int B[N];
static int de[N];
static int8_t bestseq[N];
static int bestE, Ecur;
static const char *outpath;

static uint64_t rs = 88172645463325252ULL;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline uint32_t rnd(uint32_t m){ return (uint32_t)(xr()%(uint64_t)m); }
static double cpu_now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static void save_best(const char*path){
  FILE*f=fopen(path,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(bestseq[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void consider(void){ if(Ecur<bestE){ bestE=Ecur; memcpy(bestseq,a,N); save_best(outpath);} }

static void init_from(const int8_t*seq){
  memcpy(a,seq,N);
  memset(C16,0,sizeof C16); memset(S,0,sizeof S); memset(B,0,sizeof B);
  Ecur=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=(int)a[i]*(int)a[i+k]; C16[k]=(int16_t)c; Ecur+=c*c; }
  for(int i=0;i<N;i++){
    int b=0;
    for(int k=1;k<N;k++){
      int s=0;
      if(i-k>=0) s+=a[i-k];
      if(i+k<N) s+=a[i+k];
      S[i][k]=(int16_t)s; b+=s*s;
    }
    B[i]=b;
  }
}
static inline void eval_all(void){
  const __m256i *crow=(const __m256i*)C16;
  for(int i=0;i<N;i++){
    const __m256i *srow=(const __m256i*)S[i];
    __m256i acc=_mm256_madd_epi16(_mm256_load_si256(srow+0),_mm256_load_si256(crow+0));
    for(int t=1;t<PAD/16;t++) acc=_mm256_add_epi32(acc,_mm256_madd_epi16(_mm256_load_si256(srow+t),_mm256_load_si256(crow+t)));
    __m128i lo=_mm256_castsi256_si128(acc), hi=_mm256_extracti128_si256(acc,1);
    __m128i s=_mm_add_epi32(lo,hi);
    s=_mm_add_epi32(s,_mm_shuffle_epi32(s,_MM_SHUFFLE(1,0,3,2)));
    s=_mm_add_epi32(s,_mm_shuffle_epi32(s,_MM_SHUFFLE(2,3,0,1)));
    int A=_mm_cvtsi128_si32(s);
    de[i]=4*(B[i]-(int)a[i]*A);
  }
}
/* single candidate delta E (scalar) */
static inline int dE_one(int i){
  const int16_t*row=S[i]; int ai=a[i]; int A=0;
  for(int k=1;k<N;k++) A+=row[k]*C16[k];
  return 4*(B[i]-ai*A);
}
static inline void apply_flip(int j,int d){
  int aj=a[j];
  int16_t *row=S[j];
  for(int k=1;k<N;k++){ int s=row[k]; C16[k]=(int16_t)(C16[k]-2*aj*s); }
  int d2=-2*aj;
  for(int k=1;k<N;k++){
    int i1=j+k; if(i1<N){ int16_t*r=S[i1]; int o=r[k]; int n=o+d2; r[k]=(int16_t)n; B[i1]+=n*n-o*o; }
    int i2=j-k; if(i2>=0){ int16_t*r=S[i2]; int o=r[k]; int n=o+d2; r[k]=(int16_t)n; B[i2]+=n*n-o*o; }
  }
  a[j]=(int8_t)(-aj);
  Ecur+=d;
}
static void descent(void){
  for(;;){
    eval_all();
    int bi=-1,bd=0;
    for(int i=0;i<N;i++) if(de[i]<bd){bd=de[i];bi=i;}
    if(bi<0) break;
    apply_flip(bi,bd); consider();
  }
}

int main(int argc,char**argv){
  int mode=argc>1?atoi(argv[1]):0;
  if(argc>2) rs=(uint64_t)strtoull(argv[2],0,10)*2654435761ULL+12345ULL;
  double tlim=argc>3?atof(argv[3]):5.0;
  int tenure=argc>4?atoi(argv[4]):N/2;
  int staglim=argc>5?atoi(argv[5]):10000;
  outpath=argc>6?argv[6]:"best.txt";
  bestE=INT_MAX;
  double t0=cpu_now();
  int8_t seq[N];
  if(argc>7){
    FILE*fp=fopen(argv[7],"r"); int n=0,ch;
    if(fp){ while((ch=fgetc(fp))!=EOF){ if(ch=='+'||ch=='-'){ if(n<N) seq[n++]=(int8_t)(ch=='+'?1:-1); } } fclose(fp); }
    if(n==N){ init_from(seq); bestE=Ecur; memcpy(bestseq,seq,N); save_best(outpath); }
  }
  long long totsteps=0;
  for(;;){
    if(cpu_now()-t0>tlim) break;
    if(mode==1 && bestE<INT_MAX) memcpy(seq,bestseq,N);
    else for(int i=0;i<N;i++) seq[i]=(int8_t)(rnd(2)?1:-1);
    init_from(seq);
    if(mode==1){ /* perturb best */
      int m=2+(int)rnd(4);
      for(int t=0;t<m;t++){ int j=(int)rnd(N); int d=dE_one(j); apply_flip(j,d); }
    }
    consider();
    int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
    long long step=0; int runbest=Ecur; long long stag=0;
    for(;;){
      if((step&63)==0 && cpu_now()-t0>tlim) goto done;
      eval_all();
      int bi=-1,bd=INT_MAX;
      for(int i=0;i<N;i++){
        int d=de[i];
        if(tabu[i]>step && Ecur+d>=runbest) continue;
        if(d<bd){bd=d;bi=i;}
      }
      if(bi<0) bi=(int)rnd(N);
      if(bd==INT_MAX) bd=de[bi];
      apply_flip(bi,bd);
      tabu[bi]=(int)(step+tenure+rnd((uint32_t)(tenure/2+1)));
      step++;
      if(Ecur<runbest){ runbest=Ecur; stag=0; consider(); } else if(++stag>staglim) break;
    }
    totsteps+=step;
  }
done:
  save_best(outpath);
  { int Ec=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=(int)a[i]*(int)a[i+k];Ec+=c*c;}
    if(Ec!=Ecur) printf("MISMATCH inc=%d true=%d\n",Ecur,Ec); }
  printf("mode=%d bestE=%d score=%lld steps=%lld rate=%.0f/s\n",mode,bestE,15842000000LL/bestE,totsteps,totsteps/(cpu_now()-t0));
  return 0;
}
