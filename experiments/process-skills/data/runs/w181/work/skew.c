#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>
#include <immintrin.h>

#define N 178
#define PAD 192
#define NF 90

static int8_t a[N];
static int16_t C16[PAD] __attribute__((aligned(64)));
static int16_t S[N][PAD] __attribute__((aligned(64)));
static int B[N];
static int de[N];
static int Dval[NF];
static int8_t bestseq[N];
static int bestE, Ecur;
static const char *outpath;
static int8_t f[NF];
static int8_t bestf[NF];

static uint64_t rs = 88172645463325252ULL;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline uint32_t rnd(uint32_t m){ return (uint32_t)(xr()%(uint64_t)m); }
static double cpu_now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static void save_best(const char*path){
  FILE*fp=fopen(path,"w"); if(!fp) return;
  for(int i=0;i<N;i++) fputc(bestseq[i]>0?'+':'-',fp);
  fputc('\n',fp); fclose(fp);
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
static inline int hsum256(__m256i acc){
  __m128i lo=_mm256_castsi256_si128(acc), hi=_mm256_extracti128_si256(acc,1);
  __m128i s=_mm_add_epi32(lo,hi);
  s=_mm_add_epi32(s,_mm_shuffle_epi32(s,_MM_SHUFFLE(1,0,3,2)));
  s=_mm_add_epi32(s,_mm_shuffle_epi32(s,_MM_SHUFFLE(2,3,0,1)));
  return _mm_cvtsi128_si32(s);
}
static inline void eval_all(void){
  const __m256i *crow=(const __m256i*)C16;
  for(int i=0;i<N;i++){
    const __m256i *srow=(const __m256i*)S[i];
    __m256i acc=_mm256_madd_epi16(_mm256_load_si256(srow+0),_mm256_load_si256(crow+0));
    for(int t=1;t<PAD/16;t++) acc=_mm256_add_epi32(acc,_mm256_madd_epi16(_mm256_load_si256(srow+t),_mm256_load_si256(crow+t)));
    int A=hsum256(acc);
    de[i]=4*(B[i]-(int)a[i]*A);
  }
}
static inline void compute_D(void){
  for(int t=1;t<=88;t++){
    const __m256i *sp=(const __m256i*)S[t]; const __m256i *sq=(const __m256i*)S[N-t];
    __m256i acc=_mm256_madd_epi16(_mm256_load_si256(sp+0),_mm256_load_si256(sq+0));
    for(int i=1;i<PAD/16;i++) acc=_mm256_add_epi32(acc,_mm256_madd_epi16(_mm256_load_si256(sp+i),_mm256_load_si256(sq+i)));
    Dval[t]=hsum256(acc);
  }
}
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
static void build_from_f(void){
  int8_t seq[N];
  for(int p=0;p<NF;p++) seq[p]=f[p];
  for(int p=NF;p<N;p++) seq[p]=(int8_t)((((179-p)&1)?-1:1)*f[178-p]);
  init_from(seq);
}
static inline int dE_pair(int t){
  if(t==0||t==89) return de[t];
  int p=t,q=N-t,k0=q-p;
  int ap=a[p],aq=a[q],e=4*ap*aq;
  int up=-2*ap*(int)S[p][k0], vq=-2*aq*(int)S[q][k0];
  int c=C16[k0];
  return de[p]+de[q]+8*ap*aq*Dval[t]+2*c*e+2*(up+vq)*e+e*e;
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
  if(argc>1) rs=(uint64_t)strtoull(argv[1],0,10)*2654435761ULL+12345ULL;
  double t1=argc>2?atof(argv[2]):5.0;
  double t2=argc>3?atof(argv[3]):0.0;
  int ten1=argc>4?atoi(argv[4]):5;
  int ten2=argc>5?atoi(argv[5]):5;
  int staglim1=argc>6?atoi(argv[6]):3000;
  outpath=argc>7?argv[7]:"skew.txt";
  int selftest=(argc>8);
  bestE=INT_MAX;
  double t0=cpu_now();

  if(selftest){
    for(int p=0;p<NF;p++) f[p]=(int8_t)(rnd(2)?1:-1);
    build_from_f();
    int bad=0;
    for(int t=0;t<NF;t++){
      int Ec0=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=(int)a[i]*(int)a[i+k];Ec0+=c*c;}
      eval_all(); compute_D();
      int dp=dE_pair(t);
      int q=(t>=1&&t<=88)?N-t:-1;
      apply_flip(t,de[t]);
      if(q>=0){ int d2=dE_one(q); apply_flip(q,d2); }
      int Ec1=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=(int)a[i]*(int)a[i+k];Ec1+=c*c;}
      if(dp!=Ec1-Ec0){ bad++; printf("t=%d pred=%d true=%d BAD\n",t,dp,Ec1-Ec0); }
      if(Ecur!=Ec1){ printf("t=%d inc mismatch %d vs %d\n",t,Ecur,Ec1); }
      /* undo */
      eval_all(); compute_D();
      int q2=(t>=1&&t<=88)?N-t:-1;
      apply_flip(t,de[t]);
      if(q2>=0){ int d2=dE_one(q2); apply_flip(q2,d2); }
      if(Ecur!=Ec0) printf("t=%d undo mismatch %d vs %d\n",t,Ecur,Ec0);
    }
    printf("selftest bad=%d\n",bad);
    return 0;
  }

  /* ---- phase 1: tabu over 90 free bits ---- */
  for(;;){
    if(cpu_now()-t0>t1) break;
    if(bestE<INT_MAX && rnd(4)!=0){
      for(int p=0;p<NF;p++) f[p]=bestf[p];
      int m=2+(int)rnd(4);
      for(int t=0;t<m;t++){ int j=(int)rnd(NF); f[j]=(int8_t)(-f[j]); }
      build_from_f(); consider();
    } else {
      for(int p=0;p<NF;p++) f[p]=(int8_t)(rnd(2)?1:-1);
      build_from_f(); consider();
    }
    int tabu[NF]; for(int i=0;i<NF;i++) tabu[i]=0;
    long long step=0; int runbest=Ecur; long long stag=0;
    for(;;){
      if((step&63)==0 && cpu_now()-t0>t1) goto phase2;
      eval_all(); compute_D();
      int bi=-1,bd=INT_MAX;
      for(int t=0;t<NF;t++){
        int d=dE_pair(t);
        if(tabu[t]>step && Ecur+d>=runbest) continue;
        if(d<bd){bd=d;bi=t;}
      }
      if(bi<0) bi=(int)rnd(NF);
      int q=(bi>=1&&bi<=88)?N-bi:-1;
      apply_flip(bi,de[bi]);
      if(q>=0){ int d2=dE_one(q); apply_flip(q,d2); }
      tabu[bi]=(int)(step+ten1+rnd((uint32_t)(ten1/2+1)));
      step++;
      if(Ecur<runbest){ runbest=Ecur; stag=0; }
      else if(++stag>staglim1) break;
      if(Ecur<bestE){ bestE=Ecur; memcpy(bestseq,a,N); memcpy(bestf,f,NF); save_best(outpath); }
    }
  }
phase2:
  if(t2>0){
    double tstart=cpu_now();
    for(;;){
      if(cpu_now()-tstart>t2) break;
      init_from(bestseq);
      int m=2+(int)rnd(4);
      for(int t=0;t<m;t++){ int j=(int)rnd(N); int d=dE_one(j); apply_flip(j,d); }
      consider();
      int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
      long long step=0; int runbest=Ecur; long long stag=0;
      int staglim=2000+(int)rnd(2000);
      for(;;){
        if((step&63)==0 && cpu_now()-tstart>t2) goto done;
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
        tabu[bi]=(int)(step+ten2+rnd((uint32_t)(ten2/2+1)));
        step++;
        if(Ecur<runbest){ runbest=Ecur; stag=0; consider(); } else if(++stag>staglim) break;
      }
    }
  }
done:
  save_best(outpath);
  printf("bestE=%d score=%lld\n",bestE,15842000000LL/bestE);
  return 0;
}
