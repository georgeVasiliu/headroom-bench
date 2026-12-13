#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <immintrin.h>
#include <stdint.h>
#define N 178
#define KPAD 192
static int a[N], C[N];
static long long E;
static int16_t av[512], avr[512], Cp[256];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static void rebuild(void){
  for(int i=0;i<N;i++){av[i]=a[i];avr[N-1-i]=a[i];}
  for(int i=N;i<512;i++){av[i]=0;avr[i]=0;}
  Cp[0]=0;for(int k=1;k<N;k++)Cp[k]=C[k];for(int k=N;k<256;k++)Cp[k]=0;
}
static void recompute(void){
  E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}
  rebuild();
}
static inline int hsum256(__m256i v){
  __m128i lo=_mm256_castsi256_si128(v), hi=_mm256_extracti128_si256(v,1);
  __m128i s=_mm_add_epi32(lo,hi);
  s=_mm_hadd_epi32(s,s); s=_mm_hadd_epi32(s,s);
  return _mm_cvtsi128_si32(s);
}
// compute deltas for all p; returns via d[]
static void deltas(long long *d){
  int F[N], G[N];
  for(int p=0;p<N;p++){
    __m256i acc=_mm256_setzero_si256();
    const int16_t*ap=av+p;
    for(int k=0;k<KPAD;k+=16){
      __m256i x=_mm256_loadu_si256((const __m256i*)(Cp+k));
      __m256i y=_mm256_loadu_si256((const __m256i*)(ap+k));
      acc=_mm256_add_epi32(acc,_mm256_madd_epi16(x,y));
    }
    F[p]=hsum256(acc);
  }
  for(int q=0;q<N;q++){
    __m256i acc=_mm256_setzero_si256();
    const int16_t*ap=avr+q;
    for(int k=0;k<KPAD;k+=16){
      __m256i x=_mm256_loadu_si256((const __m256i*)(Cp+k));
      __m256i y=_mm256_loadu_si256((const __m256i*)(ap+k));
      acc=_mm256_add_epi32(acc,_mm256_madd_epi16(x,y));
    }
    G[N-1-q]=hsum256(acc);
  }
  for(int p=0;p<N;p++){
    int K = p< N-1-p ? p : N-1-p;
    // g = sum_{k=1..K} a[p+k]*a[p-k]
    int g=0;
    if(K>0){
      __m256i acc=_mm256_setzero_si256();
      const int16_t*x=av+p+1, *y=avr+(N-p);
      int k=0;
      for(;k+16<=K;k+=16){
        acc=_mm256_add_epi32(acc,_mm256_madd_epi16(_mm256_loadu_si256((const __m256i*)(x+k)),_mm256_loadu_si256((const __m256i*)(y+k))));
      }
      g=hsum256(acc);
      for(;k<K;k++) g+= (int)x[k]*(int)y[k];
    }
    int M=(K+g)/2; // matches
    long long S=(long long)a[p]*(F[p]+G[p]);
    d[p]=-4*S+16*(long long)M+4*(long long)(N-1-2*K);
  }
}
static inline void doflip(int p){
  int ap=a[p];
  for(int k=1;k<N;k++){int t=0;
    if(p+k<N)t+=ap*a[p+k];
    if(p-k>=0)t+=a[p-k]*ap;
    C[k]-=2*t; Cp[k]=(int16_t)C[k];}
  a[p]=-ap; av[p]=a[p]; avr[N-1-p]=a[p];
}
int bestE; int best[N];
static void save(const char*path){FILE*f=fopen(path,"w");for(int i=0;i<N;i++)fputc(best[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
  if(argc>1 && strcmp(argv[1],"check")==0){
    for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;
    recompute();
    long long d[N]; deltas(d);
    for(int p=0;p<N;p++){
      long long E0=E; int old[N]; memcpy(old,a,sizeof a);
      doflip(p); long long E1=E+0;
      // recompute E directly
      long long Enew=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];Enew+=(long long)c*c;}
      long long pred=E0+d[p];
      if(pred!=Enew){printf("MISMATCH p=%d pred=%lld act=%lld d=%lld\n",p,pred,Enew,d[p]);}
      memcpy(a,old,sizeof a); rebuild();
    }
    printf("check done E=%lld\n",E);
    return 0;
  }
  double tl=atof(argv[1]); rs^=(unsigned long long)atoll(argv[2])*0x9E3779B97F4A7C15ULL;
  int tenure0=atoi(argv[3]);
  clock_t t0=clock();
  bestE=1<<30;
  long long step=0; static long long tabu[N];
  long long d[N];
  long long runs=0;
  for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;
  recompute(); memcpy(best,a,sizeof a); bestE=(int)E; save("/work/w/best3.txt");
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    // restart from random
    for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;
    recompute(); runs++;
    if(E<bestE){bestE=(int)E;memcpy(best,a,sizeof a);save("/work/w/best3.txt");}
    memset(tabu,0,sizeof tabu);
    int maxs=300000;
    for(int s=1;s<=maxs;s++){
      step++;
      deltas(d);
      long long bd=(1LL<<60);int bp=-1;
      for(int p=0;p<N;p++){
        if(tabu[p]>step && !(E+d[p]<bestE)) continue;
        if(d[p]<bd){bd=d[p];bp=p;}
      }
      if(bp<0)break;
      doflip(bp); E+=bd;
      tabu[bp]=step+tenure0+(int)(rnd()% (unsigned)(N/4+1));
      if(E<bestE){bestE=(int)E;memcpy(best,a,sizeof a);save("/work/w/best3.txt");
        fprintf(stderr,"E=%d MF=%.4f t=%.1f step=%lld runs=%lld\n",bestE,(double)N*N/(2.0*bestE),(double)(clock()-t0)/CLOCKS_PER_SEC,step,runs);}
    }
  }
  fprintf(stderr,"final E=%d steps=%lld\n",bestE,step);
  return 0;
}
