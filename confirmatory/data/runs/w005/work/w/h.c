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
static inline void deltas(long long *d){
  int F[N], G[N];
  for(int p=0;p<N;p++){
    __m256i acc=_mm256_setzero_si256();
    const int16_t*ap=av+p;
    for(int k=0;k<KPAD;k+=16){
      acc=_mm256_add_epi32(acc,_mm256_madd_epi16(_mm256_loadu_si256((const __m256i*)(Cp+k)),_mm256_loadu_si256((const __m256i*)(ap+k))));
    }
    F[p]=hsum256(acc);
  }
  for(int q=0;q<N;q++){
    __m256i acc=_mm256_setzero_si256();
    const int16_t*ap=avr+q;
    for(int k=0;k<KPAD;k+=16){
      acc=_mm256_add_epi32(acc,_mm256_madd_epi16(_mm256_loadu_si256((const __m256i*)(Cp+k)),_mm256_loadu_si256((const __m256i*)(ap+k))));
    }
    G[N-1-q]=hsum256(acc);
  }
  for(int p=0;p<N;p++){
    int K = p< N-1-p ? p : N-1-p;
    int g=0;
    if(K>0){
      __m256i acc=_mm256_setzero_si256();
      const int16_t*x=av+p+1, *y=avr+(N-p);
      int k=0;
      for(;k+16<=K;k+=16) acc=_mm256_add_epi32(acc,_mm256_madd_epi16(_mm256_loadu_si256((const __m256i*)(x+k)),_mm256_loadu_si256((const __m256i*)(y+k))));
      g=hsum256(acc);
      for(;k<K;k++) g+= (int)x[k]*(int)y[k];
    }
    int M=(K+g)/2;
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
static long long tabu[N];
static long long d[N];
static void perturb(int p){ // flip p random positions then recompute
  for(int j=0;j<p;j++){int q=(int)(rnd()%N); a[q]=-a[q];}
  recompute();
}
int main(int argc,char**argv){
  // h steps seed tenure tvar L P initfile outfile
  long long maxs=atoll(argv[1]); rs^=(unsigned long long)atoll(argv[2])*0x9E3779B97F4A7C15ULL;
  int tenure0=atoi(argv[3]), tvar=atoi(argv[4]); long long L=atoll(argv[5]); int P=atoi(argv[6]);
  const char*out=argv[8];
  if(strcmp(argv[7],"-")!=0){
    FILE*fi=fopen(argv[7],"r"); int c,i=0;
    while((c=fgetc(fi))!=EOF){ if(c=='+'||c=='-'){ a[i++]=(c=='+')?1:-1; if(i==N)break;} }
    fclose(fi); if(i!=N){fprintf(stderr,"bad init\n");return 1;}
  } else for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;
  recompute(); bestE=(int)E; memcpy(best,a,sizeof a); save(out);
  clock_t t0=clock();
  long long step=0;
  while(step<maxs){
    // tabu phase
    long long end=step+L; if(end>maxs)end=maxs;
    memset(tabu,0,sizeof tabu);
    while(step<end){
      step++;
      deltas(d);
      long long bd=(1LL<<60);int bp=-1;
      for(int p=0;p<N;p++){
        if(tabu[p]>step && !(E+d[p]<bestE)) continue;
        if(d[p]<bd){bd=d[p];bp=p;}
      }
      if(bp<0)break;
      doflip(bp); E+=bd;
      tabu[bp]=step+tenure0+(int)(rnd()%(unsigned)(tvar+1));
      if(E<bestE){bestE=(int)E;memcpy(best,a,sizeof a);save(out);}
    }
    // perturbation from best
    memcpy(a,best,sizeof a); recompute();
    perturb(2+(int)(rnd()%(P)));
    if(E<bestE){bestE=(int)E;memcpy(best,a,sizeof a);save(out);}
  }
  fprintf(stderr,"RESULT steps=%lld best=%d MF=%.4f time=%.1f\n",step,bestE,(double)N*N/(2.0*bestE),(double)(clock()-t0)/CLOCKS_PER_SEC);
  save(out);
  return 0;
}
