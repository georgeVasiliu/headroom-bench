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
static inline void deltas(long long *d, const int16_t*Cp){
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
static int16_t Cpt[256];
static long long d0[N], d2[N];
static void single_descent(void){
  while(1){
    deltas(d0,Cp);
    long long bd=0;int bp=-1;
    for(int p=0;p<N;p++) if(d0[p]<bd){bd=d0[p];bp=p;}
    if(bp<0)break;
    doflip(bp); E+=bd;
  }
}
static long long pair_scan(int*bi,int*bj){
  deltas(d0,Cp);
  long long best=0; *bi=-1;*bj=-1;
  for(int i=0;i<N;i++){
    int ap=a[i];
    Cpt[0]=0;
    for(int k=1;k<N;k++){
      int t=0;
      if(i+k<N)t+=ap*a[i+k];
      if(i-k>=0)t+=a[i-k]*ap;
      Cpt[k]=(int16_t)(Cp[k]-2*t);
    }
    for(int k=N;k<256;k++)Cpt[k]=0;
    av[i]=-av[i]; avr[N-1-i]=-avr[N-1-i];
    deltas(d2,Cpt);
    av[i]=-av[i]; avr[N-1-i]=-avr[N-1-i];
    for(int j=0;j<N;j++){
      if(j==i)continue;
      long long c=d0[i]+d2[j];
      if(c<best){best=c;*bi=i;*bj=j;}
    }
  }
  return best;
}
static void pair_descent(void){
  while(1){
    single_descent();
    int i,j; long long bd=pair_scan(&i,&j);
    if(bd>=0)break;
    doflip(i); doflip(j); E+=bd;
  }
}
static long long tabuarr[N];
static void tabu_phase(long long steps,int tenure0,int tvar){
  long long d[N];
  memset(tabuarr,0,sizeof tabuarr);
  for(long long s=1;s<=steps;s++){
    deltas(d,Cp);
    long long bd=(1LL<<60);int bp=-1;
    for(int p=0;p<N;p++){
      if(tabuarr[p]>s && !(E+d[p]<bestE)) continue;
      if(d[p]<bd){bd=d[p];bp=p;}
    }
    if(bp<0)break;
    doflip(bp); E+=bd;
    tabuarr[bp]=s+tenure0+(int)(rnd()%(unsigned)(tvar+1));
    if(E<bestE){bestE=(int)E;memcpy(best,a,sizeof a);save("/work/w/o_q.txt");}
  }
}
int main(int argc,char**argv){
  double tl=atof(argv[1]);
  rs^=(unsigned long long)atoll(argv[2])*0x9E3779B97F4A7C15ULL;
  const char*out="/work/w/o_q.txt";
  FILE*fi=fopen(argv[3],"r");int c,k=0;
  while((c=fgetc(fi))!=EOF){if(c=='+'||c=='-'){a[k++]=(c=='+')?1:-1;if(k==N)break;}}
  fclose(fi);
  recompute(); bestE=(int)E; memcpy(best,a,sizeof a); save(out);
  clock_t t0=clock();
  long long runs=0;
  int savebest[N];
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    if((rnd()&1)==0){
      for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;
    } else {
      memcpy(a,best,sizeof a);
      int np=10+(int)(rnd()%50);
      for(int q=0;q<np;q++){int idx=(int)(rnd()%N);a[idx]=-a[idx];}
    }
    recompute();
    pair_descent();
    runs++;
    if((int)E<bestE){bestE=(int)E;memcpy(best,a,sizeof a);save(out);
      fprintf(stderr,"run=%lld E=%d MF=%.4f t=%.1f\n",runs,bestE,(double)N*N/(2.0*bestE),(double)(clock()-t0)/CLOCKS_PER_SEC);}
  }
  fprintf(stderr,"RESULT runs=%lld best=%d MF=%.4f time=%.1f\n",runs,bestE,(double)N*N/(2.0*bestE),(double)(clock()-t0)/CLOCKS_PER_SEC);
  save(out);
  return 0;
}
