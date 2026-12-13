#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <immintrin.h>
#define N 178
#define PAD 640
#define LEN 192
static short A[PAD], AR[PAD], R[PAD];
static int av[N+1], rr[N+1];
static long E;
static unsigned long long rstate;
static inline unsigned rnd(void){ rstate^=rstate<<13; rstate^=rstate>>7; rstate^=rstate<<17; return (unsigned)(rstate>>32); }
static inline int dotL(const short*x,const short*y){
  __m256i acc=_mm256_setzero_si256();
  for(int j=0;j<LEN;j+=16){
    __m256i xv=_mm256_loadu_si256((const __m256i*)(x+j));
    __m256i yv=_mm256_loadu_si256((const __m256i*)(y+j));
    acc=_mm256_add_epi32(acc,_mm256_madd_epi16(xv,yv));
  }
  __m128i lo=_mm256_castsi256_si128(acc), hi=_mm256_extracti128_si256(acc,1);
  __m128i s=_mm_add_epi32(lo,hi);
  s=_mm_hadd_epi32(s,s); s=_mm_hadd_epi32(s,s);
  return _mm_cvtsi128_si32(s);
}
static inline int gaini(int i){
  int P=dotL(&R[1], &A[i+1]);
  int Q=dotL(&R[1], &AR[N+2-i]);
  int T=dotL(&A[i+1], &AR[N+2-i]);
  return 4*(N-1) + 8*T - 4*av[i]*(P+Q);
}
static void load(void){
  memset(A,0,sizeof A); memset(AR,0,sizeof AR); memset(R,0,sizeof R);
  for(int i=1;i<=N;i++){A[i]=(short)av[i]; AR[N+1-i]=(short)av[i];}
  for(int k=1;k<N;k++) R[k]=(short)rr[k];
}
static void fullcalc(void){
  for(int k=1;k<N;k++){int c=0; for(int i=1;i+k<=N;i++) c+=av[i]*av[i+k]; rr[k]=c;}
  long e=0; for(int k=1;k<N;k++) e+=(long)rr[k]*rr[k]; E=e;
  load();
}
static inline void doflip(int j){
  int aj=av[j];
  for(int k=1;k<N;k++){ int ak=A[j+k]+A[j-k]; rr[k]-=2*aj*ak; R[k]=(short)rr[k]; }
  av[j]=-aj; A[j]=(short)-aj; AR[N+1-j]=(short)-aj;
}
static long bestE; int besta[N+1];
static void savebest(const char* path){
  FILE*f=fopen(path,"w"); for(int i=1;i<=N;i++) fputc(besta[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  char p2[256]; snprintf(p2,sizeof p2,"%s.E",path); f=fopen(p2,"w"); fprintf(f,"%ld\n",bestE); fclose(f);
}
static double tlim; static clock_t t0;
static inline double el(void){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }
int main(int argc,char**argv){
  tlim = argc>1?atof(argv[1]):10.0;
  int tenure = argc>2?atoi(argv[2]):20;
  int stagth = argc>3?atoi(argv[3]):5000;
  int kick = argc>4?atoi(argv[4]):8;
  rstate = argc>5?strtoull(argv[5],0,10):88172645463325252ULL;
  bestE=1L<<60; t0=clock();
  int tabu[N+2];
  long iters=0;
  while(el()<tlim){
    for(int i=1;i<=N;i++) av[i]=(rnd()&1)?1:-1;
    fullcalc();
    memset(tabu,0,sizeof tabu);
    long stag=0;
    for(long it=1;;it++){
      if((it&255)==0 && el()>=tlim) break;
      int bi=-1; int bg=1<<30;
      for(int i=1;i<=N;i++){
        int g=gaini(i);
        int allowed = (tabu[i]<=it) || (E+g<bestE);
        if(allowed && (g<bg || (g==bg && (rnd()&1)))){ bg=g; bi=i; }
      }
      if(bi<0){ bi=1+rnd()%N; bg=gaini(bi); }
      doflip(bi); E+=bg;
      tabu[bi]=it+tenure+(int)(rnd()%tenure);
      iters++;
      if(E<bestE){ bestE=E; memcpy(besta,av,sizeof av); savebest("/work/best_seq.txt"); stag=0; }
      else { stag++; if(stag>stagth) break; }
    }
    // restart from best with kick
    if(bestE < (1L<<59)){
      memcpy(av,besta,sizeof av); fullcalc();
      int kk = 1 + (int)(rnd()%(unsigned)kick);
      for(int t=0;t<kk;t++){ int i=1+rnd()%N; int g=gaini(i); doflip(i); E+=g; }
    }
  }
  printf("ten=%d stag=%d kick=%d : bestE=%ld F=%.4f iters=%ld\n",tenure,stagth,kick,bestE,(double)N*N/(2.0*bestE),iters);
  return 0;
}
