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
static void consider(void){
  if(E<bestE){ bestE=E; memcpy(besta,av,sizeof av); savebest("/work/best_seq.txt"); }
}
int main(int argc,char**argv){
  tlim = argc>1?atof(argv[1]):10.0;
  int mode = argc>2?atoi(argv[2]):0;
  rstate = argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
  bestE=1L<<60; t0=clock();
  // self test
  for(int i=1;i<=N;i++) av[i]=(rnd()&1)?1:-1;
  fullcalc();
  for(int t=0;t<20;t++){ int i=1+rnd()%N; long g=gaini(i); long e0=E; doflip(i); fullcalc(); if(e0+g!=E){printf("BUG g=%ld actual=%ld\n",g,E-e0); return 1;} }
  printf("selftest ok E=%ld\n",E); fflush(stdout);
  int tabu[N+2]; int tenure=80;
  long iters=0;
  while(el()<tlim){
    for(int i=1;i<=N;i++) av[i]=(rnd()&1)?1:-1;
    fullcalc();
    memset(tabu,0,sizeof tabu);
    long localbest=E;
    int stag=0;
    for(long it=1;;it++){
      if((it&1023)==0 && el()>=tlim) break;
      int bi=-1; int bg=1<<30;
      for(int i=1;i<=N;i++){
        int g=gaini(i);
        int allowed = (tabu[i]<=it) || (E+g<bestE);
        if(allowed && (g<bg || (g==bg && (rnd()&1)))){ bg=g; bi=i; }
      }
      if(bi<0){ // all tabu: pick random
        bi=1+rnd()%N; bg=gaini(bi);
      }
      doflip(bi); E+=bg;
      tabu[bi]=it+tenure+(int)(rnd()%tenure);
      iters++;
      if(E<bestE){ consider(); localbest=bestE; stag=0; printf("E=%ld F=%.4f t=%.1f it=%ld\n",bestE,(double)N*N/(2.0*bestE),el(),iters); fflush(stdout);}
      else { stag++; if(stag>20000) break; }
    }
  }
  printf("done iters=%ld bestE=%ld F=%.4f\n",iters,bestE,(double)N*N/(2.0*bestE));
  return 0;
}
