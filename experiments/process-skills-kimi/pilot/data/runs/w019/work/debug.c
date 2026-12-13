#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <limits.h>

#define N 178
static int8_t a[N], besta[N];
static int c[N];
static long E, bestE=LONG_MAX;
static uint64_t rngstate=88172645463325252ULL;
static inline uint64_t rng(void){ uint64_t x=rngstate; x^=x<<13; x^=x>>7; x^=x<<17; return rngstate=x; }
static inline uint32_t rnd32(void){return (uint32_t)(rng()>>32);}
static double now(void){struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec;}

static long energy(void){
  long e=0;
  for(int k=1;k<N;k++){int s=0;for(int i=0;i<N-k;i++)s+=a[i]*a[i+k];c[k]=s;e+=(long)s*s;}
  return e;
}
static inline int delta(int p){
  int h=0, ap=a[p];
  for(int q=0;q<p;q++) h += a[q]*c[p-q];
  for(int q=p+1;q<N;q++) h += a[q]*c[q-p];
  return 4*(N-1-ap*h);
}
static inline void flip(int p){
  int ap=a[p];
  for(int q=0;q<p;q++) c[p-q]-=2*ap*a[q];
  for(int q=p+1;q<N;q++) c[q-p]-=2*ap*a[q];
  a[p]=-ap;
}
static void savebest(void){
  FILE *f=fopen("candidate.txt","w");
  for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f);fclose(f);
  FILE *g=fopen("best.txt","w");
  fprintf(g,"%ld\n",bestE);fclose(g);
}
static inline void checkbest(void){
  if(E<bestE){bestE=E;memcpy(besta,a,N);savebest();fprintf(stderr,"BEST %ld time %.2f\n",bestE,now());fflush(stderr);}
}
static void randomize(void){for(int i=0;i<N;i++)a[i]=(rng()&1)?1:-1;E=energy();}

int main(int argc,char **argv){
  double seconds=argc>1?atof(argv[1]):30.0;
  int runmoves=argc>2?atoi(argv[2]):1000000;
  double t0=argc>3?atof(argv[3]):100.0;
  double t1=argc>4?atof(argv[4]):0.2;
  if(argc>5)rngstate=strtoull(argv[5],0,10);
  double start=now(), end=start+seconds;
  uint32_t probs[2049];
  long total=0; int runs=0;
  randomize();checkbest();
  while(now()<end){
    randomize(); runs++;
    double ratio=log(t1/t0), temp=t0;
    for(int mv=0;mv<runmoves;mv++){
      if((mv%N)==0){
        temp=t0*exp(ratio*(double)mv/runmoves);
        for(int j=0;j<=2048;j++){
          double p=exp(-(4.0*j)/temp);
          probs[j]=(uint32_t)(p*4294967295.0);
        }
      }
      int p=rnd32()%N;
      int d=delta(p);
      if(d<=0 || (d<=8192 && rnd32()<probs[d>>2])){
        {int dd=delta(p); if(dd!=d)fprintf(stderr,"DELTA CHANGED\n"); long olde=E; int oldc[N]; memcpy(oldc,c,sizeof(c)); flip(p);E+=d; int newc[N];memcpy(newc,c,sizeof(c)); long direct=0;for(int kk=1;kk<N;kk++)direct+=(long)c[kk]*c[kk]-(long)oldc[kk]*oldc[kk]; long realE=energy(); if(realE!=E){fprintf(stderr,"direct %ld\n",direct);fprintf(stderr,"MISMATCH p %d d %d old %ld tracked %ld real %ld mv %d\n",p,d,olde,E,realE,mv);for(int kk=1;kk<N;kk++)if(newc[kk]!=c[kk])fprintf(stderr,"c%d %d %d\n",kk,newc[kk],c[kk]);exit(1);}}
        if(E<bestE)checkbest();
      }
      if((mv&65535)==0 && now()>end)break;
    }
    total+=runmoves;
    fprintf(stderr,"run %d E %ld best %ld elapsed %.1f\n",runs,E,bestE,now()-start);
  }
  fprintf(stderr,"DONE best %ld runs %d moves %ld\n",bestE,runs,total);
  return 0;
}
