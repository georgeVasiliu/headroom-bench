#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

#define N 178
static int16_t a16[N], ar[N], c16[N];
static signed char a8[N], bestA[N];
static long long bestE=(1LL<<60);
static uint32_t rs=12345u;
static inline uint32_t rnd(void){ rs^=rs<<13; rs^=rs>>17; rs^=rs<<5; return rs; }
static void sync_rev(void){ for(int i=0;i<N;i++){ a16[i]=a8[i]; ar[N-1-i]=a8[i]; } }
static void compute_c(void){ for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=a8[i]*a8[i+k]; c16[k]=(int16_t)s; } }
static long long energy_of(const signed char*x){ long long E=0; for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=x[i]*x[i+k];E+=(long long)s*s;} return E; }
static void save_best(void){ FILE*f=fopen("/work/solution.tmp","w"); if(!f)return; for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f); fputc('\n',f); fclose(f); rename("/work/solution.tmp","/work/solution.txt"); }
static inline int delta_flip(int i){
  int lo = i<N-1-i?i:N-1-i, hi = i<N-1-i?N-1-i:i;
  const int16_t *p1=a16+i+1, *p2=ar+(N-1-i)+1, *cc=c16+1;
  int S1=0,U=0;
  for(int k=0;k<lo;k++){ int s=p1[k]+p2[k]; S1+=cc[k]*s; U+=p1[k]*p2[k]; }
  if(i<N-1-i){ for(int k=lo;k<hi;k++) S1+=cc[k]*p1[k]; } else { for(int k=lo;k<hi;k++) S1+=cc[k]*p2[k]; }
  return -4*(int)a16[i]*S1 + 4*((N-1)+2*U);
}
static inline void apply_flip(int i){
  int lo = i<N-1-i?i:N-1-i, hi = i<N-1-i?N-1-i:i; int ai=a8[i];
  const int16_t *p1=a16+i+1, *p2=ar+(N-1-i)+1;
  if(i<N-1-i){ for(int k=0;k<lo;k++) c16[k+1]+=-2*ai*(p1[k]+p2[k]); for(int k=lo;k<hi;k++) c16[k+1]+=-2*ai*p1[k]; }
  else { for(int k=0;k<lo;k++) c16[k+1]+=-2*ai*(p1[k]+p2[k]); for(int k=lo;k<hi;k++) c16[k+1]+=-2*ai*p2[k]; }
  a8[i]=-ai; a16[i]=-ai; ar[N-1-i]=-ai;
}
static double cpu_now(void){ return (double)clock()/CLOCKS_PER_SEC; }

/* prob table for delta in [-OFF, OFF] */
#define OFF 600
static double ptab[2*OFF+1];

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):5.0;
  double T = argc>2?atof(argv[2]):4.0;
  double Tmin = argc>3?atof(argv[3]):0.5;
  double cool = argc>4?atof(argv[4]):0.99999;
  int reheats = argc>5?atoi(argv[5]):1;
  if(argc>6) rs=(uint32_t)atol(argv[6]);
  if(!rs) rs=1;
  for(int i=0;i<N;i++) a8[i]=(rnd()&1)?1:-1;
  a8[0]=1; sync_rev(); compute_c();
  long long E=energy_of(a8); bestE=E; memcpy(bestA,a8,N); save_best();
  double t0=cpu_now(); long long iters=0, moves=0;
  double curT=T;
  for(int i=0;i<=2*OFF;i++) ptab[i]=0;
  int rebuild=1;
  while(cpu_now()-t0 < tlimit){
    if(rebuild){
      for(int d=0; d<=2*OFF; d++) ptab[d] = exp(-(double)d/curT);
      rebuild=0;
    }
    int i = rnd()%N;
    int d = delta_flip(i);
    int acc;
    if(d<=0) acc=1;
    else if(d>2*OFF) acc=0;
    else acc = ((rnd()>>8)*(1.0/16777216.0)) < ptab[d];
    if(acc){
      apply_flip(i); E+=d; iters++;
      if(E<bestE){ bestE=E; memcpy(bestA,a8,N); save_best();
        fprintf(stderr,"t=%.1f E=%lld iters=%lld T=%.2f\n",cpu_now()-t0,bestE,iters,curT); }
    }
    moves++;
    if((moves&4095)==0){ curT*=cool; if(curT<Tmin){ curT=T; } rebuild=1; }
  }
  fprintf(stderr,"FINAL bestE=%lld acc=%lld moves=%lld\n",bestE,iters,moves);
  return 0;
}
