#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 650
static int32_t A[N*N]; static int8_t x[N]; static int32_t g[N]; static int32_t diag[N];
static int64_t Ecur; static uint64_t rs;
static inline uint64_t nextr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void buildA(){ for(int d=1;d<=N;d++){ for(int i=d;i<=N;i+=d) for(int j=d;j<=N;j+=d){ int mx=i>j?i:j; A[(i-1)*N+(j-1)]+=(N/d-mx/d+1);} } for(int i=0;i<N;i++) diag[i]=A[i*N+i]; }
static void recompute(){ int64_t e=0; for(int i=0;i<N;i++) g[i]=0; for(int i=0;i<N;i++){ int8_t xi=x[i]; int32_t*ap=A+i*N; for(int j=0;j<N;j++) g[j]+=ap[j]*xi; } for(int i=0;i<N;i++) e+=(int64_t)x[i]*g[i]; Ecur=e; }
static inline int32_t delta(int i){ return -4*x[i]*g[i]+4*diag[i]; }
static inline void flip(int i){ int xi=x[i]; x[i]=-xi; int32_t*ap=A+i*N; for(int j=0;j<N;j++) g[j]-=2*xi*ap[j]; }
static int64_t energy_of(int8_t*xx){ int64_t e=0; for(int d=1;d<=N;d++){ int64_t t=0; for(int i=d;i<=N;i+=d){ t+=xx[i-1]; e+=t*t; } } return e; }
static void save(const char*f,int8_t*xx){ FILE*o=fopen(f,"w"); for(int i=0;i<N;i++) fputc(xx[i]>0?'+':'-',o); fputc('\n',o); fclose(o); }
static void load(const char*f){ FILE*o=fopen(f,"r"); if(!o)return; int i=0,c; while((c=fgetc(o))!=EOF&&i<N){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1; } fclose(o); }
int main(int argc,char**argv){
  // seed tlim initfile outfile [tenure] [stag]
  rs=strtoull(argv[1],0,10)*2654435761ULL+7777; if(!rs)rs=3;
  double tlim=atof(argv[2]); const char*initf=argv[3]; const char*outf=argv[4];
  int tenure = argc>5?atoi(argv[5]):12; int stag = argc>6?atoi(argv[6]):3000;
  clock_t t0=clock(); buildA();
  int8_t best[N]; int64_t bestE=INT64_MAX;
  if(strcmp(initf,"-")==0){ for(int i=0;i<N;i++) x[i]=(nextr()&1)?1:-1; } else load(initf);
  recompute(); bestE=Ecur; memcpy(best,x,N); save(outf,best);
  int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
  long step=0, lastimp=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
    // find best move
    int64_t bd=INT64_MAX; int bi=-1;
    for(int i=0;i<N;i++){ int32_t d=delta(i);
      if(tabu[i]>step && Ecur+d>=bestE) continue; // tabu & no aspiration
      if(d<bd){ bd=d; bi=i; } }
    if(bi<0){ // all tabu: pick random
      bi=nextr()%N; bd=delta(bi); }
    flip(bi); Ecur+=bd; tabu[bi]=step+tenure+ (int)(nextr()%tenure);
    step++;
    if(Ecur<bestE){ bestE=Ecur; memcpy(best,x,N); save(outf,best); lastimp=step; }
    if(step-lastimp>stag){ // restart from best with kick
      memcpy(x,best,N); recompute();
      int k=2+(int)(nextr()%12); for(int t=0;t<k;t++) flip(nextr()%N);
      recompute(); lastimp=step; for(int i=0;i<N;i++) tabu[i]=0;
    }
  }
  printf("%ld %ld %ld\n",(long)bestE,(long)energy_of(best),step);
  return 0;
}
