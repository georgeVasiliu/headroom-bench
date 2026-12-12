#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>
#include <math.h>

#define N 178
static int8_t a[N];
static int8_t ap[3*N];
static int C[N];
static int dk[N];
static int8_t bestseq[N];
static int bestE;
static const char *outpath;
static int Ecur;

static uint64_t rs = 88172645463325252ULL;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline uint32_t rnd(uint32_t m){ return (uint32_t)(xr()%(uint64_t)m); }
static double rnd01(void){ return (double)(xr()>>11) * (1.0/9007199254740992.0); }

static inline int dE_i(int i,int ai){
  const int8_t*p = ap+N+i;
  int de=0;
  for(int k=1;k<N;k++){
    int s = (int)p[-k] + (int)p[k];
    int d = -2*ai*s;
    dk[k]=d;
    de += (C[k]*d<<1) + d*d;
  }
  return de;
}
static inline void apply(int i,int de){
  for(int k=1;k<N;k++) C[k]+=dk[k];
  a[i]=(int8_t)(-a[i]); ap[N+i]=a[i]; Ecur+=de;
}
static void save_best(const char*path){
  FILE*f=fopen(path,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(bestseq[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void init_from(const int8_t*seq){
  memcpy(a,seq,N); memset(ap,0,sizeof ap);
  for(int i=0;i<N;i++) ap[N+i]=a[i];
  Ecur=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=(int)a[i]*(int)a[i+k]; C[k]=c; Ecur+=c*c; }
}
static void consider(void){ if(Ecur<bestE){ bestE=Ecur; memcpy(bestseq,a,N); save_best(outpath);} }
static void descent(void){
  for(;;){
    int bi=-1,bd=0;
    for(int i=0;i<N;i++){ int de=dE_i(i,a[i]); if(de<bd){bd=de;bi=i;} }
    if(bi<0) break;
    int de=dE_i(bi,a[bi]); apply(bi,de); consider();
  }
}
static double cpu_now(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
  int mode = argc>1?atoi(argv[1]):0;
  if(argc>2) rs = (uint64_t)strtoull(argv[2],0,10)*2654435761ULL+12345ULL;
  double tlim = argc>3?atof(argv[3]):5.0;
  double p1 = argc>4?atof(argv[4]):4.0;
  outpath = argc>5?argv[5]:"best.txt";
  bestE = INT_MAX;
  double t0=cpu_now();
  int8_t seq[N];

  for(;;){
    if(cpu_now()-t0>tlim) break;
    for(int i=0;i<N;i++) seq[i]=(int8_t)(rnd(2)?1:-1);
    init_from(seq); consider();
    long long iters = (long long)(p1*N*N); if(iters<10000) iters=10000;

    if(mode==3){ /* tabu full neighbourhood */
      int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
      long long step=0; int runbest=Ecur; long long stag=0;
      long long tenureBase=(long long)p1; if(tenureBase<=0) tenureBase=N/4;
      long long staglim=3000+rnd(3000);
      for(;;){
        if((step&127)==0 && cpu_now()-t0>tlim) goto done;
        int bi=-1,bd=INT_MAX;
        for(int i=0;i<N;i++){
          int de=dE_i(i,a[i]);
          if(tabu[i]>step && !(Ecur+de<runbest)) continue;
          if(de<bd){bd=de;bi=i;}
        }
        if(bi<0) bi=(int)rnd(N);
        int de=dE_i(bi,a[bi]); apply(bi,de);
        tabu[bi]=(int)(step+tenureBase+rnd((uint32_t)(tenureBase/2+1)));
        step++;
        if(Ecur<runbest){ runbest=Ecur; stag=0; consider(); } else if(++stag>staglim) break;
      }
    } else if(mode==2){ /* threshold accepting, T: p1 -> 0 */
      int T0=(int)p1;
      for(long long it=0; it<iters; it++){
        if((it&1023)==0 && cpu_now()-t0>tlim) goto done;
        int T = T0 - (int)((long long)T0*it/iters); if(T<0) T=0;
        int i=(int)rnd(N); int ai=a[i]; int de=dE_i(i,ai);
        if(de<=T){ apply(i,de); consider(); }
      }
      descent(); consider();
    } else if(mode==1){ /* record-to-record travel, D = p1 */
      int D=(int)p1; int runbest=Ecur; long long stag=0;
      for(long long it=0; it<iters; it++){
        if((it&1023)==0 && cpu_now()-t0>tlim) goto done;
        int i=(int)rnd(N); int ai=a[i]; int de=dE_i(i,ai);
        if(Ecur+de<=runbest+D){ apply(i,de); if(Ecur<runbest){runbest=Ecur; stag=0; consider();} else if(++stag>30000) break; }
      }
      descent(); consider();
    } else { /* mode 0: SA geometric T: T0=p1 -> T1 */
      double T0=p1, T1=0.15;
      for(long long it=0; it<iters; it++){
        if((it&1023)==0 && cpu_now()-t0>tlim) goto done;
        double T = T0*pow(T1/T0,(double)it/(double)iters);
        int i=(int)rnd(N); int ai=a[i]; int de=dE_i(i,ai);
        if(de<=0 || rnd01()<exp(-(double)de/T)){ apply(i,de); consider(); }
      }
      descent(); consider();
    }
  }
done:
  save_best(outpath);
  printf("mode=%d bestE=%d score=%lld\n",mode,bestE,15842000000LL/bestE);
  return 0;
}
