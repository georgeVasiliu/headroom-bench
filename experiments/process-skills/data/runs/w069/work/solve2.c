#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define N 178
#define PAD 8
static int pbuf[3*N + 2*PAD];
static int *p = pbuf + N + PAD;
static int C[N];
static int bestseq[N];
static long long Ebest = (1LL<<60);
static uint64_t rs;
static const char *outfile;

static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec + 1e-9*t.tv_nsec; }

static inline int deltaE(int j){
  int aj = p[j]; int d = 0;
  for(int k=1;k<N;k++){ int v = aj*(p[j+k]+p[j-k]); d += 4*v*v - 4*C[k]*v; }
  return d;
}
static inline void applyFlip(int j){
  int aj = p[j];
  for(int k=1;k<N;k++){ int v = aj*(p[j+k]+p[j-k]); C[k] -= 2*v; }
  p[j] = -aj;
}
static long long computeE(void){
  long long e=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c += p[i]*p[i+k]; C[k]=c; e += (long long)c*c; }
  return e;
}
static void saveBest(void){
  FILE *f=fopen(outfile,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(bestseq[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void recordBest(long long e){
  if(e < Ebest){ Ebest=e; for(int i=0;i<N;i++) bestseq[i]=p[i]; saveBest();
    fprintf(stderr,"  new E=%lld score=%lld\n", e, 15842000000LL/e); }
}
static long long polish(long long cur){
  for(;;){ int bj=-1,bd=0;
    for(int j=0;j<N;j++){ int d=deltaE(j); if(d<bd){bd=d;bj=j;} }
    if(bj<0) return cur; applyFlip(bj); cur+=bd; }
}
static void randomInit(void){
  memset(pbuf,0,sizeof(pbuf));
  for(int i=0;i<N;i++) p[i]=(xr()&1)?1:-1;
}

int main(int argc,char**argv){
  int mode = argc>1? atoi(argv[1]) : 0;
  rs = argc>2? strtoull(argv[2],0,10) : 12345;
  if(!rs) rs=12345;
  double T = argc>3? atof(argv[3]) : 10.0;
  int L = argc>4? atoi(argv[4]) : 1000;
  outfile = argc>5? argv[5] : "best.txt";
  double t0=now(), tstop=t0+T, tnext=t0+1.0;
  randomInit();
  long long cur = computeE();
  recordBest(cur);
  long long iters=0;
  int *hist = malloc(sizeof(int)*L);
  for(int i=0;i<L;i++) hist[i]=(int)cur;
  int idx=0;

  if(mode==0){ /* LAHC */
    while(now()<tstop){
      for(int rep=0;rep<4096;rep++,iters++){
        int j=(int)(xr()%N);
        int d=deltaE(j); long long ne=cur+d;
        if(ne<=hist[idx] || ne<=cur){ applyFlip(j); cur=ne; if(cur<Ebest) recordBest(cur); }
        if(cur<hist[idx]) hist[idx]=(int)cur;
        if(++idx==L) idx=0;
      }
      double t=now();
      if(t>=tnext){ fprintf(stderr,"t=%.0f E=%lld iters=%lld\n", t-t0, Ebest, iters); tnext+=1.0; }
    }
  } else if(mode==1){ /* SA with cooling cycles + restarts from best */
    double T0 = argc>6? atof(argv[6]) : 100.0;
    double Tf = argc>7? atof(argv[7]) : 1.0;
    long long per = (long long)(argc>8? atof(argv[8]) : 1e6);
    int ncyc=0;
    while(now()<tstop){
      /* init */
      if(ncyc>0 && Ebest < (1LL<<50)){
        memset(pbuf,0,sizeof(pbuf));
        for(int i=0;i<N;i++) p[i]=bestseq[i];
        int flips = 2 + (int)(xr()%8);
        for(int t=0;t<flips;t++){ int j=(int)(xr()%N); p[j]=-p[j]; }
        cur = computeE();
      } else { randomInit(); cur = computeE(); }
      ncyc++;
      double temp=T0;
      unsigned thr[4096];
      while(temp>Tf && now()<tstop){
        for(int q=0;q<4096;q++) thr[q]=(unsigned)(1048576.0*exp(-(double)q/temp));
        for(long long c=0;c<per;c++){
          int j=(int)(xr()%N);
          int d=deltaE(j);
          if(d<=0 || (int)(xr()&0xFFFFF) < thr[d>4095?4095:d]){
            applyFlip(j); cur+=d; iters++;
            if(cur<Ebest) recordBest(cur);
          }
        }
        temp*=0.95;
      }
      long long e2=polish(cur);
      if(e2<Ebest) recordBest(e2);
      fprintf(stderr,"cycle %d done, Ebest=%lld\n", ncyc, Ebest);
    }
  } else if(mode==2){ /* tabu search, best improvement over full neighbourhood */
    int ttmin = argc>6? atoi(argv[6]) : 5;
    int ttmax = argc>7? atoi(argv[7]) : 15;
    long long stag_limit = argc>8? (long long)atof(argv[8]) : 200000;
    int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
    long long step=0, lastimp=0;
    while(now()<tstop){
      int bj=-1, bd=1<<30;
      for(int j=0;j<N;j++){
        int d=deltaE(j);
        if(tabu[j]>step && !(cur+d<Ebest)) continue;
        if(d<bd){ bd=d; bj=j; }
      }
      if(bj<0) bj=(int)(xr()%N), bd=deltaE(bj);
      applyFlip(bj); cur+=bd; step++; iters++;
      tabu[bj]= (int)(step + ttmin + (int)(xr()%(unsigned)(ttmax-ttmin+1)));
      if(cur<Ebest){ recordBest(cur); lastimp=step; }
      if(step-lastimp>stag_limit){
        if(Ebest<(1LL<<50)){
          memset(pbuf,0,sizeof(pbuf));
          for(int i=0;i<N;i++) p[i]=bestseq[i];
          int flips=3+(int)(xr()%10);
          for(int t=0;t<flips;t++){int j=(int)(xr()%N);p[j]=-p[j];}
        } else randomInit();
        cur=computeE(); for(int i=0;i<N;i++) tabu[i]=0; lastimp=step;
      }
      if((step&0xFFFF)==0 && now()>=tstop) break;
    }
    long long e2=polish(cur); if(e2<Ebest) recordBest(e2);
    fprintf(stderr,"tabu steps=%lld Ebest=%lld\n", step, Ebest);
  }
  fprintf(stderr,"FINAL mode=%d L=%d E=%lld score=%lld iters=%lld\n", mode, L, Ebest, 15842000000LL/Ebest, iters);
  return 0;
}
