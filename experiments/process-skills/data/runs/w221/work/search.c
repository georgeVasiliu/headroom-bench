#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define N 178
static signed char a[N];
static int C[N];
static long long E;
static long long bestE;
static signed char bestA[N];
static unsigned long long rs = 88172645463325252ULL;

static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rint_(int m){ return (int)(rnd()%(unsigned long long)m); }
static inline double rndd(void){ return (double)(rnd()>>11) * (1.0/9007199254740992.0); }

static void recompute(void){
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c += (int)a[i]*a[i+k]; C[k]=c; }
  E=0; for(int k=1;k<N;k++) E += (long long)C[k]*C[k];
}

static inline int min_(int x,int y){ return x<y?x:y; }

static inline long long delta_flip(int i){
  const int ai=a[i]; long long d=0;
  int lo = min_(i, N-1-i);
  for(int k=1;k<=lo;k++){ int t=-2*ai*((int)a[i+k]+(int)a[i-k]); d += 2LL*C[k]*t + (long long)t*t; }
  if(i <= N-1-i){ for(int k=lo+1;k<N-i;k++){ int t=-2*ai*a[i+k]; d += 2LL*C[k]*t + 4; } }
  else { for(int k=lo+1;k<=i;k++){ int t=-2*(int)a[i-k]*ai; d += 2LL*C[k]*t + 4; } }
  return d;
}

static inline void do_flip(int i){
  const int ai=a[i];
  int lo = min_(i, N-1-i);
  for(int k=1;k<=lo;k++) C[k] += -2*ai*((int)a[i+k]+(int)a[i-k]);
  if(i <= N-1-i){ for(int k=lo+1;k<N-i;k++) C[k] += -2*ai*a[i+k]; }
  else { for(int k=lo+1;k<=i;k++) C[k] += -2*(int)a[i-k]*ai; }
  a[i]=-ai;
}

static void rand_init(void){ for(int i=0;i<N;i++) a[i] = (rnd()&1)?1:-1; recompute(); }

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec + 1e-9*ts.tv_nsec; }

static void note_best(const char *fn){
  if(E < bestE){ bestE = E; memcpy(bestA,a,N); 
    FILE *f=fopen(fn,"w"); if(f){ for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f); fputc('\n',f); fclose(f);} }
}

/* ---------- local search: random first-improvement descent ---------- */
static int maxfails = 400;
static void descent(void){
  int fails=0;
  while(fails<maxfails){
    int i = rint_(N);
    long long d = delta_flip(i);
    if(d<0){ do_flip(i); E+=d; fails=0; }
    else fails++;
  }
}

/* ---------- mode 1: random-walk descent (accept d<=0), restart on stall ---------- */
static void mode1(double tl, const char*fn){
  long long stall=0; long long iters=0;
  rand_init(); note_best(fn);
  while(now()<tl){
    for(int t=0;t<20000;t++){
      int i=rint_(N); long long d=delta_flip(i); iters++;
      if(d<=0){ do_flip(i); E+=d; if(E<bestE){ note_best(fn); stall=0; } else stall++; }
      else stall++;
      if(stall> (long long)N*40){ rand_init(); stall=0; }
    }
    note_best(fn);
  }
  fprintf(stderr,"mode1 iters=%lld bestE=%lld\n",iters,bestE);
}

/* ---------- mode 2: simulated annealing ---------- */
static void mode2(double tl, const char*fn){
  long long iters=0;
  rand_init(); note_best(fn);
  double T=2.0;
  while(now()<tl){
    T=2.0;
    while(T>0.15 && now()<tl){
      for(int t=0;t<2000;t++){
        int i=rint_(N); long long d=delta_flip(i); iters++;
        if(d<=0 || rndd()<exp(-(double)d/T)){ do_flip(i); E+=d; if(E<bestE) note_best(fn); }
      }
      T*=0.995;
    }
    note_best(fn);
    if(E>bestE+ (bestE/8)) rand_init(); else { memcpy(a,bestA,N); recompute(); }
  }
  fprintf(stderr,"mode2 iters=%lld bestE=%lld\n",iters,bestE);
}

/* ---------- mode 3: ILS: descent + random kick, accept if not worse ---------- */
static void mode3(double tl, const char*fn){
  long long iters=0;
  rand_init(); descent(); note_best(fn);
  signed char cur[N]; memcpy(cur,a,N); long long curE=E;
  while(now()<tl){
    for(int t=0;t<200;t++){
      int k = 2 + rint_(5); /* 2..6 */
      int pos[8];
      for(int j=0;j<k;j++){
        int i=rint_(N); int dup=0;
        for(int q=0;q<j;q++) if(pos[q]==i) dup=1;
        if(dup){ j--; continue; }
        pos[j]=i; do_flip(i);
      }
      recompute(); iters++;
      descent();
      if(E<=curE){ memcpy(cur,a,N); curE=E; if(E<bestE) note_best(fn); }
      else { memcpy(a,cur,N); recompute(); }
    }
    note_best(fn);
  }
  fprintf(stderr,"mode3 iters=%lld bestE=%lld\n",iters,bestE);
}


/* ---------- descent: random first-improvement, strict ---------- */
static void descent_fast(int maxf){
  int fails=0;
  while(fails<maxf){
    int i=rint_(N); long long d=delta_flip(i);
    if(d<0){ do_flip(i); E+=d; fails=0; } else fails++;
  }
}

/* ---------- mode 4: tabu random walk (accept d<=0, tabu tenure) ---------- */
static void mode4(double tl, const char*fn){
  int tenure = 12;
  static int tabu[N];
  for(int i=0;i<N;i++) tabu[i]=-1;
  rand_init(); note_best(fn);
  long long it=0, lastbest=-1, stall=0;
  while(now()<tl){
    for(int t=0;t<20000;t++){
      it++;
      int i=rint_(N);
      if(tabu[i]>it){ stall++; continue; }
      long long d=delta_flip(i);
      if(d<=0){ do_flip(i); E+=d; tabu[i]=it+tenure+(int)(rnd()%5);
        if(E<bestE){ note_best(fn); stall=0; } else stall++; }
      else stall++;
      if(stall> (long long)N*30){ rand_init(); stall=0; }
    }
    note_best(fn);
  }
  fprintf(stderr,"mode4 iters=%lld bestE=%lld\n",it,bestE);
}

/* ---------- mode 5: ILS with fast restore ---------- */
static int maxf=8;
static void mode5(double tl, const char*fn){
  signed char ca[N]; int cC[N]; long long cE;
  long long iters=0, noimp=0;
  rand_init(); descent_fast(maxf*N); note_best(fn);
  memcpy(ca,a,N); memcpy(cC,C,sizeof C); cE=E;
  while(now()<tl){
    for(int t=0;t<400;t++){
      int k=2+rint_(7);
      int pos[16],np=0;
      for(int j=0;j<k;j++){ int i=rint_(N); int dup=0; for(int q=0;q<np;q++) if(pos[q]==i) dup=1; if(dup) continue; pos[np++]=i; long long d=delta_flip(i); do_flip(i); E+=d; }
      descent_fast(maxf*N); iters++;
      if(E<=cE){ memcpy(ca,a,N); memcpy(cC,C,sizeof C); cE=E; if(E<bestE){ note_best(fn); noimp=0; } else noimp++; }
      else { memcpy(a,ca,N); memcpy(C,cC,sizeof C); E=cE; noimp++; }
      if(noimp>2000){ rand_init(); descent_fast(maxf*N); memcpy(ca,a,N); memcpy(cC,C,sizeof C); cE=E; if(E<bestE) note_best(fn); noimp=0; }
    }
    note_best(fn);
  }
  fprintf(stderr,"mode5 iters=%lld bestE=%lld\n",iters,bestE);
}

/* ---------- mode 6: ILS with threshold acceptance ---------- */
static void mode6(double tl, const char*fn){
  signed char ca[N]; int cC[N]; long long cE;
  long long iters=0, noimp=0;
  rand_init(); descent_fast(maxf*N); note_best(fn);
  memcpy(ca,a,N); memcpy(cC,C,sizeof C); cE=E;
  double thr=0.01;
  while(now()<tl){
    for(int t=0;t<400;t++){
      int k=2+rint_(7);
      int pos[16],np=0;
      for(int j=0;j<k;j++){ int i=rint_(N); int dup=0; for(int q=0;q<np;q++) if(pos[q]==i) dup=1; if(dup) continue; pos[np++]=i; long long d=delta_flip(i); do_flip(i); E+=d; }
      descent_fast(maxf*N); iters++;
      if(E<=cE + (long long)(thr*(double)cE)){ memcpy(ca,a,N); memcpy(cC,C,sizeof C); cE=E; if(E<bestE){ note_best(fn); noimp=0; } else noimp++; }
      else { memcpy(a,ca,N); memcpy(C,cC,sizeof C); E=cE; noimp++; }
      if(noimp>3000){ rand_init(); descent_fast(maxf*N); memcpy(ca,a,N); memcpy(cC,C,sizeof C); cE=E; if(E<bestE) note_best(fn); noimp=0; }
    }
    note_best(fn);
  }
  fprintf(stderr,"mode6 iters=%lld bestE=%lld\n",iters,bestE);
}


/* ---------- self-avoiding plateau walk ---------- */
#define HTBITS 19
#define HTSIZE (1u<<HTBITS)
static unsigned long long hkey[HTSIZE];
static unsigned int hgen[HTSIZE];
static unsigned int gen_=0;
static unsigned long long zpos[N];
static unsigned long long curhash;

static inline int ht_try(unsigned long long h){
  unsigned int idx = (unsigned int)(h>>20) & (HTSIZE-1);
  for(int p=0;p<8;p++){
    unsigned int j=(idx+p)&(HTSIZE-1);
    if(hgen[j]!=gen_){ hgen[j]=gen_; hkey[j]=h; return 1; }
    if(hkey[j]==h) return 0;
  }
  return 0;
}
static unsigned long long compute_hash(void){
  unsigned long long h=0; for(int i=0;i<N;i++) if(a[i]>0) h^=zpos[i]; return h;
}
static void perturb_from_best(int k){
  memcpy(a,bestA,N); recompute();
  int pos[32],np=0;
  for(int j=0;j<k;j++){ int i=rint_(N); int dup=0; for(int q=0;q<np;q++) if(pos[q]==i) dup=1; if(dup) continue; pos[np++]=i; do_flip(i); }
  recompute();
}
static void mode7(double tl, const char*fn, int stallmax, int kmax){
  for(int i=0;i<N;i++) zpos[i] = rnd() | 1ULL;
  long long it=0, steps=0;
  rand_init(); note_best(fn); gen_++; curhash=compute_hash(); ht_try(curhash);
  int fails=0;
  while(now()<tl){
    it++;
    int i=rint_(N);
    long long d=delta_flip(i);
    if(d<=0){
      unsigned long long nh = curhash ^ zpos[i];
      if(ht_try(nh)){ do_flip(i); E+=d; curhash=nh; fails=0;
        if(E<bestE){ note_best(fn); steps=0; }
        else { steps++; }
      } else { fails++; }
    } else fails++;
    if(fails>stallmax || steps> 200000){
      int k = 1+rint_(kmax);
      perturb_from_best(k); curhash=compute_hash(); ht_try(curhash); fails=0; steps=0;
    }
  }
  fprintf(stderr,"mode7 iters=%lld bestE=%lld\n",it,bestE);
}
static void mode8(double tl, const char*fn, int stallmax, int kmax){
  long long it=0, steps=0;
  rand_init(); note_best(fn);
  int fails=0;
  while(now()<tl){
    it++;
    int i=rint_(N);
    long long d=delta_flip(i);
    if(d<=0){ do_flip(i); E+=d; fails=0; if(E<bestE){ note_best(fn); steps=0; } else steps++; }
    else fails++;
    if(fails>stallmax || steps> 200000){
      int k = 1+rint_(kmax);
      perturb_from_best(k); fails=0; steps=0;
    }
  }
  fprintf(stderr,"mode8 iters=%lld bestE=%lld\n",it,bestE);
}


/* ---------- mode 9: noisy descent (constant-T SA) with perturb-from-best ---------- */
static void mode9(double tl, const char*fn, double T, int stallmax, int kmax){
  long long it=0, steps=0; int fails=0;
  rand_init(); note_best(fn);
  while(now()<tl){
    it++;
    int i=rint_(N);
    long long d=delta_flip(i);
    int acc = (d<=0);
    if(!acc && T>0) acc = (rndd() < exp(-(double)d/T));
    if(acc){ do_flip(i); E+=d; fails=0; if(E<bestE){ note_best(fn); steps=0;} else steps++; }
    else fails++;
    if(fails>stallmax || steps>100000){
      int k=1+rint_(kmax); perturb_from_best(k); fails=0; steps=0;
    }
  }
  fprintf(stderr,"mode9 iters=%lld bestE=%lld\n",it,bestE);
}

/* ---------- mode 10: memetic ---------- */
#define P 16
static signed char pop[P][N]; static long long popE[P];
static void descend_into(signed char *x){ memcpy(a,x,N); recompute(); descent_fast(maxf*N); }
static void mode10(double tl, const char*fn){
  long long iters=0;
  for(int p=0;p<P;p++){ rand_init(); descent_fast(maxf*N); memcpy(pop[p],a,N); popE[p]=E; if(E<bestE) note_best(fn); }
  while(now()<tl){
    for(int t=0;t<400;t++){
      int p1=rint_(P), p2=rint_(P); if(popE[p1]>popE[p2]) p1=p2;
      int p3=rint_(P), p4=rint_(P); if(popE[p3]>popE[p4]) p3=p4;
      signed char child[N];
      for(int i=0;i<N;i++) child[i] = (rnd()&1)?pop[p1][i]:pop[p3][i];
      descend_into(child); iters++;
      if(E<bestE) note_best(fn);
      int worst=0; for(int p=1;p<P;p++) if(popE[p]>popE[worst]) worst=p;
      if(E<popE[worst]){ memcpy(pop[worst],a,N); popE[worst]=E; }
      else if((rnd()%1000)==0){ rand_init(); descent_fast(maxf*N); if(E<bestE) note_best(fn);
        int w=0; for(int p=1;p<P;p++) if(popE[p]>popE[w]) w=p; memcpy(pop[w],a,N); popE[w]=E; }
    }
    note_best(fn);
  }
  fprintf(stderr,"mode10 iters=%lld bestE=%lld\n",iters,bestE);
}


/* ---------- mode 11: plateau walk + perturb-from-best with occasional random restart ---------- */
static void mode11(double tl, const char*fn, int S, int kmax){
  long long it=0, steps=0; int fails=0;
  rand_init(); note_best(fn);
  while(now()<tl){
    it++;
    int i=rint_(N); long long d=delta_flip(i);
    if(d<=0){ do_flip(i); E+=d; fails=0; if(E<bestE){ note_best(fn); steps=0; } else steps++; }
    else fails++;
    if(fails>S || steps>100000){
      if((rnd()%100) < 85){ int k=1+rint_(kmax); perturb_from_best(k); }
      else rand_init();
      fails=0; steps=0;
    }
  }
  fprintf(stderr,"mode11 iters=%lld bestE=%lld\n",it,bestE);
}


/* ---------- mode 12: tabu search over full neighbourhood ---------- */
static void mode12(double tl, const char*fn, int tenure, int maxnoimp){
  static int tabu[N];
  long long it=0, noimp=0, bestrun=1LL<<60;
  for(int i=0;i<N;i++) tabu[i]=0;
  rand_init(); note_best(fn); bestrun=E;
  while(now()<tl){
    long long bd = 1LL<<60; int bi=-1;
    for(int i=0;i<N;i++){
      long long d = delta_flip(i);
      if(tabu[i]>it && !(E+d<bestrun)) continue;
      if(d<bd){ bd=d; bi=i; }
    }
    if(bi<0){ bi=rint_(N); bd=delta_flip(bi); }
    do_flip(bi); E+=bd; tabu[bi]=it+tenure+(int)(rnd()%4); it++;
    if(E<bestE){ note_best(fn); noimp=0; }
    else noimp++;
    if(E<bestrun) bestrun=E;
    if(noimp>maxnoimp){
      perturb_from_best(4);
      for(int i=0;i<N;i++) tabu[i]=0;
      bestrun=E; noimp=0;
    }
  }
  fprintf(stderr,"mode12 iters=%lld bestE=%lld\n",it,bestE);
}

int main(int argc,char**argv){
  int mode = argc>1?atoi(argv[1]):1;
  double secs = argc>2?atof(argv[2]):5.0;
  if(argc>3) rs = (unsigned long long)strtoull(argv[3],0,10)*2654435761ULL+12345ULL;
  char fn[256]; snprintf(fn,sizeof fn,"best_m%d_%s.txt",mode, argc>3?argv[3]:"0");
  bestE = 1LL<<60;
  double t0=now(), tl=t0+secs;
  switch(mode){
    case 1: mode1(tl,fn); break;
    case 2: mode2(tl,fn); break;
    case 3: mode3(tl,fn); break;
    case 4: mode4(tl,fn); break;
    case 5: mode5(tl,fn); break;
    case 6: mode6(tl,fn); break;
    case 7: mode7(tl,fn, argc>4?atoi(argv[4]):800, argc>5?atoi(argv[5]):6); break;
    case 8: mode8(tl,fn, argc>4?atoi(argv[4]):800, argc>5?atoi(argv[5]):6); break;
    case 9: mode9(tl,fn, argc>4?atof(argv[4]):4.0, argc>5?atoi(argv[5]):2000, argc>6?atoi(argv[6]):6); break;
    case 10: mode10(tl,fn); break;
    case 11: mode11(tl,fn, argc>4?atoi(argv[4]):800, argc>5?atoi(argv[5]):6); break;
    case 12: mode12(tl,fn, argc>4?atoi(argv[4]):10, argc>5?atoi(argv[5]):3000); break;
  }
  printf("mode %d secs %.1f bestE %lld score %lld\n", mode, now()-t0, bestE, 15842000000LL/bestE);
  return 0;
}
