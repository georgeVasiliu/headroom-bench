#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>

#define MAXL 202
#define MAXS 202
static int L, nsh;
static int8_t x[MAXL];
static int32_t C[MAXS], T[MAXL], Q[MAXL];
static int32_t tabu[MAXL];
static int shifts[MAXS];

static uint64_t rngstate;
static inline uint32_t rnd(void){
  rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17;
  return (uint32_t)(rngstate>>32);
}
static inline uint32_t rndn(uint32_t m){ return rnd()%m; }

static long long energy(void){
  long long e=0;
  for(int i=0;i<nsh;i++) e += (long long)C[i]*C[i];
  return e;
}
static void recompute_C(void){
  for(int i=0;i<nsh;i++){
    int k=shifts[i]; int32_t s=0;
    for(int p=0;p+k<L;p++) s += (int32_t)x[p]*x[p+k];
    C[i]=s;
  }
}
static void computeTQ(void){
  for(int p=0;p<L;p++){
    int32_t t=0,q=0;
    for(int i=0;i<nsh;i++){
      int k=shifts[i]; int s=0;
      if(p>=k) s+=x[p-k];
      if(p+k<L) s+=x[p+k];
      t += s*C[i]; q += s*s;
    }
    T[p]=t; Q[p]=q;
  }
}
static inline int32_t deltaE(int p){ return -4*(int32_t)x[p]*T[p] + 4*Q[p]; }
static void flip(int p){
  int xp=x[p];
  for(int i=0;i<nsh;i++){
    int k=shifts[i]; int s=0;
    if(p>=k) s+=x[p-k];
    if(p+k<L) s+=x[p+k];
    C[i] += -2*xp*s;
  }
  x[p]=-xp;
}

/* best tracking */
static long long bestE=LLONG_MAX;
static char bestx[MAXL];
static const char *outpath;
static void savebest(void){
  FILE *f=fopen(outpath,"w");
  if(!f) return;
  for(int i=0;i<L;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

int main(int argc,char**argv){
  /* usage: labs mode timelimit seed tenlo tenhi iters_per_restart outpath [initfile] */
  int mode = argc>1?atoi(argv[1]):0;
  double tlimit = argc>2?atof(argv[2]):10.0;
  uint64_t seed = argc>3?strtoull(argv[3],0,10):1;
  int tlo = argc>4?atoi(argv[4]):8;
  int thi = argc>5?atoi(argv[5]):16;
  long long ipr = argc>6?atoll(argv[6]):0;
  outpath = argc>7?argv[7]:"/work/best.txt";
  const char *initfile = argc>8?argv[8]:NULL;

  if(mode==0){ /* full n=178 */
    L=178; nsh=0;
    for(int k=1;k<L;k++) shifts[nsh++]=k;
  } else { /* skew half, L=89, even shifts 2..88 */
    L=89; nsh=0;
    for(int k=2;k<L;k+=2) shifts[nsh++]=k;
  }
  rngstate = seed*2654435761u + 88172645463325252ULL;
  if(!rngstate) rngstate=1;
  for(int i=0;i<10;i++) rnd();
  if(ipr<=0) ipr = 60LL*L;

  int haveInit=0; char initx[MAXL];
  if(initfile){
    FILE *f=fopen(initfile,"r");
    if(f){ int c,cnt=0; while((c=fgetc(f))!=EOF&&cnt<L){ if(c=='+')initx[cnt++]=1; else if(c=='-')initx[cnt++]=-1;} fclose(f); if(cnt==L)haveInit=1; }
  }
  { /* load incumbent from outpath as global best */
    FILE *f=fopen(outpath,"r");
    if(f){ int c,cnt=0; char tmp[MAXL]; while((c=fgetc(f))!=EOF&&cnt<L){ if(c=='+')tmp[cnt++]=1; else if(c=='-')tmp[cnt++]=-1;} fclose(f);
      if(cnt==L){ for(int i=0;i<L;i++){x[i]=tmp[i]; bestx[i]=tmp[i];} recompute_C(); bestE=energy(); }
    }
  }
  clock_t t0=clock();
  long long iters=0, restarts=0;
  while(1){
    if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) break;
    if(haveInit && restarts%2==0){
      for(int i=0;i<L;i++) x[i]=initx[i];
      int np = 1 + rndn(L/6);
      for(int t=0;t<np;t++){ int p=rndn(L); x[p]=-x[p]; }
    } else {
      for(int i=0;i<L;i++) x[i]=(rnd()&1)?1:-1;
    }
    recompute_C();
    long long E=energy();
    long long runbest=E;
    for(int i=0;i<L;i++) tabu[i]=0;
    for(long long it=1; it<=ipr; it++){
      computeTQ();
      int bp=-1; int32_t bd=INT_MAX;
      for(int p=0;p<L;p++){
        int32_t d=deltaE(p);
        if(tabu[p]>=it && !(E+d<runbest)) continue;
        if(d<bd){bd=d;bp=p;}
      }
      if(bp<0){ for(int p=0;p<L;p++){int32_t d=deltaE(p); if(d<bd){bd=d;bp=p;}} }
      flip(bp); E+=bd;
      tabu[bp]=(int32_t)(it+tlo+rndn(thi-tlo+1));
      if(E<runbest){
        runbest=E;
        if(E<bestE){ bestE=E; for(int i=0;i<L;i++) bestx[i]=x[i]; savebest(); }
      }
      iters++;
    }
    restarts++;
  }
  double el=((double)(clock()-t0))/CLOCKS_PER_SEC;
  fprintf(stderr,"mode=%d bestE=%lld iters=%lld restarts=%lld time=%.2f rate=%.0f/s\n",mode,bestE,iters,restarts,el,iters/el);
  for(int i=0;i<L;i++) putchar(bestx[i]>0?'+':'-');
  putchar('\n');
  return 0;
}
