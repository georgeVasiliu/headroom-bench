#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
#define PAD (2*N+2)
static signed char aa[PAD];
static int C[N];
static int d[N];
static int a_best[N];
static int bestE=1<<30;
static int curE;
static int tabu[N];
static long long steps=0;

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned)n); }

static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

static void recompute(void){
  curE=0; signed char*b=aa+N;
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=b[i]*b[i+k]; C[k]=s; curE+=s*s; }
}
static void scan(void){
  signed char*base=aa+N;
  for(int i=0;i<N;i++){
    signed char*b=base+i; int t=0;
    for(int k=1;k<N;k++){ int r=b[-k]+b[k]; t+=r*(r-C[k]); }
    d[i]=4*t;
  }
}
static inline void flipraw(int i){
  signed char*b=aa+N+i; int ai=b[0];
  for(int k=1;k<N;k++){ C[k]-=2*ai*(b[-k]+b[k]); }
  b[0]=-ai;
}
static inline void doflip(int i){ curE+=d[i]; flipraw(i); }

static void savebest(void){ for(int i=0;i<N;i++) a_best[i]=aa[N+i]; }
static void writefile(const char*path){
  FILE*f=fopen(path,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(a_best[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void randinit(void){
  memset(aa,0,PAD);
  for(int i=0;i<N;i++) aa[N+i]=(rnd()&1)?1:-1;
  recompute();
}

int main(int argc,char**argv){
  int mode = argc>1?atoi(argv[1]):1;
  double tlim = argc>2?atof(argv[2]):5.0;
  rs = argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
  const char*out = argc>4?argv[4]:"/work/best.txt";
  if(!rs) rs=12345;
  double t0=now();
  long long iters=0;
  if(mode==1){ /* ILS */
    int q = argc>5?atoi(argv[5]):4;
    randinit();
    while(now()-t0<tlim){
      /* descend */
      for(;;){
        scan();
        int bi=0,bv=d[0];
        for(int i=1;i<N;i++) if(d[i]<bv){bv=d[i];bi=i;}
        if(bv>=0) break;
        doflip(bi);
      }
      if(curE<bestE){ bestE=curE; savebest(); writefile(out); }
      iters++;
      /* perturb from current */
      for(int j=0;j<q;j++) flipraw(rndint(N));
      curE=0; for(int k=1;k<N;k++) curE+=C[k]*C[k];
      if((iters&1023)==0 && (rnd()%8==0)) randinit();
    }
  } else if(mode==2){ /* tabu search */
    int ten = argc>5?atoi(argv[5]):8;
    randinit();
    memset(tabu,0,sizeof tabu);
    long long step=0;
    long long stale=0;
    while(now()-t0<tlim){
      scan();
      int bi=-1,bv=0;
      for(int i=0;i<N;i++){
        int val=curE+d[i];
        int isT = tabu[i]>step;
        if(isT && val>=bestE) continue;
        if(bi<0 || d[i]<bv){ bv=d[i]; bi=i; }
      }
      if(bi<0) { randinit(); continue; }
      doflip(bi);
      tabu[bi]=step+ten+(int)(rnd()%3);
      step++;
      if(curE<bestE){ bestE=curE; savebest(); writefile(out); stale=0; }
      else if(++stale>200000){ randinit(); memset(tabu,0,sizeof tabu); stale=0; }
      iters++;
    }
  }
  fprintf(stderr,"mode=%d iters=%lld bestE=%d time=%.2f\n",mode,iters,bestE,now()-t0);
  writefile(out);
  printf("%d\n",bestE);
  return 0;
}
