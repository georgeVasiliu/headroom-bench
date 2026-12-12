#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 178
#define NS (2*N-1)

static int a[N];
static int C[N];          /* C[k], k=1..N-1 ; C[0] unused (=N conceptually) */
static int Es[NS];        /* sum-index autocorrelation: Es[l]=sum_m a[m]a[l-m] */
static int R[N];
static int Q[N];
static int G[N];
static int delta[N];
static long E;
static long bestE=1L<<60;
static int bestA[N];
static uint64_t rs=88172645463325252ULL;
static const char *outfile="best_seq.txt";

static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int k){ return (int)(rnd()%(uint64_t)k); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void save_best(void){
  FILE*f=fopen(outfile,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static inline int CC(int k){ if(k<=0) return k==0?N:0; return k<N?C[k]:0; }
static inline int AA(int i){ return (i<0||i>=N)?0:a[i]; }

static void full_init(void){
  E=0;
  for(int k=1;k<N;k++){ long c=0; for(int i=0;i<N-k;i++) c+=(long)a[i]*a[i+k]; C[k]=(int)c; E+=c*c; }
  for(int l=0;l<NS;l++){ int s=0; for(int m=0;m<N;m++){ int t=l-m; if(t>=0&&t<N) s+=a[m]*a[t]; } Es[l]=s; }
  for(int j=0;j<N;j++){
    int mj = j < N-1-j ? j : N-1-j;
    int r=0; for(int k=1;k<=mj;k++) r += a[j-k]*a[j+k];
    R[j]=r; Q[j]=4*(N-1+2*r);
    int g=0; for(int k=1;k<N;k++) g += (AA(j-k)+AA(j+k))*C[k];
    G[j]=g;
  }
  for(int j=0;j<N;j++) delta[j]=Q[j]-4*a[j]*G[j];
}

/* flip position p, maintaining all structures */
static void do_flip(int p){
  int ap=a[p];
  /* 1. G update (old C, old Es, old a) */
  {
    /* j==p */
    G[p] += -2*ap*(Q[p]/4);
    for(int j=0;j<N;j++){
      if(j==p) continue;
      int k=j-p; if(k<0) k=-k;
      int t = -2*ap*(3*CC(k) + 2*( (j+p<NS)?Es[j+p]:0 ));
      t += 8*(AA(2*p-j)+a[j]);
      G[j] += t;
    }
  }
  /* 2. Es update */
  {
    for(int l=0;l<NS;l++){
      int idx=l-p;
      if(idx>=0 && idx<N) Es[l] += -4*ap*a[idx];
    }
    Es[2*p] += 4;
  }
  /* 3. C update */
  for(int k=1;k<N;k++){
    int s = AA(p-k)+AA(p+k);
    if(s) C[k] += -2*ap*s;
  }
  /* 4. R/Q update */
  {
    int j;
    for(j=(p+1)/2; j<p; j++){ R[j] += -2*ap*a[2*j-p]; Q[j]=4*(N-1+2*R[j]); }
    for(j=p+1; 2*j-p<=N-1; j++){ R[j] += -2*ap*a[2*j-p]; Q[j]=4*(N-1+2*R[j]); }
  }
  /* 5. flip */
  a[p]=-ap;
  /* 6. recompute delta */
  for(int j=0;j<N;j++) delta[j]=Q[j]-4*a[j]*G[j];
}

int main(int argc,char**argv){
  int mode = argc>1?atoi(argv[1]):0;
  rs = argc>2? (uint64_t)strtoull(argv[2],0,10)*2654435761ULL+12345 : 12345;
  double secs = argc>3?atof(argv[3]):10.0;
  int tmin = argc>4?atoi(argv[4]):8;
  int tmax = argc>5?atoi(argv[5]):20;
  long stall = argc>6?atol(argv[6]):20000;
  if(argc>7) outfile=argv[7];
  static int tabu[N];
  double t0=now();
  int restarts=0; long totalit=0;
  int haveBest=0;
  if(argc>8){
    FILE*f=fopen(argv[8],"r");
    if(f){ static char buf[100000]; size_t n=fread(buf,1,sizeof(buf)-1,f); fclose(f);
      int idx=0; for(size_t i=0;i<n&&idx<N;i++){ if(buf[i]=='+')bestA[idx++]=1; else if(buf[i]=='-')bestA[idx++]=-1; }
      if(idx==N){ memcpy(a,bestA,sizeof(a)); full_init(); bestE=E; haveBest=1;
        printf("loaded init E=%ld\n",E); fflush(stdout); }
    }
  }
  if(!haveBest) for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
  full_init();
  if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); haveBest=1; }

  while(now()-t0<secs){
    if(mode==0 && haveBest){
      memcpy(a,bestA,sizeof(a));
      int kick = 2 + rndint(8);
      for(int q=0;q<kick;q++){ int j=rndint(N); a[j]=-a[j]; }
      full_init();
    } else if(mode==1){
      for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
      full_init();
    }
    memset(tabu,0,sizeof(tabu));
    int lastImp=0; int it;
    for(it=1; it<5000000; it++){
      int bj=-1,bd=0,ties=0;
      for(int j=0;j<N;j++){
        int istab = tabu[j]>it;
        if(istab && E+delta[j]>=bestE) continue;
        if(bj<0||delta[j]<bd){bj=j;bd=delta[j];ties=1;}
        else if(delta[j]==bd){ties++; if(rndint(ties)==0) bj=j;}
      }
      if(bj<0) break;
      E += delta[bj];
      do_flip(bj);
      tabu[bj]=it+tmin+rndint(tmax-tmin+1);
      if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); save_best(); haveBest=1; lastImp=it;
        printf("E=%ld restart=%d iter=%d t=%.1f\n",bestE,restarts,it,now()-t0); fflush(stdout); }
      if(it-lastImp>stall) break;
    }
    totalit+=it; restarts++;
  }
  printf("DONE best E=%ld restarts=%d iters=%ld rate=%.0f\n",bestE,restarts,totalit,totalit/(now()-t0));
  return 0;
}
