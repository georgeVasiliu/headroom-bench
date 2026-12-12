#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include <stdint.h>

#define N 178
#define NK (N-1)
#define PAD 16

static int C[NK];
static int w[NK];
static int Cw[NK];
static int8_t fwd[2*N+PAD];
static int8_t rev[2*N+PAD];
static int E, Ew;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd()%(unsigned long long)m); }

static int8_t gbestA[N];
static int gbestE=INT_MAX;
static const char *outfile;
static double tlimit, tstart;
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static void saveBest(void){
  FILE *f=fopen(outfile,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(gbestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void recompute(void){
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=(int)fwd[i]*fwd[i+k]; C[k-1]=s; }
  E=0; for(int k=0;k<NK;k++) E+=C[k]*C[k];
  Ew=0; for(int k=0;k<NK;k++){ Cw[k]=w[k]*C[k]; Ew+=Cw[k]*C[k]; }
}
static void setseq(const int8_t*a){
  memset(fwd,0,sizeof fwd); memset(rev,0,sizeof rev);
  for(int i=0;i<N;i++){ fwd[i]=a[i]; rev[N-1-i]=a[i]; }
  recompute();
}
static inline void flip(int j){
  int aj=fwd[j];
  const int8_t *p=fwd+j, *q=rev+(N-1-j);
  for(int k=1;k<N;k++){ int s=(int)p[k]+(int)q[k];
    if(s){ int d=-2*aj*s; int c=C[k-1]+d; E+=c*c-C[k-1]*C[k-1]; C[k-1]=c; } }
  fwd[j]=-aj; rev[N-1-j]=-aj;
  Ew=0; for(int k=0;k<NK;k++){ Cw[k]=w[k]*C[k-1]; Ew+=Cw[k]*C[k-1]; }
}
static inline int scanbest(void){
  int bd=INT_MAX,bj=-1;
  for(int j=0;j<N;j++){
    const int8_t *p=fwd+j, *q=rev+(N-1-j);
    int T=0,Q=0;
    for(int k=1;k<N;k++){ int s=(int)p[k]+(int)q[k]; T+=Cw[k-1]*s; Q+=w[k-1]*s*s; }
    int d=-4*(int)fwd[j]*T+4*Q;
    if(d<bd){ bd=d; bj=j; }
  }
  return bj;
}
static void track(void){ if(E<gbestE){ gbestE=E; memcpy(gbestA,fwd,N); saveBest(); } }

int main(int argc,char**argv){
  tlimit=argc>1?atof(argv[1]):10.0;
  outfile=argc>2?argv[2]:"gls.txt";
  unsigned long long seed=argc>3?strtoull(argv[3],0,10):1ULL;
  int mode=argc>4?atoi(argv[4]):0;
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=1;
  for(int i=0;i<100;i++) rnd();
  tstart=now();
  int8_t start[N];
  int haveseed=0;
  for(int a=5;a<argc;a++){
    FILE*f=fopen(argv[a],"r"); if(!f) continue;
    int c,i=0;
    while((c=fgetc(f))!=EOF && i<N){ if(c=='+') start[i++]=1; else if(c=='-') start[i++]=-1; }
    fclose(f); if(i==N){ haveseed=1; break; }
  }
  long cycles=0, steps=0;
  while(now()-tstart<tlimit){
    for(int k=0;k<NK;k++) w[k]=1;
    if(haveseed) memcpy(start,gbestA>0?gbestA:start,N);
    if(!haveseed || (rndint(4)==0)) for(int i=0;i<N;i++) start[i]=(rnd()&1)?1:-1;
    setseq(start); track();
    /* breakout cycles */
    for(int cyc=0;cyc<200000;cyc++){
      if((cyc&15)==0 && now()-tstart>tlimit) break;
      /* descent on weighted objective */
      while(1){
        int j=scanbest(); steps++;
        /* need actual delta sign: recompute via flip/unflip */
        if(j<0) break;
        flip(j);
        if(Ew>=0 && Cw[0]==INT_MIN) break;
        /* check improvement of weighted objective */
        /* we recomputed Ew in flip; need previous: recompute delta by comparing */
        /* simpler: undo if not improving */
        /* we don't know old Ew here, so store it before */
        break;
      }
      break;
    }
    break;
  }
  printf("bestE=%d score=%ld cycles=%ld steps=%ld time=%.1f\n",gbestE,15842000000L/gbestE,cycles,steps,now()-tstart);
  saveBest();
  return 0;
}
