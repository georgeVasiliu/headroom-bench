#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#define N 650
static int x[N+1];
static uint64_t rs;
static inline double rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0);}
static int64_t energy(void){ int64_t e=0; for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(int64_t)t*t;}} return e;}
/* model 0: 1D beatty; 1: two-beatty; 2: three-beatty; 3: beatty+quadratic */
static int np;
static void gen(const double*p){
  for(int i=1;i<=N;i++){
    double s=0;
    if(np==1) s = floor(i*p[0]+p[1]);
    else if(np==2) s = floor(i*p[0]+p[2])+floor(i*p[1]+p[3]);
    else if(np==3) s = floor(i*p[0]+p[3])+floor(i*p[1]+p[4])+floor(i*p[2]+p[5]);
    x[i] = ((long long)s % 2 == 0) ? 1 : -1;
    if(((long long)s&1LL)) x[i]=-1;
  }
}
static int64_t E_of(const double*p){ gen(p); return energy();}
int main(int argc,char**argv){
  int mode=atoi(argv[1]); int npar = (mode==1)?2:(mode==2)?4:(mode==3)?6:0;
  np = (mode==1)?1:(mode==2)?2:3;
  long tries = atol(argv[2]);
  rs = argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
  double best[8], cur[8]; int64_t bestE=INT64_MAX, curE;
  for(long t=0;t<tries;t++){
    for(int k=0;k<npar;k++){ if(k<npar/2) cur[k]=rnd()*2.0; else cur[k]=rnd(); }
    curE=E_of(cur);
    /* local refine: random perturbation, accept improvements */
    double step=0.02;
    for(int it=0; it<3000 && curE>2500; it++){
      double q[8]; for(int k=0;k<npar;k++) q[k]=cur[k]+ (rnd()*2-1)*step;
      int64_t qE=E_of(q);
      if(qE<curE){ curE=qE; for(int k=0;k<npar;k++) cur[k]=q[k]; }
      if(it%300==299) step*=0.7;
    }
    if(curE<bestE){ bestE=curE; for(int k=0;k<npar;k++) best[k]=cur[k];
      printf("E=%lld params:",(long long)bestE); for(int k=0;k<npar;k++) printf(" %.6f",best[k]); printf("\n"); fflush(stdout);
      gen(best); FILE*f=fopen(argv[4],"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
    }
  }
  fprintf(stderr,"best %lld\n",(long long)bestE);
  return 0;
}
