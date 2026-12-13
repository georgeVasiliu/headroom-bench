#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define NN (3*N)
static int ap[NN];
static int rp[NN];
static int C[N];
static long long E;
static int best[N];
static long long bestE;
static const char *outp;

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned)n); }

static void setbit(int i,int v){ ap[N+i]=v; rp[N-i]=v; }
static void compute_all(void){
  int i,k; long long e=0;
  for(k=1;k<N;k++){
    int c=0;
    for(i=0;i+k<N;i++) c += ap[N+i]*ap[N+i+k];
    C[k]=c; e += (long long)c*c;
  }
  E=e;
}
static inline int eval_dE(int i){
  const int *p = ap + N + i, *q = rp + N - i;
  int s = -2*p[0]; int acc=0; int k;
  for(k=1;k<N;k++){ int d = s*(p[k]+q[k]); acc += d*(2*C[k]+d); }
  return acc;
}
static inline void apply_flip(int i){
  int *p = ap + N + i, *q = rp + N - i;
  int s = -2*p[0]; int k; int acc=0;
  for(k=1;k<N;k++){ int d = s*(p[k]+q[k]); acc += d*(2*C[k]+d); C[k]+=d; }
  p[0]=-p[0]; q[0]=-q[0]; E += acc;
}
static void savebest(void){
  FILE*f=fopen(outp,"w"); int i;
  for(i=0;i<N;i++) fputc(best[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static int loadseq(const char*path,int*a){
  FILE*f=fopen(path,"r"); if(!f) return 0;
  int c,i=0;
  while((c=fgetc(f))!=EOF && i<N){ if(c=='+') a[i++]=1; else if(c=='-') a[i++]=-1; }
  fclose(f); return i==N;
}
static long long descend(void){
  for(;;){
    int bi=-1,bd=0,i;
    for(i=0;i<N;i++){ int d=eval_dE(i); if(d<bd){ bd=d; bi=i; } }
    if(bi<0) return E;
    apply_flip(bi);
  }
}
static int tabu[N];
static void upd(int i,long long step,int tmin,int tmax){ tabu[i]=(int)(step+tmin+rndn(tmax-tmin+1)); }

int main(int argc,char**argv){
  long long seed = argc>1?atoll(argv[1]):1;
  int tmin = argc>2?atoi(argv[2]):8;
  int tmax = argc>3?atoi(argv[3]):18;
  long long maxsteps = argc>4?atoll(argv[4]):1000000;
  int stall = argc>5?atoi(argv[5]):20000;
  int pert = argc>6?atoi(argv[6]):8;
  outp = argc>7?argv[7]:"tabu_best.txt";
  double tlimit = argc>8?atof(argv[8]):1e18;
  const char *sf = argc>9?argv[9]:"";
  clock_t t0=clock();
  rs = (unsigned long long)seed*6364136223846793005ULL + 1442695040888963407ULL;
  { int i; for(i=0;i<50;i++) rnd(); }
  int startseq[N]; int haveStart = (strlen(sf)>0) ? loadseq(sf,startseq) : 0;
  bestE = (1LL<<62);
  if(haveStart){
    memset(ap,0,sizeof(ap)); memset(rp,0,sizeof(rp));
    int i; for(i=0;i<N;i++) setbit(i,startseq[i]);
    compute_all(); bestE=E; memcpy(best,ap+N,N*sizeof(int)); savebest();
    fprintf(stderr,"START E=%lld F=%.4f\n",E,(double)N*N/(2.0*E));
  }
  int restart=0;
  while(1){
    if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) break;
    memset(ap,0,sizeof(ap)); memset(rp,0,sizeof(rp));
    if(restart==0 && haveStart){ int i; for(i=0;i<N;i++) setbit(i,startseq[i]); }
    else if(bestE<(1LL<<62)){ int i; for(i=0;i<N;i++) setbit(i,best[i]);
      int q; for(q=0;q<pert;q++){ int j=rndn(N); setbit(j,-ap[N+j]); } }
    else { int i; for(i=0;i<N;i++) setbit(i,(rnd()&1)?1:-1); }
    restart++;
    compute_all();
    { int i; for(i=0;i<N;i++) tabu[i]=0; }
    long long step=0,lastImp=0,localBest=E;
    while(step<maxsteps){
      int bi=-1,bd=0,i;
      for(i=0;i<N;i++){
        int d=eval_dE(i);
        if(tabu[i]>step && E+d>=bestE) continue;
        if(bi<0 || d<bd){ bd=d; bi=i; }
      }
      if(bi<0) break;
      apply_flip(bi); upd(bi,step,tmin,tmax); step++;
      if(E<localBest){ localBest=E; lastImp=step; }
      if(E<bestE){ bestE=E; memcpy(best,ap+N,N*sizeof(int)); savebest();
        fprintf(stderr,"E=%lld F=%.4f step=%lld r=%d\n",E,(double)N*N/(2.0*E),step,restart); }
      if(step-lastImp > stall) break;
      if((step&0x3FF)==0 && ((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) break;
    }
  }
  fprintf(stderr,"BEST E=%lld F=%.4f\n",bestE,(double)N*N/(2.0*bestE));
  savebest();
  return 0;
}
