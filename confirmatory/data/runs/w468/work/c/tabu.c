#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

static int N,M;
static int a[512],C[512];
static long long E;
static int dtmp[512];
static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(uint64_t)n); }
static long long compute_E(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void recompute_C(void){ for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;} E=compute_E(); }
static inline long long calc_delta(int j){
  int aj=a[j]; long long dE=0;
  for(int k=1;k<N;k++){
    int s=0;
    if(j-k>=0) s+=a[j-k];
    if(j+k<N) s+=a[j+k];
    int d=-2*aj*s; dtmp[k]=d;
    dE += 2*(long long)C[k]*d+(long long)d*d;
  }
  return dE;
}
static inline void apply_j(int j){
  int aj=a[j];
  for(int k=1;k<N;k++){ int s=0; if(j-k>=0)s+=a[j-k]; if(j+k<N)s+=a[j+k]; C[k]+=-2*aj*s; }
  a[j]=-a[j];
}
static long long bestE; static int besta[512];
static void save_best(const char*p){ FILE*f=fopen(p,"w"); for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }

int main(int argc,char**argv){
  N=argc>1?atoi(argv[1]):178;
  double tlimit=argc>2?atof(argv[2]):5.0;
  unsigned long long seed=argc>3?strtoull(argv[3],0,10):1;
  const char*out=argc>4?argv[4]:"best.txt";
  double tenFrac=argc>5?atof(argv[5]):0.2;   /* tenure = tenFrac*N */
  int tenVar=argc>6?atoi(argv[6]):5;
  double stallFrac=argc>7?atof(argv[7]):20.0; /* maxstall = stallFrac*N */
  double pertFrac=argc>8?atof(argv[8]):0.1;   /* perturb = pertFrac*N flips */
  int sample=argc>9?atoi(argv[9]):0;          /* 0=full */
  rs=seed*2654435761ull+88172645463325252ull; if(!rs)rs=1; for(int i=0;i<20;i++) rnd();
  M=N;
  int tenure=(int)(tenFrac*N); if(tenure<1)tenure=1;
  long long maxstall=(long long)(stallFrac*N);
  int pert=(int)(pertFrac*N); if(pert<1)pert=1;
  bestE=(long long)1<<62;
  for(int p=0;p<N;p++) a[p]=(rnd()&1)?1:-1;
  recompute_C();
  int tabu[512]; memset(tabu,0,sizeof(tabu));
  long long iters=0,stall=0;
  int dsave[512];
  clock_t t0=clock();
  while(1){
    if((iters&255)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlimit)break; }
    long long bd=(long long)1<<62; int bv=-1;
    if(sample==0){
      for(int p=0;p<M;p++){
        long long d=calc_delta(p);
        if(tabu[p]>iters && !(E+d<bestE)) continue;
        if(d<bd){ bd=d; bv=p; memcpy(dsave,dtmp,sizeof(int)*N); }
      }
    } else {
      for(int t=0;t<sample;t++){
        int p=rndint(M);
        long long d=calc_delta(p);
        if(tabu[p]>iters && !(E+d<bestE)) continue;
        if(d<bd){ bd=d; bv=p; memcpy(dsave,dtmp,sizeof(int)*N); }
      }
    }
    if(bv<0){ memset(tabu,0,sizeof(tabu)); continue; }
    memcpy(dtmp,dsave,sizeof(int)*N);
    apply_j(bv);
    E+=bd;
    if((iters&1023)==0) E=compute_E();
    tabu[bv]=iters+tenure+rndint(tenVar);
    iters++;
    if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(int)*N); save_best(out); stall=0; if(bestE==0)break; }
    else stall++;
    if(stall>maxstall){
      memcpy(a,besta,sizeof(int)*N);
      for(int t=0;t<pert;t++) a[rndint(N)]*=-1;
      recompute_C();
      memset(tabu,0,sizeof(tabu));
      stall=0;
    }
  }
  printf("N=%d bestE=%lld iters=%lld\n",N,bestE,iters);
  save_best(out);
  return 0;
}
