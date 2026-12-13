#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define MAXN 256
#define MAXP 64
static int n = 178;
static int a[MAXN];
static int C[MAXN];
static long long E;
static unsigned long long rs;
static int best_a[MAXN];
static long long best_E;
static const char *outpath;

static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }
static double now_s(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void init_C(void){
  for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c+=a[i]*a[i+k]; C[k]=c; }
  E=0; for(int k=1;k<n;k++) E+=(long long)C[k]*C[k];
}
static inline long long delta_flip(int i){
  const int ai=a[i]; long long dE=0;
  int m = (i < n-1-i) ? i : (n-1-i);
  int kmax = (i > n-1-i) ? i : (n-1-i);
  int k=1;
  for(; k<=m; k++){ int dc = -2*ai*(a[i-k]+a[i+k]); dE += (long long)dc*(2*C[k]+dc); }
  if(i < n-1-i){ for(; k<=kmax; k++){ int dc=-2*ai*a[i+k]; dE += (long long)dc*(2*C[k]+dc); } }
  else { for(; k<=kmax; k++){ int dc=-2*ai*a[i-k]; dE += (long long)dc*(2*C[k]+dc); } }
  return dE;
}
static inline void apply_flip(int i){
  const int ai=a[i]; long long dE=0;
  int m = (i < n-1-i) ? i : (n-1-i);
  int kmax = (i > n-1-i) ? i : (n-1-i);
  int k=1;
  for(; k<=m; k++){ int dc = -2*ai*(a[i-k]+a[i+k]); dE += (long long)dc*(2*C[k]+dc); C[k]+=dc; }
  if(i < n-1-i){ for(; k<=kmax; k++){ int dc=-2*ai*a[i+k]; dE += (long long)dc*(2*C[k]+dc); C[k]+=dc; } }
  else { for(; k<=kmax; k++){ int dc=-2*ai*a[i-k]; dE += (long long)dc*(2*C[k]+dc); C[k]+=dc; } }
  a[i]=-ai; E+=dE;
}
static void save_best(void){
  FILE*f=fopen(outpath,"w");
  for(int i=0;i<n;i++) fputc(best_a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static inline void note_best(void){
  if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(int)*n); save_best();
    fprintf(stderr,"  new best E=%lld F=%.3f score=%lld t=%.1f\n",E,(double)n*n/(2.0*E),15842000000LL/E,0.0); }
}

static int tabu_until[MAXN];
/* tabu search from current state; stop after stag non-improving iters or maxiter */
static void tabu_run(long long maxiter,int tmin,int tmax,int stag){
  memset(tabu_until,0,sizeof(tabu_until));
  long long since=0;
  for(long long iter=1; iter<=maxiter; iter++){
    long long bd=0; int bi=-1;
    for(int i=0;i<n;i++){
      long long d=delta_flip(i);
      if(tabu_until[i]>(int)iter && E+d>=best_E) continue;
      if(bi<0 || d<bd){ bd=d; bi=i; }
    }
    if(bi<0) bi=(int)(rnd()%(unsigned)n);
    apply_flip(bi);
    tabu_until[bi]=(int)(iter+tmin+(int)(rnd()%(unsigned)(tmax-tmin+1)));
    if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(int)*n); save_best(); since=0; }
    else if(++since>stag) break;
  }
}

/* ---------------- memetic algorithm ---------------- */
static int pop[MAXP][MAXN];
static long long popE[MAXP];
static int P=12;

static void load(int who){ memcpy(a,pop[who],sizeof(int)*n); init_C(); }

static void init_pop(void){
  for(int p=0;p<P;p++){
    for(int i=0;i<n;i++) a[i]=(rnd()&1)?1:-1;
    init_C();
    tabu_run(20000,5,15,3000);
    memcpy(pop[p],a,sizeof(int)*n); popE[p]=E;
  }
  /* sort ascending */
  for(int i=0;i<P;i++) for(int j=i+1;j<P;j++) if(popE[j]<popE[i]){
    long long t=popE[i]; popE[i]=popE[j]; popE[j]=t;
    int tmp[MAXN]; memcpy(tmp,pop[i],sizeof(int)*n); memcpy(pop[i],pop[j],sizeof(int)*n); memcpy(pop[j],tmp,sizeof(int)*n);
  }
}

static int child[MAXN];
static void crossover(int p1,int p2){
  /* uniform crossover */
  for(int i=0;i<n;i++) child[i]= (rnd()&1)? pop[p1][i] : pop[p2][i];
}

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):5.0;
  rs = argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
  if(argc>3) n=atoi(argv[3]);
  if(argc>4) P=atoi(argv[4]);
  if(rs==0) rs=1;
  best_E=1LL<<60;
  outpath=getenv("OUT"); if(!outpath) outpath="best.txt";
  int tmin = argc>5?atoi(argv[5]):5;
  int tmax = argc>6?atoi(argv[6]):15;
  int stag = argc>7?atoi(argv[7]):1000;
  long long maxit = argc>8?atoll(argv[8]):6000;
  double t0=now_s();
  init_pop();
  fprintf(stderr,"init done: popE0=%lld popE_last=%lld best=%lld\n",popE[0],popE[P-1],best_E);
  long long kids=0;
  while(1){
    if(now_s()-t0>tlimit) break;
    int p1=(int)(rnd()%(unsigned)P), p2=(int)(rnd()%(unsigned)P);
    if(p1==p2) p2=(p2+1)%P;
    crossover(p1,p2);
    memcpy(a,child,sizeof(int)*n); init_C();
    /* optional mutation */
    if(urand()<0.3){ int k=1+(int)(rnd()%3u); for(int t=0;t<k;t++){ int i=(int)(rnd()%(unsigned)n); apply_flip(i);} }
    tabu_run(maxit,tmin,tmax,stag);
    kids++;
    if(E<popE[P-1]){
      /* check duplicate */
      int dup=0;
      for(int p=0;p<P;p++) if(popE[p]==E && memcmp(pop[p],a,sizeof(int)*n)==0){dup=1;break;}
      if(!dup){
        memcpy(pop[P-1],a,sizeof(int)*n); popE[P-1]=E;
        for(int j=P-1;j>0 && popE[j]<popE[j-1];j--){
          long long t=popE[j]; popE[j]=popE[j-1]; popE[j-1]=t;
          int tmp[MAXN]; memcpy(tmp,pop[j],sizeof(int)*n); memcpy(pop[j],pop[j-1],sizeof(int)*n); memcpy(pop[j-1],tmp,sizeof(int)*n);
        }
      }
    }
    if((kids%50)==0){
      fprintf(stderr,"kids=%lld pop0=%lld poplast=%lld best=%lld\n",kids,popE[0],popE[P-1],best_E);
      /* occasional diversification: replace worst with fresh local optimum */
      if(urand()<0.5){
        for(int i=0;i<n;i++) a[i]=(rnd()&1)?1:-1;
        init_C(); tabu_run(20000,5,15,3000);
        if(E<popE[P-1]){ memcpy(pop[P-1],a,sizeof(int)*n); popE[P-1]=E;
          for(int j=P-1;j>0 && popE[j]<popE[j-1];j--){
            long long t=popE[j]; popE[j]=popE[j-1]; popE[j-1]=t;
            int tmp[MAXN]; memcpy(tmp,pop[j],sizeof(int)*n); memcpy(pop[j],pop[j-1],sizeof(int)*n); memcpy(pop[j-1],tmp,sizeof(int)*n);
          }
        }
      }
    }
  }
  save_best();
  fprintf(stderr,"kids=%lld BEST E=%lld F=%.3f score=%lld\n",kids,best_E,(double)n*n/(2.0*best_E),15842000000LL/best_E);
  return 0;
}
