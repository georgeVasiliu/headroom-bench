#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
#define MSZ (3*N+8)
#define M (3*N)
static int pa[MSZ], pr[4*N+8], C[N], a[N];
static long long E, delta[N];
static unsigned long long rs;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32);}
static inline double rndd(void){ return (rnd()>>8)*(1.0/16777216.0);}
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec;}
static void init_from(int *v){
  memset(pa,0,sizeof(pa)); memset(pr,0,sizeof(pr));
  for(int i=0;i<N;i++){ a[i]=v[i]; pa[N+i]=v[i]; pr[M-(N+i)]=v[i]; }
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=a[i]*a[i+k]; C[k]=c; }
  E=0; for(int k=1;k<N;k++) E+=(long long)C[k]*C[k];
}
static inline void compute_deltas(void){
  for(int j=0;j<N;j++){
    int c=N+j;
    const int *x=pr+(M-c+1), *y=pa+(c+1), *cc=C+1;
    int aj2=2*pa[c], s2=0;
    for(int k=0;k<N-1;k++){ int s=x[k]+y[k]; int nc=cc[k]-aj2*s; s2+=nc*nc; }
    delta[j]=s2-E;
  }
}
static inline void flip(int j){
  int c=N+j, aj=pa[c];
  for(int k=1;k<N;k++) C[k]-=2*aj*(pa[c-k]+pa[c+k]);
  E+=delta[j];
  pa[c]=-aj; pr[M-c]=-aj; a[j]=-aj;
}
static long long bestE; static int besta[N];
static const char*bf="best.txt";
static void savebest(void){ FILE*f=fopen(bf,"w"); for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f);}
static void note(void){ if(E<bestE){bestE=E; memcpy(besta,a,sizeof(a)); savebest(); } }

/* steepest descent to local optimum; returns number of flips */
static int descend(void){
  int it=0;
  for(;;){
    compute_deltas();
    int bj=-1; long long bd=-1;
    for(int j=0;j<N;j++) if(delta[j]<bd){bd=delta[j];bj=j;}
    if(bj<0) break;
    flip(bj); it++; note();
    if(it>5000) break;
  }
  return it;
}
/* tabu refinement for fixed iterations, return best E reached (sequence left at best) */
static int tabu[N];
static int tabu_refine(int iters,long long *bestLocal){
  int tmp[N]; long long bE=E; memcpy(tmp,a,sizeof(tmp));
  for(int i=0;i<N;i++) tabu[i]=0;
  int iter=0;
  while(iter<iters){
    compute_deltas();
    int bj=-1; long long bd=1LL<<62;
    for(int j=0;j<N;j++){ long long d=delta[j];
      if(tabu[j]>iter && E+d>=bE) continue;
      if(d<bd){bd=d;bj=j;} }
    if(bj<0) for(int j=0;j<N;j++) if(delta[j]<bd){bd=delta[j];bj=j;}
    flip(bj); tabu[bj]=iter+3+(int)(rnd()%8); iter++; note();
    if(E<bE){bE=E; memcpy(tmp,a,sizeof(tmp));}
  }
  if(bE<E){ memcpy(a,tmp,sizeof(tmp)); init_from(a); }
  *bestLocal=bE;
  return iter;
}
#define POP 10
static int pop[POP][N]; static long long popE[POP];
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):10;
  rs=strtoull(argv[2],0,10)*6364136223846793005ULL+1442695040888963407ULL;
  int refine=atoi(argv[3]);   /* tabu iterations for refinement */
  int desclim=argc>4?atoi(argv[4]):400; /* max flips in descend */
  for(int i=0;i<100;i++) rnd();
  bestE=1LL<<60;
  double t0=now(); long long offspring=0;
  int v[N];
  for(int p=0;p<POP;p++){
    for(int i=0;i<N;i++) v[i]=(rnd()&1)?1:-1;
    init_from(v); descend();
    if(refine>0){ long long bl; tabu_refine(refine,&bl); }
    memcpy(pop[p],a,sizeof(a)); popE[p]=E;
  }
  int worsti=0;
  while(now()-t0<tlim){
    /* tournament selection */
    int p1=rnd()%POP, p2=rnd()%POP;
    if(popE[p2]<popE[p1]) p1=p2;
    int q1=rnd()%POP, q2=rnd()%POP;
    if(popE[q2]<popE[q1]) q1=q2;
    if(p1==q1) q1=rnd()%POP;
    for(int i=0;i<N;i++) v[i]=(rnd()&1)?pop[p1][i]:pop[q1][i];
    init_from(v); descend();
    if(refine>0){ long long bl; tabu_refine(refine,&bl); }
    offspring++;
    /* find worst */
    int w=0; for(int p=1;p<POP;p++) if(popE[p]>popE[w]) w=p;
    if(E<popE[w]){
      int dup=0;
      for(int p=0;p<POP;p++) if(popE[p]==E && memcmp(pop[p],a,sizeof(a))==0){dup=1;break;}
      if(!dup){ memcpy(pop[w],a,sizeof(a)); popE[w]=E; }
    }
  }
  printf("refine=%d BEST %lld offspring=%lld t=%.2f\n",refine,bestE,offspring,now()-t0);
  return 0;
}
