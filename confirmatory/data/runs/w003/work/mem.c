#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define P 48
static int a[N], C[N];
static long long E;
static unsigned long long rs = 88172645463325252ULL;
static int besta[N]; static long long bestE;
static const char *OUT; static double t_start;
static int pop[P][N]; static int popC[P][N]; static long long popE[P];

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(xr() % (unsigned)n); }
static inline double rnd01(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return (double)t.tv_sec + 1e-9*(double)t.tv_nsec; }

static void full_eval(int *x,int *Cx,long long *Ex){
  long long e=0;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=x[i]*x[i+k];Cx[k]=c;e+=(long long)c*c;}
  *Ex=e;
}
static int dk_arr[N];
/* delta of flipping j in (x,Cx); fills dk_arr */
static inline long long delta_x(int *x,int *Cx,int j){
  long long de=0; int xj=x[j];
  for(int k=1;k<N;k++){
    int s=0;
    if(j-k>=0) s+=x[j-k];
    if(j+k<N) s+=x[j+k];
    int d=-2*xj*s; dk_arr[k]=d;
    de += 2*(long long)Cx[k]*d + (long long)d*d;
  }
  return de;
}
static inline void apply_x(int *x,int *Cx,int j){
  for(int k=1;k<N;k++) Cx[k]+=dk_arr[k];
  x[j]=-x[j];
}
static void save(void){
  FILE*f=fopen(OUT,"w");
  for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void try_update(long long e,const int *x){
  if(e<bestE){ bestE=e; memcpy(besta,x,sizeof(besta)); save();
    printf("E=%lld F=%.4f t=%.1f\n",bestE,(double)N*N/(2.0*(double)bestE),now()-t_start); fflush(stdout);}
}

/* steepest 1-flip descent in place */
static void descend(int *x,int *Cx,long long *Ex){
  for(;;){
    long long bd=0; int bj=-1;
    for(int j=0;j<N;j++){ long long de=delta_x(x,Cx,j); if(de<bd){bd=de;bj=j;} }
    if(bj<0) break;
    delta_x(x,Cx,bj); apply_x(x,Cx,bj); *Ex+=bd;
  }
}

int main(int argc,char**argv){
  /* argv: tlim seed out [init|-] mutpermille */
  if(argc<4){ fprintf(stderr,"usage: %s tlim seed out [init|-] [mutpm]\n",argv[0]); return 1;}
  double tlim=atof(argv[1]);
  rs = 0x9E3779B97F4A7C15ULL ^ (unsigned long long)strtoull(argv[2],0,10)*0x2545F4914F6CDD1DULL;
  if(rs==0) rs=12345;
  OUT=argv[3];
  int mutpm = (argc>5)? atoi(argv[5]) : 30; /* per-mille mutation per position */
  t_start=now(); bestE=((long long)1<<62);
  int haveInit=0;
  if(argc>4 && strcmp(argv[4],"-")!=0){
    FILE*f=fopen(argv[4],"r"); int c,i=0;
    if(f){ while((c=fgetc(f))!=EOF && i<N){ if(c=='+') a[i++]=1; else if(c=='-') a[i++]=-1; } fclose(f); haveInit=1; }
  }
  /* init population */
  for(int p=0;p<P;p++){
    if(p==0 && haveInit){ for(int i=0;i<N;i++) pop[0][i]=a[i]; }
    else if(haveInit && p<8){ for(int i=0;i<N;i++) pop[p][i]=a[i];
      int nf=2+rndn(20); for(int t=0;t<nf;t++) pop[p][rndn(N)]*=-1; }
    else for(int i=0;i<N;i++) pop[p][i]=(xr()&1)?1:-1;
    full_eval(pop[p],popC[p],&popE[p]);
    descend(pop[p],popC[p],&popE[p]);
    try_update(popE[p],pop[p]);
  }
  long long iters=0;
  while(now()-t_start<tlim){
    /* tournament select */
    int i1=rndn(P),i2=rndn(P); int pa = popE[i1]<popE[i2]?i1:i2;
    i1=rndn(P);i2=rndn(P); int pb = popE[i1]<popE[i2]?i1:i2;
    int child[N];
    /* uniform crossover */
    for(int i=0;i<N;i++) child[i] = ((xr()&1)? pop[pa][i] : pop[pb][i]);
    /* mutation */
    for(int i=0;i<N;i++) if((int)(xr()%1000)<mutpm) child[i]*=-1;
    int cc[N]; long long ce;
    full_eval(child,cc,&ce);
    descend(child,cc,&ce);
    iters++;
    try_update(ce,child);
    /* replace worst if better and not duplicate */
    int worst=0; for(int p=1;p<P;p++) if(popE[p]>popE[worst]) worst=p;
    if(ce<popE[worst]){
      int dup=0;
      for(int p=0;p<P;p++) if(popE[p]==ce){ int same=1; for(int i=0;i<N;i++) if(pop[p][i]!=child[i]){same=0;break;} if(same){dup=1;break;} }
      if(!dup){ memcpy(pop[worst],child,sizeof(child)); memcpy(popC[worst],cc,sizeof(cc)); popE[worst]=ce; }
    }
  }
  printf("children=%lld rate=%.0f/s FINAL E=%lld F=%.4f score=%lld\n",iters,iters/(now()-t_start),bestE,(double)N*N/(2.0*(double)bestE),15842000000LL/bestE);
  return 0;
}
