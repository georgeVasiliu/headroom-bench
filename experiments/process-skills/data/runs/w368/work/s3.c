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
static void savebest(void){ FILE*f=fopen("best.txt","w"); for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f);}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):10;
  rs=strtoull(argv[2],0,10)*6364136223846793005ULL+1442695040888963407ULL;
  int tlo=atoi(argv[3]), thi=atoi(argv[4]), maxiter=atoi(argv[5]);
  int mode=argc>6?atoi(argv[6]):0;
  int pflips=argc>7?atoi(argv[7]):10;
  for(int i=0;i<100;i++) rnd();
  bestE=1LL<<60;
  double t0=now(); long long tot=0; int restarts=0;
  int tabu[N], v[N];
  while(now()-t0<tlim){
    if(mode==1 && bestE<(1LL<<59)){
      memcpy(v,besta,sizeof(v));
      for(int i=0;i<pflips;i++) v[rnd()%N]*=-1;
    } else for(int i=0;i<N;i++) v[i]=(rnd()&1)?1:-1;
    init_from(v);
    for(int i=0;i<N;i++) tabu[i]=0;
    int iter=0;
    while(iter<maxiter && now()-t0<tlim){
      compute_deltas();
      int bj=-1; long long bd=1LL<<62;
      for(int j=0;j<N;j++){
        long long d=delta[j];
        if(tabu[j]>iter && E+d>=bestE) continue;
        if(d<bd){bd=d;bj=j;}
      }
      if(bj<0) for(int j=0;j<N;j++) if(delta[j]<bd){bd=delta[j];bj=j;}
      flip(bj);
      tabu[bj]=iter+tlo+(int)(rnd()%(unsigned)(thi-tlo+1));
      iter++;
      if(E<bestE){bestE=E; memcpy(besta,a,sizeof(a)); savebest();}
    }
    tot+=iter; restarts++;
  }
  printf("tlo=%d thi=%d mi=%d mode=%d BEST %lld restarts=%d iters=%lld t=%.2f\n",tlo,thi,maxiter,mode,bestE,restarts,tot,now()-t0);
  return 0;
}
