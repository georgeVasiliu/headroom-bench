#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int a[N]; static int bb[4*N+4];
#define B (bb+2*N)
static int C[N]; static int E;
static int LAM=0;
static int besta[N]; static int bestE;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static double elapsed(clock_t t0){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }
static void compute_all(void){ for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];C[k]=s;} E=0; for(int k=1;k<N;k++)E+=C[k]*C[k]; }
static inline int dEA(int i,int *dtrue){
  int ai=B[i]; int dt=0,da=0;
  for(int k=1;k<N;k++){ int v=B[i+k]+B[i-k]; int d=-2*ai*v; int t=C[k]+d;
    dt += 2*C[k]*d + d*d;
    da += 2*C[k]*d + d*d + LAM*(abs(t)-abs(C[k]));
  }
  *dtrue=dt; return da;
}
static inline void apply(int i,int d){ int ai=B[i]; for(int k=1;k<N;k++){int v=B[i+k]+B[i-k]; C[k]-=2*ai*v;} B[i]=-ai;a[i]=-ai;E+=d; }
static void savebest(void){ FILE*f=fopen("best3.txt","w"); for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static clock_t T0;
static void record(void){ if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));savebest();fprintf(stderr,"E %d sc %lld t %.1f lam %d\n",bestE,15842000000LL/bestE,elapsed(T0),LAM);} }
static void run(double tend,long long stag,int pert,int tenlo,int tenhi,int lam,int frombest){
  static int tabu[N];
  LAM=lam;
  while(elapsed(T0)<tend){
    if(frombest && bestE<(1<<29)){ memcpy(a,besta,sizeof(a)); for(int t=0;t<pert;t++){int p=rnd()%N;a[p]=-a[p];} }
    else if(bestE<(1<<29) && (rnd()&1)){ memcpy(a,besta,sizeof(a)); for(int t=0;t<pert;t++){int p=rnd()%N;a[p]=-a[p];} }
    else for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
    memset(bb,0,sizeof(bb)); for(int i=0;i<N;i++) B[i]=a[i];
    compute_all(); record(); memset(tabu,0,sizeof(tabu));
    long long it=0,noimp=0;
    while(noimp<stag && elapsed(T0)<tend){
      it++;
      int bi=-1,bd=0,bt=0;
      for(int i=0;i<N;i++){ if(tabu[i]>it) continue; int dt; int da=dEA(i,&dt); if(bi<0||da<bd){bd=da;bi=i;bt=dt;} }
      if(bi<0){ bi=rnd()%N; int dt; dEA(bi,&dt); bt=dt; }
      apply(bi,bt);
      tabu[bi]=it+tenlo+(rnd()%(tenhi-tenlo+1));
      if(E<bestE){ record(); noimp=0; } else noimp++;
    }
  }
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):80.0;
  long long seed=argc>2?atoll(argv[2]):1;
  rs=seed*2654435761ULL+88172645463325252ULL; for(int i=0;i<64;i++) rnd();
  T0=clock(); bestE=1<<30;
  FILE*f=fopen("best.txt","r");
  if(f){ char buf[512]; if(fscanf(f,"%511s",buf)==1 && strlen(buf)==N){ for(int i=0;i<N;i++) a[i]=buf[i]=='+'?1:-1; memcpy(besta,a,sizeof(a)); compute_all(); bestE=E; fprintf(stderr,"seeded E %d\n",bestE);} fclose(f); }
  double t=0; int ph=0;
  int lams[6]={0,3,8,0,3,0}; int stags[6]={30000,30000,30000,60000,60000,15000};
  int perts[6]={0,0,0,20,20,8};
  while(t<tl){
    double end=t+10.0; if(end>tl) end=tl;
    int p=ph%6;
    run(end,stags[p],perts[p],3,12,lams[p],perts[p]>0);
    fprintf(stderr,"-- ph %d t %.1f bestE %d\n",p,elapsed(T0),bestE);
    t=elapsed(T0); ph++;
  }
  printf("F3 best E %d score %lld\n",bestE,15842000000LL/bestE);
}
