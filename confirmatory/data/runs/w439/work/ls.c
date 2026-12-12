#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int x[N+1];
static int L[N+1];
static int off[N+1];
static int *S, *P;
static long long E;
static int divs[N+1][32];
static int ndiv[N+1];

static unsigned long long rngstate;
static inline unsigned long long xr(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline double urand(){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static void init_energy(void){
  E=0;
  for(int d=1;d<=N;d++){
    int t=0,b=off[d];
    for(int m=1;m<=L[d];m++){ t+=x[m*d]; S[b+m-1]=t; E+=(long long)t*t; }
    int s=0;
    for(int m=L[d];m>=1;m--){ s+=S[b+m-1]; P[b+m-1]=s; }
  }
}
static inline long long flipdelta(int k){
  int delta=-2*x[k]; long long dE=0;
  int *dv=divs[k];
  for(int q=0;q<ndiv[k];q++){
    int d=dv[q], j=k/d, b=off[d];
    dE += 2LL*delta*P[b+j-1] + (long long)(delta*delta)*(L[d]-j+1);
  }
  return dE;
}
static inline void doflip(int k){
  int delta=-2*x[k];
  int *dv=divs[k];
  for(int q=0;q<ndiv[k];q++){
    int d=dv[q], j=k/d, b=off[d], ld=L[d];
    for(int m=j;m<=ld;m++) S[b+m-1]+=delta;
    int s=0;
    for(int m=ld;m>=1;m--){ s+=S[b+m-1]; P[b+m-1]=s; }
  }
  x[k]=-x[k];
}

static void write_sol(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static long long recompute(void){
  long long e=0;
  for(int d=1;d<=N;d++){ int t=0; for(int m=1;m<=L[d];m++){ t+=x[m*d]; e+=(long long)t*t; } }
  return e;
}

int main(int argc,char**argv){
  const char*initf = argc>1?argv[1]:"";
  double secs = argc>2?atof(argv[2]):5.0;
  rngstate = argc>3?strtoull(argv[3],0,10):12345;
  const char*outf = argc>4?argv[4]:"best.txt";
  int tot=0;
  for(int d=1;d<=N;d++){ L[d]=N/d; off[d]=tot; tot+=L[d]; }
  S=malloc(sizeof(int)*tot); P=malloc(sizeof(int)*tot);
  for(int k=1;k<=N;k++){ ndiv[k]=0; for(int d=1;d<=k;d++) if(k%d==0) divs[k][ndiv[k]++]=d; }
  // init
  if(strlen(initf)>0){
    FILE*f=fopen(initf,"r"); if(!f){fprintf(stderr,"no init\n");return 1;}
    int c,i=1; while((c=fgetc(f))!=EOF){ if(c=='+'){x[i++]=1;} else if(c=='-'){x[i++]=-1;} }
    fclose(f);
    if(i!=N+1){fprintf(stderr,"bad init len %d\n",i-1);return 1;}
  } else { for(int i=1;i<=N;i++) x[i]=(xr()&1)?1:-1; }
  init_energy();
  long long bestE=E; int bestx[N+1]; memcpy(bestx,x,sizeof(x));
  fprintf(stderr,"init E=%lld\n",E);
  clock_t t0=clock();
  long long iters=0, accepts=0;
  // SA with reheat cycles
  double T = argc>5?atof(argv[5]):2.0;
  double Tmin = 0.05;
  double Tcur=T;
  double elapsed=0;
  long long bestEcycle=E;
  int stall=0;
  while(1){
    if((iters&1023)==0){
      elapsed=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(elapsed>secs) break;
    }
    int k=1+(int)(urand()*N);
    if(k>N)k=N;
    long long dE=flipdelta(k);
    iters++;
    if(dE<=0 || urand()<exp(-(double)dE/Tcur)){
      doflip(k); E+=dE; accepts++;
      if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); write_sol(outf); }
    }
    // cooling
    Tcur*= 1.0-1e-7;
    if(Tcur<Tmin || stall>2000000){
      // restart from best
      memcpy(x,bestx,sizeof(x)); init_energy(); Tcur=T; stall=0;
    }
    if(E<=bestEcycle) stall=0; else stall++;
  }
  elapsed=(double)(clock()-t0)/CLOCKS_PER_SEC;
  fprintf(stderr,"iters=%lld accepts=%lld E=%lld best=%lld check=%lld t=%.2f\n",iters,accepts,E,bestE,recompute(),elapsed);
  // greedy polish from best
  memcpy(x,bestx,sizeof(x)); init_energy();
  int improved=1;
  while(improved){ improved=0; for(int k=1;k<=N;k++){ long long dE=flipdelta(k); if(dE<0){ doflip(k); E+=dE; improved=1; } } }
  fprintf(stderr,"after polish E=%lld check=%lld\n",E,recompute());
  if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); }
  write_sol(outf);
  printf("%lld\n",bestE);
  return 0;
}
