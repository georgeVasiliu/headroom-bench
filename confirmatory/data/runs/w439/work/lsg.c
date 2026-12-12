#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef N
#define N 650
#endif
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
static int bestx[N+1];
static long long bestE;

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
  int H = argc>5?atoi(argv[5]):1000; long long slack = argc>6?atoll(argv[6]):0;
  int tot=0;
  for(int d=1;d<=N;d++){ L[d]=N/d; off[d]=tot; tot+=L[d]; }
  S=malloc(sizeof(int)*tot); P=malloc(sizeof(int)*tot);
  for(int k=1;k<=N;k++){ ndiv[k]=0; for(int d=1;d<=k;d++) if(k%d==0) divs[k][ndiv[k]++]=d; }
  if(strlen(initf)>0){
    FILE*f=fopen(initf,"r"); if(!f){fprintf(stderr,"no init\n");return 1;}
    int c,i=1; while((c=fgetc(f))!=EOF){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1; }
    fclose(f); if(i!=N+1){fprintf(stderr,"bad init\n");return 1;}
  } else { for(int i=1;i<=N;i++) x[i]=(xr()&1)?1:-1; }
  init_energy();
  bestE=E; memcpy(bestx,x,sizeof(x));
  long long *hist=malloc(sizeof(long long)*H);
  for(int i=0;i<H;i++) hist[i]=E+slack;
  clock_t t0=clock();
  long long iters=0,acc=0,lastImp=0;
  int idx=0;
  while(1){
    if((iters&4095)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>secs) break; }
    int k=1+(int)(urand()*(double)N); if(k>N)k=N;
    long long dE=flipdelta(k);
    long long newE=E+dE;
    if(newE<=E || newE<=hist[idx]){ doflip(k); E=newE; acc++;
      if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); write_sol(outf); lastImp=iters; }
    }
    if(E<hist[idx]) hist[idx]=E;
    idx++; if(idx==H) idx=0;
    iters++;
    if(iters-lastImp > 200000000LL){ // restart
      memcpy(x,bestx,sizeof(x)); init_energy();
      for(int i=0;i<H;i++) hist[i]=E+slack; idx=0; lastImp=iters;
    }
  }
  fprintf(stderr,"iters=%lld acc=%lld E=%lld best=%lld chk=%lld\n",iters,acc,E,bestE,recompute());
  // polish
  memcpy(x,bestx,sizeof(x)); init_energy();
  int imp=1;
  while(imp){ imp=0; for(int k=1;k<=N;k++){ long long dE=flipdelta(k); if(dE<0){ doflip(k); E+=dE; imp=1; } } }
  fprintf(stderr,"polished E=%lld chk=%lld\n",E,recompute());
  if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); }
  write_sol(outf);
  printf("%lld\n",bestE);
  return 0;
}
