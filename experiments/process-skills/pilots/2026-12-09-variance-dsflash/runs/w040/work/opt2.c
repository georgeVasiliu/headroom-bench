#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int Ld[N+1], off[N+1];
static int Sarr[6000], Suf[6000];
static signed char x[N+1];
static int divs[N+1][40], ndiv[N+1];
static long long E;

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static void init(void){
  int o=0;
  for(int d=1;d<=N;d++){ Ld[d]=N/d; off[d]=o; o+=Ld[d]+2; }
  for(int p=1;p<=N;p++){ ndiv[p]=0; for(int d=1;d<=p;d++) if(p%d==0) divs[p][ndiv[p]++]=d; }
}
static long long computeE(void){
  long long tot=0;
  for(int d=1;d<=N;d++){ int t=0,b=off[d],L=Ld[d];
    for(int i=1;i<=L;i++){ t+=x[d*i]; Sarr[b+i]=t; tot+=(long long)t*t; }
    int s=0;
    for(int i=L;i>=1;i--){ s+=Sarr[b+i]; Suf[b+i]=s; }
  }
  return tot;
}
static inline long long flipdelta(int p){
  long long delta=0; int xp=x[p];
  for(int k=0;k<ndiv[p];k++){
    int d=divs[p][k], i=p/d, b=off[d], L=Ld[d];
    delta += -4LL*xp*Suf[b+i] + 4LL*(L-i+1);
  }
  return delta;
}
static void doflip(int p){
  int xp=x[p];
  for(int k=0;k<ndiv[p];k++){
    int d=divs[p][k], i=p/d, b=off[d], L=Ld[d];
    int c=-2*xp;
    for(int m=i;m<=L;m++){ Sarr[b+m]+=c; Suf[b+m]+=c*(L-m+1); }
    int cc=c*(L-i+1);
    for(int m=1;m<i;m++) Suf[b+m]+=cc;
  }
  x[p]=-xp;
}
static void savex(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static int loadx(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f) return 0;
  int n=0,c;
  while((c=fgetc(f))!=EOF){ if(c=='+'||c=='-'){ if(n<N) x[++n]=(c=='+')?1:-1; } }
  fclose(f);
  return n==N;
}
static long long greedy(void){
  int imp=1;
  while(imp){ imp=0;
    for(int p=1;p<=N;p++){ long long d=flipdelta(p); if(d<0){ doflip(p); E+=d; imp=1; } }
  }
  return E;
}

int main(int argc,char**argv){
  init();
  rs = argc>1 ? strtoull(argv[1],0,10)*6364136223846793005ULL + 1442695040888963407ULL : 12345;
  if(!rs) rs=88172645463325252ULL;
  double seconds = argc>2 ? atof(argv[2]) : 10.0;
  const char* out = argc>3 ? argv[3] : "/work/best.txt";
  const char* in  = argc>4 ? argv[4] : NULL;
  double T0 = argc>5?atof(argv[5]):20.0, T1=argc>6?atof(argv[6]):0.05;

  clock_t t0=clock();
  if(!loadx(in)){ for(int i=1;i<=N;i++) x[i]=(i%2)?1:-1; }
  E=computeE();
  E=greedy();
  long long bestE=E; signed char bestx[N+1]; memcpy(bestx,x,sizeof x);
  savex(out);
  fprintf(stderr,"start E=%lld\n",bestE);

  long long attempts=0;
  int cycle=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>seconds) break;
    cycle++;
    /* perturb from best */
    memcpy(x,bestx,sizeof x); E=computeE();
    int k = 2 + (int)(rnd()% 12);
    for(int j=0;j<k;j++){ int p=1+(int)(rnd()%N); doflip(p); }
    E=computeE();
    /* anneal for a slice */
    double slice = seconds/8.0; if(slice<0.02) slice=0.02;
    double ts=(double)(clock()-t0)/CLOCKS_PER_SEC;
    while(1){
      double el2=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el2-ts>slice || el2>seconds) break;
      double T = T0*pow(T1/T0,(el2-ts)/slice);
      int p=1+(int)(rnd()%N);
      long long d=flipdelta(p); attempts++;
      if(d<=0 || rndd()<exp(-(double)d/T)){ doflip(p); E+=d; }
    }
    greedy();
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof x); savex(out); fprintf(stderr,"[%d] new best %lld (t=%.1f)\n",cycle,bestE,(double)(clock()-t0)/CLOCKS_PER_SEC); }
  }
  fprintf(stderr,"done best=%lld attempts=%lld\n",bestE,attempts);
  return 0;
}
