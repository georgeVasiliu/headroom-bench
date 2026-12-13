#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 178
#define H (N/2)
static int a[N+2]; static int C[N+2]; static long E;
static unsigned long long rs;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int ri(int n){ return (int)(xr()%(unsigned long long)n); }
static inline int av(int i){ return (i>=1&&i<=N)?a[i]:0; }
static int smode=0;
static inline int sfac(int i){ /* a_{N+1-i} = sfac(i)*a_i, i<=H */
  if(smode==0) return (i&1)?-1:1;      /* skew  (-1)^i */
  if(smode==1) return 1;               /* symmetric */
  return -1;                           /* antisymmetric */
}
static void buildFromFree(int*f){ for(int i=1;i<=H;i++){ a[i]=f[i]; a[N+1-i]=sfac(i)*f[i]; } }
static void freeFromA(int*f){ for(int i=1;i<=H;i++) f[i]=a[i]; }
static void computeC(void){ E=0; for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long)c*c; } }
static long Efull(void){ long e=0; for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; e+=(long)c*c;} return e; }
static inline int deltaPair(int p){
  int q=N+1-p; int dk0=(q>p)?(q-p):(p-q); int ap=a[p],aq=a[q]; long s=0;
  for(int k=1;k<N;k++){
    int d = -2*( ap*(av(p+k)+av(p-k)) + aq*(av(q+k)+av(q-k)) );
    if(k==dk0) d += 4*ap*aq;
    s += 2L*C[k]*d + (long)d*d;
  }
  return (int)s;
}
static inline void doPair(int p,int dE){
  int q=N+1-p; int dk0=(q>p)?(q-p):(p-q); int ap=a[p],aq=a[q];
  for(int k=1;k<N;k++){
    int d = -2*( ap*(av(p+k)+av(p-k)) + aq*(av(q+k)+av(q-k)) );
    if(k==dk0) d += 4*ap*aq;
    C[k]+=d;
  }
  a[p]=-ap; a[q]=-aq; E+=dE;
}
static long bestE=1L<<60; static int best[N+2];
static void noteBest(){ if(E<bestE){bestE=E; memcpy(best,a,sizeof(a));} }
static int dEa[H+2]; static long tabuUntil[H+2];
static void tabuRun(long iters, clock_t t0, double tl){
  for(int i=1;i<=H;i++) tabuUntil[i]=0; long it=0;
  while(it<iters){
    if((it&255)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>=tl) return; }
    int bd=1<<30,bj=-1;
    for(int p=1;p<=H;p++){ int d=deltaPair(p); dEa[p]=d;
      if(it>=tabuUntil[p]||E+d<bestE){ if(d<bd){bd=d;bj=p;} } }
    if(bj<0){ for(int p=1;p<=H;p++) if(dEa[p]<bd){bd=dEa[p];bj=p;} }
    doPair(bj,bd); it++; tabuUntil[bj]=it+5+ri(9); noteBest();
  }
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):5.0;
  rs=argc>2?strtoull(argv[2],0,10):88172645463325252ULL; if(!rs)rs=12345;
  smode=argc>3?atoi(argv[3]):0;
  int q=argc>4?atoi(argv[4]):3;
  clock_t t0=clock();
  int f[H+2],curf[H+2]; long curE;
  { int ok=1; for(int t=0;t<8;t++){ for(int i=1;i<=H;i++) f[i]=(ri(2)?1:-1); buildFromFree(f); computeC();
      if(Efull()!=E){ok=0;}
      int p=1+ri(H); int d=deltaPair(p); doPair(p,d); if(Efull()!=E){printf("DELTA BAD\n");ok=0;} }
    if(!ok){printf("VERIFY FAIL\n");return 1;} }
  for(int i=1;i<=H;i++) f[i]=(ri(2)?1:-1); buildFromFree(f); computeC(); noteBest();
  memcpy(curf,f,sizeof(curf)); curE=bestE; long runs=0;
  while(1){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>=tl)break;
    int tf[H+2]; memcpy(tf,curf,sizeof(tf));
    int np=1+ri(q+1); for(int t=0;t<np;t++) tf[1+ri(H)]*=-1;
    buildFromFree(tf); computeC(); noteBest(); tabuRun(3000,t0,tl); runs++;
    if(bestE<curE){ memcpy(curf,best,sizeof(curf)); freeFromA(curf); curE=bestE; }
  }
  printf("smode %d bestE %ld runs %ld time %.2f\n",smode,bestE,runs,(double)(clock()-t0)/CLOCKS_PER_SEC);
  char nm[32]; sprintf(nm,"sk_%d.txt",smode);
  FILE*fp=fopen(nm,"w"); for(int i=1;i<=N;i++) fputc(best[i]>0?'+':'-',fp); fputc('\n',fp); fclose(fp);
  return 0;
}
