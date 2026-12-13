#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 178
#define OFF N
static int buf[3*N+2];
static int C[N];
static long long delta[N];
static int tabu[N];
static int gbesta[N], cura[N];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static double rnd01(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static void recomputeC(void){ for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=buf[OFF+i]*buf[OFF+i+k]; C[k]=c; } }
static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void flip(int i){ int a0=buf[OFF+i]; int*p=buf+OFF+i; for(int k=1;k<N;k++){ int s=p[-k]+p[k]; if(s) C[k]-=2*a0*s; } p[0]=-a0; }
static inline long long dE(int i){ long long de=0; int a0=buf[OFF+i]; int*p=buf+OFF+i; int m=i<N-1-i?i:N-1-i; int k;
  for(k=1;k<=m;k++){ int s=p[-k]+p[k]; if(s) de+=4LL*s*s-4LL*C[k]*a0*s; }
  for(;k<=i;k++){ int s=p[-k]; de+=4LL-4LL*C[k]*a0*s; }
  for(;k<=N-1-i;k++){ int s=p[k]; de+=4LL-4LL*C[k]*a0*s; } return de; }
static void deltas(void){ for(int i=0;i<N;i++) delta[i]=dE(i); }
static void save(const char*path){ FILE*f=fopen(path,"w"); for(int i=0;i<N;i++) fputc(gbesta[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void setseq(const int*s){ for(int i=0;i<N;i++) buf[OFF+i]=s[i]; }
static void getseq(int*s){ for(int i=0;i<N;i++) s[i]=buf[OFF+i]; }
static void perturb(int*src,int p){ setseq(src); for(int t=0;t<p;t++){ int i=(int)(rnd()%N); buf[OFF+i]=-buf[OFF+i]; } }

static long long bestGlobal; static long iters; static clock_t t0; static double TL; static const char*OUT;
static void report(long long E){
  if(E<bestGlobal){ bestGlobal=E; getseq(gbesta); save(OUT);
    fprintf(stderr,"E=%lld t=%.1f\n",E,(double)(clock()-t0)/CLOCKS_PER_SEC); }
}
/* tabu search from current buf; returns best energy found in run; leaves buf at end point, curbest in out */
static long long tabuRun(int stag,int tenLo,int tenHi,int*bestSeq,long long*outE){
  memset(tabu,0,sizeof tabu);
  long long E=energy(), runBest=E; long lastImp=0;
  getseq(bestSeq);
  for(long it=1;;it++){
    if((it&511)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>=TL) break;
    deltas();
    int bj=-1; long long bd=1LL<<60; int ties=0;
    for(int i=0;i<N;i++){ long long d=delta[i];
      if(d<=bd){ if(tabu[i]>it && E+d>=bestGlobal) continue;
        if(d<bd){bd=d;bj=i;ties=1;} else {ties++; if((long long)(rnd()%(unsigned)ties)==0) bj=i;} } }
    if(bj<0){ bj=(int)(rnd()%N); bd=delta[bj]; }
    flip(bj); E+=bd; iters++;
    tabu[bj]= it + tenLo + (int)(rnd()%(tenHi-tenLo+1));
    if(E<runBest){ runBest=E; lastImp=it; getseq(bestSeq); report(E); }
    if(it-lastImp>stag) break;
  }
  *outE=E; return runBest;
}
int main(int argc,char**argv){
  TL = argc>1? atof(argv[1]):60.0;
  int mode = argc>2? atoi(argv[2]):0;
  int tenLo = argc>3? atoi(argv[3]):8, tenHi = argc>4? atoi(argv[4]):16;
  int stag = argc>5? atoi(argv[5]):3000;
  int pmax = argc>6? atoi(argv[6]):12;
  double T = argc>7? atof(argv[7]):0.0;
  OUT = argc>8? argv[8]:"/work/best.txt";
  const char*seedf = argc>9? argv[9]:"/work/leg.txt";
  rs ^= (unsigned long long)(time(NULL)^(getpid()*2654435761u));
  FILE*fs=fopen(seedf,"r"); char tmp[1000];
  int seed[N];
  if(fs&&fscanf(fs,"%s",tmp)==1){ for(int i=0;i<N;i++) seed[i]=tmp[i]=='+'?1:-1; fclose(fs);} 
  else for(int i=0;i<N;i++) seed[i]=(i&1)?1:-1;
  t0=clock(); iters=0;
  setseq(seed); recomputeC(); bestGlobal=energy(); getseq(gbesta); save(OUT);
  fprintf(stderr,"seed E=%lld\n",bestGlobal);
  if(mode==0){ /* SA */
    long long E=bestGlobal; int bs[N]; getseq(bs); long long bE=E;
    double t=T>0?T:40.0; long long sinceImp=0; long it=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<TL){
      for(int rep=0;rep<2000;rep++){
        int i=(int)(rnd()%N); long long d=dE(i);
        if(d<=0 || rnd01()<exp(-(double)d/t)){ flip(i); E+=d; iters++;
          if(E<bE){ bE=E; getseq(bs); report(E); sinceImp=0;} else sinceImp++; }
      }
      t*=0.995; if(t<1.0) t=1.0;
      if(sinceImp>2000000){ /* reheat */ t=20.0; setseq(bs); recomputeC(); E=bE; sinceImp=0; }
      if((iters&65535)==0 && E<bE+200) {}
    }
    fprintf(stderr,"FINAL SA E=%lld iters=%ld t=%.1f\n",bestGlobal,iters,(double)(clock()-t0)/CLOCKS_PER_SEC);
    return 0;
  }
  /* ILS with tabu descent */
  int cur[N], bs[N]; long long curE=bestGlobal, runE;
  getseq(cur);
  long long stall=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<TL){
    int p=1+(int)(rnd()%(unsigned)pmax);
    perturb(cur,p); recomputeC();
    long long rE=tabuRun(stag,tenLo,tenHi,bs,&runE);
    /* accept rule: record-to-record with T */
    if(rE<=curE || (T>0 && rnd01()<exp(-(double)(rE-curE)/T))){ curE=rE; setseq(bs); }
    else if(rnd01()<0.02){ curE=bestGlobal; setseq(gbesta); }
    if(rE<bestGlobal) stall=0; else stall++;
    if(stall>300){ setseq(gbesta); curE=bestGlobal; stall=0; }
  }
  fprintf(stderr,"FINAL ILS E=%lld iters=%ld t=%.1f\n",bestGlobal,iters,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
