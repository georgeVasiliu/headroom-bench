#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
#define OFF N
static int buf[3*N+2];
static int C[N];
static long long delta[N];
static int tabu[N];
static int gbesta[N];
static int seeda[N];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void recomputeC(void){
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+= buf[OFF+i]*buf[OFF+i+k]; C[k]=c; }
}
static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void flip(int i){
  int a0=buf[OFF+i]; int *p=buf+OFF+i;
  for(int k=1;k<N;k++){ int s=p[-k]+p[k]; if(s) C[k]-=2*a0*s; }
  p[0]=-a0;
}
static void deltas(void){
  for(int i=0;i<N;i++){
    long long de=0; int a0=buf[OFF+i]; int *p=buf+OFF+i;
    int m = i<N-1-i? i : N-1-i; int k;
    for(k=1;k<=m;k++){ int s=p[-k]+p[k]; if(s) de += 4LL*s*s - 4LL*C[k]*a0*s; }
    for(;k<=i;k++){ int s=p[-k]; de += 4LL - 4LL*C[k]*a0*s; }
    for(;k<=N-1-i;k++){ int s=p[k]; de += 4LL - 4LL*C[k]*a0*s; }
    delta[i]=de;
  }
}
static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fputc(gbesta[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void perturbFrom(const int*src,int p){
  for(int i=0;i<N;i++) buf[OFF+i]=src[i];
  for(int t=0;t<p;t++){ int i=(int)(rnd()%N); buf[OFF+i]=-buf[OFF+i]; }
}

int main(int argc,char**argv){
  double tl = argc>1? atof(argv[1]) : 60.0;
  int tenLo = argc>2? atoi(argv[2]) : 8;
  int tenHi = argc>3? atoi(argv[3]) : 16;
  int stag  = argc>4? atoi(argv[4]) : 2000;
  int pmin  = argc>5? atoi(argv[5]) : 1;
  int pmax  = argc>6? atoi(argv[6]) : 8;
  const char* out = argc>7? argv[7] : "/work/best.txt";
  const char* seedf = argc>8? argv[8] : "/work/leg.txt";
  FILE*fs=fopen(seedf,"r"); char tmp[1000];
  if(fs){ if(fscanf(fs,"%s",tmp)==1){ for(int i=0;i<N;i++) seeda[i]= tmp[i]=='+'?1:-1; } fclose(fs); }
  else for(int i=0;i<N;i++) seeda[i]=(i&1)?1:-1;
  clock_t t0=clock();
  long long bestGlobal=1LL<<60, E;
  long iters=0, restarts=0;
  for(int i=0;i<N;i++) gbesta[i]=seeda[i];
  { for(int i=0;i<N;i++) buf[OFF+i]=seeda[i]; recomputeC(); bestGlobal=energy(); }
  save(out);
  fprintf(stderr,"seed E=%lld\n",bestGlobal);
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
     if(restarts==0){ for(int i=0;i<N;i++) buf[OFF+i]=seeda[i]; }
     else { int p=pmin+(int)(rnd()%(pmax-pmin+1)); perturbFrom(gbesta,p); }
     recomputeC(); E=energy();
     memset(tabu,0,sizeof tabu);
     long long lastImp=0, runBest=E;
     for(long it=1;;it++){
        if((it&511)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC >= tl) break;
        deltas();
        int bj=-1; long long bd=1LL<<60; int ties=0;
        for(int i=0;i<N;i++){
           long long d=delta[i];
           if(d<=bd){
             if(tabu[i]>it && E+d>=bestGlobal) continue;
             if(d<bd){ bd=d; bj=i; ties=1; }
             else { ties++; if((long long)(rnd()%(unsigned)ties)==0) bj=i; }
           }
        }
        if(bj<0){ bj=(int)(rnd()%N); bd=delta[bj]; }
        flip(bj); E+=bd; iters++;
        tabu[bj]= it + tenLo + (int)(rnd()%(tenHi-tenLo+1));
        if(E<runBest) { runBest=E; lastImp=it; }
        if(E<bestGlobal){ bestGlobal=E; for(int i=0;i<N;i++) gbesta[i]=buf[OFF+i]; save(out);
           fprintf(stderr,"E=%lld t=%.1f it=%ld\n",E,(double)(clock()-t0)/CLOCKS_PER_SEC,iters); }
        if(it-lastImp>stag) break;
     }
     restarts++;
  }
  fprintf(stderr,"FINAL E=%lld iters=%ld restarts=%ld time=%.2f\n",bestGlobal,iters,restarts,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
