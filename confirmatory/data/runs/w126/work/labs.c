#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
#define OFF N
static int buf[3*N+2];
static int C[N];
static int tabu[N];
static long long delta[N];
static int besta[N];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void recomputeC(void){
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+= buf[OFF+i]*buf[OFF+i+k]; C[k]=c; }
}
static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void flip(int i){
  int a0=buf[OFF+i];
  for(int k=1;k<N;k++){ int s=buf[OFF+i-k]+buf[OFF+i+k]; if(s) C[k]-=2*a0*s; }
  buf[OFF+i]=-a0;
}
static void deltas(void){
  for(int i=0;i<N;i++){
    long long de=0; int a0=buf[OFF+i];
    for(int k=1;k<N;k++){
      int s=buf[OFF+i-k]+buf[OFF+i+k];
      if(s) de += 4LL*s*s - 4LL*C[k]*a0*s;
    }
    delta[i]=de;
  }
}

int main(int argc,char**argv){
  double tl = argc>1? atof(argv[1]) : 60.0;
  int tenLo = argc>2? atoi(argv[2]) : 8;
  int tenHi = argc>3? atoi(argv[3]) : 16;
  int noImpLim = argc>4? atoi(argv[4]) : 4000;
  clock_t t0=clock();
  long long bestGlobal=1LL<<60;
  long iters=0, restarts=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
     for(int i=0;i<N;i++) buf[OFF+i]= (rnd()&1)?1:-1;
     recomputeC();
     long long E=energy();
     memset(tabu,0,sizeof tabu);
     long long lastImp=0;
     for(long it=1; ; it++){
        if((it&1023)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC >= tl) break;
        deltas();
        int bj=-1; long long bd=1LL<<60;
        for(int i=0;i<N;i++){
           long long d=delta[i];
           if(d<bd){
             if(tabu[i]>it && E+d>=bestGlobal) continue;
             bd=d; bj=i;
           }
        }
        if(bj<0){ // all tabu
          bj=(int)(rnd()%N); bd=delta[bj];
        }
        flip(bj);
        E+=bd;
        tabu[bj]= it + tenLo + (int)(rnd()%(tenHi-tenLo+1));
        iters++;
        if(E<bestGlobal){
           bestGlobal=E; lastImp=it;
           for(int i=0;i<N;i++) besta[i]=buf[OFF+i];
        }
        if(it-lastImp>noImpLim) break;
     }
     restarts++;
  }
  fprintf(stderr,"E=%lld iters=%ld restarts=%ld time=%.2f\n",bestGlobal,iters,restarts,(double)(clock()-t0)/CLOCKS_PER_SEC);
  for(int i=0;i<N;i++) putchar(besta[i]>0?'+':'-');
  putchar('\n');
  return 0;
}
