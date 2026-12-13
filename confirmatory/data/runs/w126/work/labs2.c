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
static int gbesta[N];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void recomputeC(void){
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+= buf[OFF+i]*buf[OFF+i+k]; C[k]=c; }
}
static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void flip(int i){
  int a0=buf[OFF+i];
  int *p=buf+OFF+i;
  for(int k=1;k<N;k++){ int s=p[-k]+p[k]; if(s) C[k]-=2*a0*s; }
  p[0]=-a0;
}
static void deltas(void){
  for(int i=0;i<N;i++){
    long long de=0; int a0=buf[OFF+i]; int *p=buf+OFF+i;
    int m = i<N-1-i? i : N-1-i;
    int k;
    for(k=1;k<=m;k++){ int s=p[-k]+p[k]; if(s) de += 4LL*s*s - 4LL*C[k]*a0*s; }
    for(;k<=i;k++){ int s=p[-k]; de += 4LL - 4LL*C[k]*a0*s; }
    for(;k<=N-1-i;k++){ int s=p[k]; de += 4LL - 4LL*C[k]*a0*s; }
    delta[i]=de;
  }
}
static void save(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<N;i++) fputc(gbesta[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  double tl = argc>1? atof(argv[1]) : 60.0;
  int tenLo = argc>2? atoi(argv[2]) : 8;
  int tenHi = argc>3? atoi(argv[3]) : 16;
  int noImpLim = argc>4? atoi(argv[4]) : 20000;
  int mode = argc>5? atoi(argv[5]) : 0;
  clock_t t0=clock();
  long long bestGlobal=1LL<<60;
  long iters=0, restarts=0;
  int haveGB=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
     if(mode==1 && haveGB){
        for(int i=0;i<N;i++) buf[OFF+i]=gbesta[i];
        int nfl = 1 + (int)(rnd()%8);
        for(int t=0;t<nfl;t++){ int i=(int)(rnd()%N); buf[OFF+i]=-buf[OFF+i]; }
     } else {
        for(int i=0;i<N;i++) buf[OFF+i]= (rnd()&1)?1:-1;
     }
     recomputeC();
     long long E=energy();
     memset(tabu,0,sizeof tabu);
     long long lastImp=0;
     long long runBest=E;
     for(long it=1; ; it++){
        if((it&511)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC >= tl) break;
        deltas();
        int bj=-1; long long bd=1LL<<60;
        for(int i=0;i<N;i++){
           long long d=delta[i];
           if(d<bd){
             if(tabu[i]>it && E+d>=bestGlobal) continue;
             bd=d; bj=i;
           }
        }
        if(bj<0){ bj=(int)(rnd()%N); bd=delta[bj]; }
        flip(bj);
        E+=bd;
        tabu[bj]= it + tenLo + (int)(rnd()%(tenHi-tenLo+1));
        iters++;
        if(E<runBest) runBest=E;
        if(E<bestGlobal){
           bestGlobal=E; lastImp=it; haveGB=1;
           for(int i=0;i<N;i++) gbesta[i]=buf[OFF+i];
           save();
           fprintf(stderr,"E=%lld it=%ld restarts=%ld t=%.1f\n",bestGlobal,iters,restarts,(double)(clock()-t0)/CLOCKS_PER_SEC);
        }
        if(it-lastImp>noImpLim) break;
     }
     restarts++;
  }
  fprintf(stderr,"FINAL E=%lld iters=%ld restarts=%ld time=%.2f\n",bestGlobal,iters,restarts,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
