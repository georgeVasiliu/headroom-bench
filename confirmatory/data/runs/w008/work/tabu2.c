#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int a[N], C[N], P[N], T[N], dE[N];
static long long E;
static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)((rnd64()>>20)%(unsigned)m); }
static long long compute(void){ long long e=0; for(int k=1;k<N;k++){int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c;} return e; }
static inline void do_flip(int i){
  int ai=a[i];
  for(int k=1;k<N;k++){
    int s=0; if(i+k<N) s+=a[i+k]; if(i-k>=0) s+=a[i-k];
    C[k]+= -2*ai*s;
  }
  a[i]=-ai;
}
static void evalall(void){
  for(int j=0;j<N;j++){
    int m = j<N-1-j? j : N-1-j;
    int sP=0,sT=0;
    for(int d=1;d<=m;d++){ sP+=C[d]*(a[j-d]+a[j+d]); sT+=a[j-d]*a[j+d]; }
    for(int d=m+1;d<=j;d++) sP+=C[d]*a[j-d];
    for(int d=m+1;j+d<N;d++) sP+=C[d]*a[j+d];
    P[j]=sP; T[j]=sT;
    dE[j] = -4*a[j]*sP + 4*(N-1) + 8*sT;
  }
}
static int best_a[N]; static long long bestE;
static void save(const char*p){ FILE*f=fopen(p,"w"); for(int i=0;i<N;i++) fputc(best_a[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc,char**argv){
  rs = argc>1?strtoull(argv[1],0,10):12345; if(!rs) rs=1;
  double TL = argc>2?atof(argv[2]):20.0;
  int tmin = argc>3?atoi(argv[3]):5;
  int tmax = argc>4?atoi(argv[4]):15;
  int stall = argc>5?atoi(argv[5]):3000;
  static int tabu_until[N];
  bestE=1LL<<62;
  clock_t t0=clock();
  long long iters=0, restarts=0;
  int check = getenv("CHECK")!=0;
  while(1){
    restarts++;
    for(int i=0;i<N;i++) a[i]=(rnd64()&1)?1:-1;
    E=compute();
    for(int i=0;i<N;i++) tabu_until[i]=0;
    long long lastImp=0; long long it=0;
    while(1){
      it++; iters++;
      evalall();
      if(check){ long long E2=compute(); if(E2!=E){printf("DRIFT %lld %lld\n",E,E2); E=E2;} }
      int bi=0; long long bd=1LL<<62;
      for(int i=0;i<N;i++){
        if(tabu_until[i]>it && !(E+dE[i]<bestE)) continue;
        if(dE[i]<bd){ bd=dE[i]; bi=i; }
      }
      do_flip(bi); E+=bd;
      tabu_until[bi] = (int)(it + tmin + rndint(tmax-tmin+1));
      if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); lastImp=it; if(getenv("VERB")) fprintf(stderr,"it=%lld E=%lld F=%.4f\n",it,E,(double)N*N/(2.0*E)); }
      if(it-lastImp>stall) break;
      if(((double)(clock()-t0))/CLOCKS_PER_SEC > TL) goto done;
    }
  }
done:
  save("/work/best.txt");
  printf("iters=%lld restarts=%lld bestE=%lld F=%.4f\n",iters,restarts,bestE,(double)N*N/(2.0*bestE));
  return 0;
}
