#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int a[N], C[N], dE[N];
static long long E;
static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)((rnd64()>>20)%(unsigned)m); }
static long long compute(void){ long long e=0; for(int k=1;k<N;k++){int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c;} return e; }
static inline void do_flip(int i){
  int ai=a[i];
  for(int k=1;k<N;k++){ int s=0; if(i+k<N) s+=a[i+k]; if(i-k>=0) s+=a[i-k]; C[k]+= -2*ai*s; }
  a[i]=-ai;
}
static void evalall(void){
  for(int j=0;j<N;j++){
    int m = j<N-1-j? j : N-1-j;
    int sP=0,sT=0;
    for(int d=1;d<=m;d++){ sP+=C[d]*(a[j-d]+a[j+d]); sT+=a[j-d]*a[j+d]; }
    for(int d=m+1;d<=j;d++) sP+=C[d]*a[j-d];
    for(int d=m+1;j+d<N;d++) sP+=C[d]*a[j+d];
    dE[j] = -4*a[j]*sP + 4*(N-1) + 8*sT;
  }
}
static int best_a[N]; static long long bestE;
static void save(const char*p){ FILE*f=fopen(p,"w"); for(int i=0;i<N;i++) fputc(best_a[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
// pair polish: steepest descent over single and pair flips
static void polish(void){
  int improved=1;
  while(improved){
    improved=0;
    // single
    evalall();
    int bi=0; long long bd=0;
    for(int i=0;i<N;i++) if(dE[i]<bd){bd=dE[i];bi=i;}
    if(bd<0){ do_flip(bi); E+=bd; improved=1; continue; }
    // pairs
    long long bestpair=0; int pi=-1,pj=-1;
    for(int i=0;i<N;i++){
      do_flip(i);
      evalall();
      for(int j=i+1;j<N;j++){ long long d2=dE[j]; if(d2<bestpair){bestpair=d2;pi=i;pj=j;} }
      do_flip(i);
    }
    if(pi>=0){ do_flip(pi); do_flip(pj); E=compute(); improved=1; }
  }
}
int main(int argc,char**argv){
  rs = argc>1?strtoull(argv[1],0,10):12345; if(!rs) rs=1;
  double TL = argc>2?atof(argv[2]):20.0;
  static int tabu_until[N];
  bestE=1LL<<62;
  clock_t t0=clock();
  long long iters=0, restarts=0, it=0;
  while(1){
    restarts++;
    // choose start
    if(restarts==1 || rndint(10)<2){
      for(int i=0;i<N;i++) a[i]=(rnd64()&1)?1:-1;
    } else {
      memcpy(a,best_a,sizeof a);
      int pert = 3+rndint(15);
      for(int q=0;q<pert;q++){int z=rndint(N); a[z]=-a[z];}
    }
    E=compute();
    int tlo = 2+rndint(10), thi = tlo + rndint(8);
    for(int i=0;i<N;i++) tabu_until[i]=0;
    long long lastImp=it; long long startIt=it;
    while(1){
      it++; iters++;
      evalall();
      int bi=0; long long bd=1LL<<62;
      for(int i=0;i<N;i++){
        if(tabu_until[i]>it && !(E+dE[i]<bestE)) continue;
        if(dE[i]<bd){ bd=dE[i]; bi=i; }
      }
      do_flip(bi); E+=bd;
      tabu_until[bi] = (int)(it + tlo + rndint(thi-tlo+1));
      if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); lastImp=it; save("/work/best_t3.txt");
        if(getenv("VERB")) fprintf(stderr,"it=%lld E=%lld F=%.4f\n",it,E,(double)N*N/(2.0*E)); }
      if(it-lastImp > 30000 || it-startIt > 300000) break;
      if(((double)(clock()-t0))/CLOCKS_PER_SEC > TL) goto done;
    }
  }
done:
  // final polish of best
  memcpy(a,best_a,sizeof a); E=compute(); polish();
  if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save("/work/best_t3.txt"); }
  save("/work/best_t3.txt");
  printf("iters=%lld restarts=%lld bestE=%lld F=%.4f\n",iters,restarts,bestE,(double)N*N/(2.0*bestE));
  return 0;
}
