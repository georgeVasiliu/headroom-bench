#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178

static int a[N];
static int C[N];
static long E;
static int tabu[N];
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void recompute(void){
  E=0;
  for(int k=1;k<N;k++){
    int c=0;
    for(int i=0;i+k<N;i++) c += a[i]*a[i+k];
    C[k]=c; E += (long)c*c;
  }
}

/* delta of flipping j */
static inline long delta(int j){
  long g=0; int cnt=0;
  int aj=a[j];
  for(int k=1;k<N;k++){
    int s=0;
    if(j-k>=0) s+=a[j-k];
    if(j+k<N) s+=a[j+k];
    if(s) { g += (long)C[k]*s; if(s==2||s==-2) cnt++; }
  }
  return -4L*aj*g + 16L*cnt;
}

static void apply(int j){
  long d=delta(j);
  for(int k=1;k<N;k++){
    int s=0;
    if(j-k>=0) s+=a[j-k];
    if(j+k<N) s+=a[j+k];
    C[k] += -2*a[j]*s;
  }
  a[j]=-a[j];
  E+=d;
}

static int best_a[N]; static long bestE;

static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fputc(best_a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  long iters = argc>1? atol(argv[1]):1000000;
  long seed = argc>2? atol(argv[2]):12345;
  rs = seed*2654435761ULL+1;
  bestE = 1L<<60;
  long total=0;
  long stall=0;
  int restart_count=0;
  while(total<iters){
    /* random init */
    for(int i=0;i<N;i++) a[i] = (rnd()&1)?1:-1;
    recompute();
    memset(tabu,0,sizeof tabu);
    long iter=0;
    long localbest=E;
    int sinceimp=0;
    while(total<iters){
      total++; iter++;
      long bd=1L<<60; int bj=-1;
      for(int j=0;j<N;j++){
        long d=delta(j);
        if(tabu[j]>iter && E+d>=bestE) continue; /* tabu unless aspiration */
        if(d<bd || (d==bd && (rnd()&1))){ bd=d; bj=j; }
      }
      if(bj<0){ /* all tabu: pick best anyway */
        for(int j=0;j<N;j++){ long d=delta(j); if(d<bd){bd=d;bj=j;} }
      }
      apply(bj);
      tabu[bj] = iter + 8 + (int)(rnd()%10);
      if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save("/work/s/best.txt"); 
        printf("E=%ld iter=%ld total=%ld\n",E,iter,total); fflush(stdout); sinceimp=0; }
      else sinceimp++;
      if(E<localbest) localbest=E;
      if(sinceimp> 60000 || iter> 400000) break;
    }
    restart_count++;
  }
  printf("final best E=%ld score=%lld\n",bestE,(long long)(15842000000LL/bestE));
  return 0;
}
