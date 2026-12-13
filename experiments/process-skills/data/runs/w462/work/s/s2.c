#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static signed char a[N];
static int C[N];
static long E;
static int D[N];
static int tabu[N];
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static long recompute(void){
  long e=0;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;e+=(long)c*c;}
  return e;
}

static inline void deltas(int *D){
  for(int j=0;j<N;j++){
    int m = j < N-1-j ? j : N-1-j;
    int g=0,c2=0,k;
    const signed char *pl=a+j-1, *pr=a+j+1;
    for(k=1;k<=m;k++){ int x=*pl--, y=*pr++; g += C[k]*(x+y); c2 += (x==y); }
    if(j>m){ for(k=m+1;k<=j;k++) g += C[k]*a[j-k]; }
    else   { for(k=m+1;k<N-j;k++) g += C[k]*a[j+k]; }
    D[j] = -4*a[j]*g + 16*c2 + 4*(j>m? 2*j-(N-1) : (N-1)-2*j);
  }
}

static inline void apply(int j,int dj){
  int aj=a[j];
  for(int k=1;k<N;k++){
    int s=0;
    if(j-k>=0) s+=a[j-k];
    if(j+k<N) s+=a[j+k];
    C[k] += -2*aj*s;
  }
  a[j]=-aj; E+=dj;
}

static signed char best_a[N]; static long bestE; static int havebest=0;

static void save(void){
  FILE*f=fopen("/work/solution.txt","w");
  for(int i=0;i<N;i++) fputc(best_a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  f=fopen("/work/s/best.txt","w");
  for(int i=0;i<N;i++) fputc(best_a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  double tlim = argc>1? atof(argv[1]):10.0;
  long seed = argc>2? atol(argv[2]):12345;
  int tmin = argc>3? atoi(argv[3]):8;
  int trange = argc>4? atoi(argv[4]):12;
  int patt = argc>5? atoi(argv[5]):0;
  long target = argc>6? atol(argv[6]):200000;
  long stallmax = argc>7? atol(argv[7]):150000;
  rs = (unsigned long long)seed*88172645463325252ULL+12345ULL;
  if(!rs) rs=1;
  bestE = 1L<<50; havebest=0;
  clock_t t0=clock();
  long total=0, bestiter=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
    if(havebest && patt){ /* perturb best */
      memcpy(a,best_a,sizeof a);
      int f = 2 + (int)(rnd()%8);
      for(int i=0;i<f;i++) a[rnd()%N] = -a[rnd()%N];
      E=recompute();
    } else {
      for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
      E=recompute();
    }
    memset(tabu,0,sizeof tabu);
    long iter=0, stall=0;
    while(iter<target && stall<stallmax){
      if(((iter&1023)==0) && ((double)(clock()-t0)/CLOCKS_PER_SEC > tlim)) break;
      iter++; total++;
      deltas(D);
      int bd=1<<29, bj=-1;
      for(int j=0;j<N;j++){
        int d=D[j];
        if(tabu[j]>iter && E+d>=bestE) continue;
        if(d<bd || (d==bd && (rnd()&1))){ bd=d; bj=j; }
      }
      if(bj<0){ for(int j=0;j<N;j++) if(D[j]<bd){bd=D[j];bj=j;} }
      apply(bj,D[bj]);
      tabu[bj] = iter + tmin + (int)(rnd()%trange);
      if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save(); havebest=1; stall=0;
        printf("E=%ld iter=%ld total=%ld\n",E,iter,total); fflush(stdout);}
      else stall++;
    }
  }
  printf("BEST E=%ld  score=%lld  total_iters=%ld\n",bestE,(long long)(15842000000LL/bestE),total);
  return 0;
}
