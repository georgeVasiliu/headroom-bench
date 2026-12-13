#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int A[N+1][N+1];
static int x[N+1];
static long long g[N+1];
static int nd[N+1];
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline double rndd(){ return (rnd()>>11)*(1.0/9007199254740992.0);}

static long long energy(int *xx){
  long long e=0; int i,j;
  for(i=1;i<=N;i++) for(j=1;j<=N;j++) e+=(long long)A[i][j]*xx[i]*xx[j];
  return e;
}
static void compute_g(int *xx){
  int i,j; for(i=1;i<=N;i++) g[i]=0;
  for(i=1;i<=N;i++){ long long s=0; for(j=1;j<=N;j++) s+=(long long)A[i][j]*xx[j]; g[i]=s; }
}
int main(int argc,char**argv){
  int d,i,j;
  for(d=1;d<=N;d++) nd[d]=N/d;
  memset(A,0,sizeof(A));
  for(d=1;d<=N;d++){
    for(i=d;i<=N;i+=d) for(j=d;j<=N;j+=d){
      int mx = i>j?i:j;
      A[i][j] += nd[d] - mx/d + 1;
    }
  }
  long long bestE = -1; int bestx[N+1];
  // start from file if given
  if(argc>2){
    FILE*f=fopen(argv[2],"r"); int k=0; if(f){ char c; while((c=fgetc(f))!=EOF){ if(c=='+'){x[++k]=1;} else if(c=='-'){x[++k]=-1;} if(k==N)break;} fclose(f);} 
    if(k<N){fprintf(stderr,"no data\n"); for(i=1;i<=N;i++) x[i] = (rnd()&1)?1:-1;}
  } else { for(i=1;i<=N;i++) x[i] = (rnd()&1)?1:-1; }
  // verify A consistent
  { long long e=energy(x); compute_g(x); long long e2=0; for(i=1;i<=N;i++) e2+=(long long)x[i]*g[i]; if(e!=e2) fprintf(stderr,"MISMATCH %lld %lld\n",e,e2); }
  double TL = atof(argv[1]);
  clock_t start=clock();
  long long iters=0;
  double T=200.0;
  for(i=1;i<=N;i++){bestx[i]=x[i];}
  bestE=energy(x);
  while((double)(clock()-start)/CLOCKS_PER_SEC < TL){
    T=300.0;
    int r;
    for(r=0;r<400;r++){ // temperature steps
      int s;
      int nsweeps = 300;
      for(s=0;s<nsweeps;s++){
        int t;
        for(t=0;t<200;t++){
          i = 1 + (int)(rnd()%N);
          long long delta = -4LL*x[i]*g[i] + 4LL*A[i][i];
          iters++;
          if(delta<=0 || rndd() < exp(-(double)delta/T)){
            long long dx = -2LL*x[i];
            for(j=1;j<=N;j++) g[j] += dx*A[i][j];
            x[i]=-x[i];
          }
        }
      }
      T*=0.955;
    }
    long long e=energy(x);
    if(bestE<0||e<bestE){ bestE=e; for(i=1;i<=N;i++)bestx[i]=x[i];
      printf("best %lld  (iters %lld, t=%.1f)\n",bestE,iters,(double)(clock()-start)/CLOCKS_PER_SEC); fflush(stdout);
      FILE*f=fopen("best.txt","w"); for(i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
    }
    // restart from best with random perturbation
    for(i=1;i<=N;i++) x[i]=bestx[i];
    int k = 5 + (int)(rnd()%40);
    for(j=0;j<k;j++){ i=1+(int)(rnd()%N); x[i]=-x[i]; }
    compute_g(x);
  }
  printf("FINAL %lld\n",bestE);
  return 0;
}
