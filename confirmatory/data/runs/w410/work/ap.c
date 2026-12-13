#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
static int A[N][N];
static int K[N+1];
static int x[N], g[N];
static int tabu[N];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
int main(int argc,char**argv){
  for(int d=1;d<=N;d++) K[d]=N/d;
  memset(A,0,sizeof(A));
  for(int d=1;d<=N;d++){
    int k=K[d];
    for(int a=1;a<=k;a++)for(int b=1;b<=k;b++){
      int m=a>b?a:b;
      A[a*d-1][b*d-1]+= k-m+1;
    }
  }
  long long bestE=1LL<<62; int bestx[N];
  // evaluate helper
  int iters = argc>1?atoi(argv[1]):200;
  long long totalit = argc>2?atoll(argv[2]):200000;
  for(int r=0;r<iters;r++){
    // random init
    for(int i=0;i<N;i++) x[i]= (rnd()&1)?1:-1;
    // compute g
    for(int i=0;i<N;i++){int s=0;const int*row=A[i];for(int j=0;j<N;j++) if(j!=i) s+=row[j]*x[j]; g[i]=s;}
    long long E=0; for(int i=0;i<N;i++) E+= (long long)A[i][i] + (long long)x[i]*g[i];
    for(int i=0;i<N;i++) tabu[i]=0;
    long long curbest=E;
    int tenure = 8 + (int)(rnd()%12);
    for(long long it=0; it<totalit; it++){
      int bi=-1; long long bd=1LL<<62;
      for(int i=0;i<N;i++){
        long long d = -4LL*x[i]*g[i];
        if(tabu[i]>it && E+d>=curbest) continue; // aspiration only if improves best
        if(d<bd){bd=d;bi=i;}
      }
      if(bi<0){ // all tabu
        for(int i=0;i<N;i++){long long d=-4LL*x[i]*g[i]; if(d<bd){bd=d;bi=i;}}
      }
      int i=bi; int xi=x[i];
      E+=bd; x[i]=-xi;
      for(int j=0;j<N;j++) if(j!=i) g[j]+= -2*xi*A[j][i];
      tabu[i]= it + tenure + (int)(rnd()%10);
      if(E<curbest){curbest=E; if(E<bestE){bestE=E; memcpy(bestx,x,sizeof(x));
          printf("restart %d it %lld E %lld\n",r,it,E); fflush(stdout);
          FILE*f=fopen("best.txt","w"); for(int q=0;q<N;q++) fputc(x[q]>0?'+':'-',f); fclose(f);
        }}
    }
  }
  printf("BEST %lld\n",bestE);
  return 0;
}
