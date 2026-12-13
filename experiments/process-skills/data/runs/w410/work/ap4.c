#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
static int A[N][N];
static int K[N+1];
static int x[N], g[N], tabu[N];
static long long bestE=1LL<<62; static int bestx[N];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static double TL=100.0;
static double now(){return (double)clock()/CLOCKS_PER_SEC;}
static void save(){
  FILE*f=fopen("best.txt","w"); for(int q=0;q<N;q++) fputc(bestx[q]>0?'+':'-',f); fclose(f);
}
static void initg(){
  for(int i=0;i<N;i++){int s=0;const int*row=A[i];for(int j=0;j<N;j++) if(j!=i) s+=row[j]*x[j]; g[i]=s;}
}
static long long curE(){
  long long E=0; for(int i=0;i<N;i++) E+= (long long)A[i][i] + (long long)x[i]*g[i]; return E;
}
static long long tabu_run(long long iters,int tenlo,int tenhi){
  initg();
  long long E=curE();
  long long be=E; int bx[N]; memcpy(bx,x,sizeof(x));
  for(int i=0;i<N;i++) tabu[i]=0;
  int tenure = tenlo + (int)(rnd()%(tenhi-tenlo+1));
  for(long long it=0; it<iters; it++){
    int bi=-1; long long bd=1LL<<62;
    for(int i=0;i<N;i++){
      long long d=-4LL*x[i]*g[i];
      if(tabu[i]>it && E+d>=be) continue;
      if(d<bd){bd=d;bi=i;}
    }
    if(bi<0){for(int i=0;i<N;i++){long long d=-4LL*x[i]*g[i]; if(d<bd){bd=d;bi=i;}}}
    int i=bi; int xi=x[i];
    E+=bd; x[i]=-xi;
    for(int j=0;j<N;j++) if(j!=i) g[j]+= -2*xi*A[j][i];
    tabu[i]= (int)(it + tenure + rnd()%8);
    if(E<be){be=E; memcpy(bx,x,sizeof(x));}
  }
  memcpy(x,bx,sizeof(x));
  return be;
}
int main(int argc,char**argv){
  if(argc>1) TL=atof(argv[1]);
  if(argc>2) rs=strtoull(argv[2],0,10)*2654435761ULL+12345ULL;
  for(int d=1;d<=N;d++) K[d]=N/d;
  memset(A,0,sizeof(A));
  for(int d=1;d<=N;d++){
    int k=K[d];
    for(int a=1;a<=k;a++)for(int b=1;b<=k;b++){
      int m=a>b?a:b; A[a*d-1][b*d-1]+= k-m+1;
    }
  }
  FILE*f=fopen("best.txt","r");
  if(f){int i=0;int c;while((c=fgetc(f))!=EOF&&i<N){if(c=='+')bestx[i++]=1;else if(c=='-')bestx[i++]=-1;}fclose(f);
    if(i==N){memcpy(x,bestx,sizeof(x));initg();bestE=curE();printf("loaded %lld\n",bestE);fflush(stdout);}}
  long long rounds=0;
  while(now()<TL){
    int r=rnd()%10;
    int lo,hi;
    if(r<4){lo=5;hi=15;} else if(r<8){lo=15;hi=35;} else {lo=35;hi=70;}
    memcpy(x,bestx,sizeof(x));
    int p;
    int q=rnd()%20;
    if(q<12) p=3+(int)(rnd()%6);
    else if(q<18) p=8+(int)(rnd()%15);
    else p=20+(int)(rnd()%30);
    for(int k=0;k<p;k++){int i=rnd()%N; x[i]=-x[i];}
    long long e2=tabu_run(8000+(long long)(rnd()%25000),lo,hi);
    rounds++;
    if(e2<bestE){bestE=e2;memcpy(bestx,x,sizeof(x));save();printf("t=%.1f best %lld p=%d ten=%d-%d\n",now(),bestE,p,lo,hi);fflush(stdout);}
  }
  printf("FINAL %lld rounds %lld\n",bestE,rounds);
  return 0;
}
