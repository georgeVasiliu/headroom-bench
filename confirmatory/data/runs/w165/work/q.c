#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int C[N+1][N+1];
static int x[N+1];
static long long h[N+1];
static long long E;
static long long Ei; // constant sum_i C(i,i)
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int g(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
static void buildC(){
  Ei=0;
  for(int i=1;i<=N;i++)for(int j=1;j<=N;j++)C[i][j]=0;
  for(int d=1;d<=N;d++){
    int K=N/d;
    for(int a=1;a<=K;a++)for(int b=1;b<=K;b++){
      int mx=a>b?a:b;
      C[a*d][b*d]+=K-mx+1;
    }
  }
  for(int i=1;i<=N;i++)Ei+=C[i][i];
}
static void computeAll(){
  for(int i=1;i<=N;i++){long long s=0;for(int j=1;j<=N;j++)if(j!=i)s+=(long long)C[i][j]*x[j];h[i]=s;}
  long long f=0;
  for(int i=1;i<=N;i++)for(int j=i+1;j<=N;j++)f+=(long long)C[i][j]*x[i]*x[j];
  E=Ei+2*f;
}
static void flip(int i){
  int xi=x[i];
  x[i]=-xi;
  // h[j] += C[j][i]*(x[i]new - x[i]old) = -2*xi*C[j][i]
  for(int j=1;j<=N;j++)if(j!=i)h[j]+= (long long)C[j][i]*(-2*xi);
  // E change: -4*xi*h_old[i]; but h[i] not updated (h[i] doesn't depend on x_i)
  E += -4LL*xi*h[i];
}
// steepest descent to local opt
static void descend(){
  int improved=1;
  while(improved){
    improved=0;
    long long bd=0;int bi=-1;
    for(int i=1;i<=N;i++){
      long long dd=-4LL*x[i]*h[i];
      if(dd<bd){bd=dd;bi=i;}
    }
    if(bi>0){flip(bi);improved=1;}
  }
}
static long long bestE; static int bestx[N+1];
int main(int argc,char**argv){
  buildC();
  int seed=argc>1?atoi(argv[1]):12345;
  rs^= (unsigned long long)seed*2654435761ULL+12345;
  double tl=argc>2?atof(argv[2]):5.0;
  FILE*f=fopen(argc>3?argv[3]:"cm.txt","r");
  char buf[4096]; int n=0;
  while(fgets(buf,sizeof buf,f)){for(char*p=buf;*p;p++){if(*p=='+'||*p=='-'){n++;x[n]=(*p=='+')?1:-1;if(n==N)break;}}}
  fclose(f);
  computeAll();
  bestE=E;memcpy(bestx,x,sizeof x);
  printf("start E=%lld\n",E);
  clock_t t0=clock();
  long long iter=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    // perturb: flip q random bits
    int q=1+ (int)(rnd()%8);
    for(int k=0;k<q;k++){int i=1+(int)(rnd()%N);flip(i);}
    descend();
    iter++;
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof x);
      printf("E=%lld iter=%lld t=%.2f\n",bestE,iter,(double)(clock()-t0)/CLOCKS_PER_SEC);
      fflush(stdout);
      FILE*g=fopen("best_q.txt","w");for(int i=1;i<=N;i++)fputc(x[i]==1?'+':'-',g);fputc('\n',g);fclose(g);
    }
    if(E>bestE+2000){memcpy(x,bestx,sizeof x);computeAll();}
  }
  printf("final best %lld iters %lld\n",bestE,iter);
  return 0;
}
