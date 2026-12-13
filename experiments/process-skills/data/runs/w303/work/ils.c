#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int A[N][N];
static int x[N], gain[N];
static int L[N+1];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndn(int n){return (int)(rnd()%(unsigned)n);}
static long long energy_x(int*v){long long E=0;for(int d=1;d<=N;d++){long long t=0;for(int i=d-1;i<N;i+=d){t+=v[i];E+=t*t;}}return E;}
static void build(){for(int d=1;d<=N;d++)L[d]=N/d;
  for(int i=1;i<=N;i++)for(int j=1;j<=N;j++){int a=i,b=j;while(b){int t=a%b;a=b;b=t;}int g=a;int s=0,mx=i>j?i:j;
    for(int d=1;d<=g;d++)if(g%d==0)s+=L[d]-mx/d+1;A[j-1][i-1]=s;}}
static void setx(){for(int i=0;i<N;i++){int s=0;for(int j=0;j<N;j++)s+=A[j][i]*x[j];gain[i]=4*x[i]*s-4*A[i][i];}}
static inline void flip(int i){int og=gain[i];x[i]=-x[i];int xi=x[i];
  for(int j=0;j<N;j++)if(j!=i)gain[j]+=8*x[j]*xi*A[j][i];gain[i]=-og;}
static int readseq(const char*fn,int*v){FILE*f=fopen(fn,"r");if(!f)return 0;char buf[8192];int ok=0;
  while(fgets(buf,8192,f)){int k=0;for(char*p=buf;p&&*p;p++){if(*p=='+'||*p=='-'){v[k++]=(*p=='+')?1:-1;if(k==N)break;}}if(k==N){ok=1;break;}}fclose(f);return ok;}
static void writeseq(const char*fn,int*v){FILE*f=fopen(fn,"w");for(int i=0;i<N;i++)fputc(v[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
/* descend to 1-flip and 2-flip local optimum; returns energy */
static long long descend12(){
  int imp=1;
  while(imp){
    imp=0;
    for(int i=0;i<N;i++) if(gain[i]>0){flip(i);imp=1;}
    if(imp) continue;
    long long bestd=0; int bi=-1,bj=-1;
    for(int i=0;i<N;i++){
      int xi=x[i];
      for(int j=i+1;j<N;j++){
        long long d=-(long long)gain[i]-gain[j]+8LL*A[j][i]*xi*x[j];
        if(d<bestd){bestd=d;bi=i;bj=j;}
      }
    }
    if(bi>=0){flip(bi);flip(bj);imp=1;}
  }
  return energy_x(x);
}
int main(int argc,char**argv){
  build();
  long long iters=atoll(argv[1]);
  unsigned long long seed=strtoull(argv[2],0,10);
  int kmax=atoi(argv[3]);
  rs^=seed*2654435761ULL+12345;
  static int bestx[N]; long long bestE=1LL<<60;
  if(readseq("global_best.txt",bestx)) bestE=energy_x(bestx);
  memcpy(x,bestx,sizeof(x)); setx();
  static int curx[N]; long long curE;
  memcpy(curx,x,sizeof(x)); curE=bestE;
  long long noimp=0;
  for(long long it=1;it<=iters;it++){
    memcpy(x,curx,sizeof(x)); setx();
    int k=1+rndn(kmax);
    if(rnd()%7==0) k=1+rndn(4*kmax);
    for(int t=0;t<k;t++){int i=rndn(N);flip(i);}
    long long E=descend12();
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));writeseq("global_best.txt",x);writeseq("solution.txt",x);noimp=0;}
    if(E<=curE){memcpy(curx,x,sizeof(x));curE=E;noimp=0;}
    else {noimp++;
      if(noimp> 200){ memcpy(curx,bestx,sizeof(curx)); curE=bestE; noimp=0; } }
  }
  printf("bestE=%lld\n",bestE);
  return 0;
}
