#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int N;
static int *W,*g_,*Wpp,*tabu;
#define Wp(p,q) W[(p)*(N+1)+(q)]
static signed char *x,*bestx;
static long long bestE=(long long)1e18,curE;
static unsigned long long rs;
static inline unsigned int rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>33); }
static void flip(int p){ int xp=x[p]; int delta=-4*(xp*g_[p]-Wpp[p]); x[p]=-xp; int d2=2*x[p]; int*Wr=W+p*(N+1); for(int q=1;q<=N;q++) g_[q]+=d2*Wr[q]; curE+=delta; }
static long long computeE(void){ long long E=0; for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];E+=(long long)t*t;}} return E; }
static void initg(void){ for(int p=1;p<=N;p++){int s=0;int*Wr=W+p*(N+1);for(int q=1;q<=N;q++)s+=x[q]*Wr[q];g_[p]=s;} }
static void savebest(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc,char**argv){
  N=argc>1?atoi(argv[1]):650;
  rs=argc>2?strtoull(argv[2],0,10):12345; if(!rs)rs=88172645463325252ULL;
  long long iters=argc>3?atoll(argv[3]):20000000;
  int tenlo=argc>4?atoi(argv[4]):8, tenhi=argc>5?atoi(argv[5]):25;
  const char*fn=argc>6?argv[6]:"tbest.txt";
  W=calloc((size_t)(N+1)*(N+1),sizeof(int)); g_=calloc(N+1,sizeof(int)); Wpp=calloc(N+1,sizeof(int)); tabu=calloc(N+1,sizeof(int));
  x=malloc(N+1);bestx=malloc(N+1);
  for(int d=1;d<=N;d++){int L=N/d;for(int i=1;i<=L;i++)for(int j=1;j<=L;j++){int mx=i>j?i:j;Wp(i*d,j*d)+=L-mx+1;}}
  for(int p=1;p<=N;p++)Wpp[p]=Wp(p,p);
  long long iter=0; int restarts=0;
  while(iter<iters){
    if(bestE==(long long)1e18 || restarts%4==0){ for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1; }
    else { memcpy(x,bestx,N+1); int k=2+rnd()%10; for(int t=0;t<k;t++){int p=1+rnd()%N;x[p]=-x[p];} }
    initg(); curE=computeE();
    memset(tabu,0,sizeof(int)*(N+1));
    long long start=iter;
    while(iter-start < (long long)N*200 && iter<iters){
      iter++;
      long long bd=(long long)1e18; int bp=0;
      for(int p=1;p<=N;p++){
        long long delta=-4*((long long)x[p]*g_[p]-Wpp[p]);
        if(tabu[p]>iter && curE+delta>=bestE) continue;
        if(delta<bd){bd=delta;bp=p;}
      }
      if(bp==0) { bp=1+rnd()%N; }
      flip(bp);
      tabu[bp]=iter+tenlo+rnd()%(tenhi-tenlo+1);
      if(curE<bestE){bestE=curE;memcpy(bestx,x,N+1);savebest(fn);fprintf(stderr,"iter=%lld E=%lld score=%lld\n",iter,bestE,1000000000LL/bestE);}
    }
    restarts++;
  }
  printf("N=%d BEST %lld score=%lld\n",N,bestE,1000000000LL/bestE);
  savebest(fn);
  return 0;
}
