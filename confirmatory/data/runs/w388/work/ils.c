#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int A[N+1][N+1];
static int x[N+1], g[N+1], bestx[N+1];
static long long E, bestE;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndf(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static inline int rndi(int m){ return (int)(rnd()%(unsigned)m); }
static int nd[N+1];

static void build(void){
  for(int d=1;d<=N;d++) nd[d]=N/d;
  for(int i=1;i<=N;i++) for(int j=i;j<=N;j++){
    int a=i,b=j; while(b){int t=a%b;a=b;b=t;}
    int gd=a, s=0;
    for(int d=1;d<=gd;d++) if(gd%d==0) s += nd[d] - (i>j?i:j)/d + 1;
    A[i][j]=s; A[j][i]=s;
  }
}
static long long recompute(void){
  long long e=0;
  for(int i=1;i<=N;i++){ int s=0; for(int j=1;j<=N;j++) s+=A[i][j]*x[j]; g[i]=s; e+=(long long)x[i]*s; }
  return e;
}
static void save(const char*fn){
  FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static inline void flip1(int i){
  long long d=-4LL*x[i]*g[i]+4LL*A[i][i];
  if(x[i]>0) for(int j=1;j<=N;j++) g[j]-=2*A[j][i];
  else       for(int j=1;j<=N;j++) g[j]+=2*A[j][i];
  x[i]=-x[i]; E+=d;
}
int main(int argc,char**argv){
  double secs = argc>1?atof(argv[1]):10.0;
  if(argc>2) rs=strtoull(argv[2],0,10);
  if(!rs) rs=12345;
  const char*fn = argc>3?argv[3]:"best.txt";
  const char*in = argc>4?argv[4]:"";
  double T0 = argc>5?atof(argv[5]):100.0;
  double T1 = argc>6?atof(argv[6]):0.05;
  int blocks = argc>7?atoi(argv[7]):100;
  int reps = argc>8?atoi(argv[8]):2;
  int pk = argc>9?atoi(argv[9]):20;
  int do2opt = argc>10?atoi(argv[10]):1;
  build();
  if(in[0]){
    FILE *f=fopen(in,"r"); if(f){int c,i=1; while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1;} fclose(f);} 
    for(int i=1;i<=N;i++) if(!x[i]) x[i]=(rnd()&1)?1:-1;
  } else for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
  E=recompute(); bestE=E; memcpy(bestx,x,sizeof(x)); save(fn);
  clock_t t0=clock();
  long long iters=0; int rounds=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>secs) break;
    rounds++;
    for(int b=0;b<blocks;b++){
      double frac=(double)b/blocks;
      double T=T0*pow((T1+1e-12)/T0,frac); double invT=1.0/T;
      for(int rep=0;rep<reps;rep++){
        for(int i=1;i<=N;i++){
          long long d=-4LL*x[i]*g[i]+4LL*A[i][i];
          if(d<=0 || rndf()<exp(-(double)d*invT)){ flip1(i); iters++; }
        }
      }
      if((double)(clock()-t0)/CLOCKS_PER_SEC>secs) break;
    }
    /* 1-flip greedy descent */
    int imp=1,p=0;
    while(imp&&p<60){ imp=0;p++;
      for(int i=1;i<=N;i++){ long long d=-4LL*x[i]*g[i]+4LL*A[i][i]; if(d<0){ flip1(i); imp=1; iters++; } }
    }
    /* 2-opt descent */
    if(do2opt){
      int imp2=1,q=0;
      while(imp2&&q<200){ imp2=0;q++;
        long long bd=0; int bi=-1,bj=-1;
        for(int i=1;i<=N;i++){
          long long di=-4LL*x[i]*g[i]+4LL*A[i][i];
          int xi=x[i]; int *Ai=A[i];
          for(int j=i+1;j<=N;j++){
            long long gj=g[j]-2*xi*Ai[j];
            long long dj=-4LL*x[j]*gj+4LL*A[j][j];
            long long d=di+dj;
            if(d<bd){bd=d;bi=i;bj=j;}
          }
        }
        if(bi<0) break;
        flip1(bi); flip1(bj); imp2=1; iters++;
        if((double)(clock()-t0)/CLOCKS_PER_SEC>secs) break;
      }
    }
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save(fn);
      fprintf(stderr,"round %d NEW best=%lld t=%.2f it=%lld\n",rounds,bestE,(double)(clock()-t0)/CLOCKS_PER_SEC,iters);
    } else fprintf(stderr,"round %d best=%lld E=%lld t=%.2f it=%lld\n",rounds,bestE,E,(double)(clock()-t0)/CLOCKS_PER_SEC,iters);
    memcpy(x,bestx,sizeof(x)); E=recompute();
    int k=3+rndi(pk);
    for(int j=0;j<k;j++){ int i=1+rndi(N); flip1(i); }
    if((double)(clock()-t0)/CLOCKS_PER_SEC>=secs) break;
  }
  memcpy(x,bestx,sizeof(x)); save(fn);
  printf("best E=%lld score=%lld iters=%lld rounds=%d\n",bestE,1000000000LL/bestE,iters,rounds);
  return 0;
}
