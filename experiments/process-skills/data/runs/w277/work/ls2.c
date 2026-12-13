#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define N 650
static int x[N+1];
static int off[N+2], len_[N+1];
static int S[4400], T[4400];
static int E;
static int ndiv[N+1][24], ndc[N+1];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double urand(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static int best_x[N+1]; static int bestE=1<<30;
static long long nflip=0;
static void init(){
  int p=0;
  for(int d=1;d<=N;d++){ off[d]=p; len_[d]=N/d; p+=len_[d]; }
  for(int i=1;i<=N;i++){ndc[i]=0;for(int d=1;d<=i;d++)if(i%d==0)ndiv[i][ndc[i]++]=d;}
  E=0;
  for(int d=1;d<=N;d++){int o=off[d],L=len_[d],s=0;
    for(int m=1;m<=L;m++){s+=x[m*d];S[o+m-1]=s;}
    int t=0; for(int k=L;k>=1;k--){t+=S[o+k-1];T[o+k-1]=t;}
    for(int m=1;m<=L;m++)E+=S[o+m-1]*S[o+m-1];
  }
}
static inline int delta(int i){
  int c=-2*x[i]; int dd=0;
  int *dv=ndiv[i], nc=ndc[i];
  for(int j=0;j<nc;j++){int d=dv[j];int k0=i/d;int L=len_[d];int o=off[d];
    dd += 2*c*T[o+k0-1] + c*c*(L-k0+1);}
  return dd;
}
static inline void flip(int i){
  int c=-2*x[i]; nflip++;
  int *dv=ndiv[i], nc=ndc[i];
  for(int j=0;j<nc;j++){int d=dv[j];int k0=i/d;int L=len_[d];int o=off[d];
    E += 2*c*T[o+k0-1] + c*c*(L-k0+1);
    for(int m=k0;m<=L;m++)S[o+m-1]+=c;
    int cc=c*(L-k0+1);
    for(int k=1;k<=k0;k++)T[o+k-1]+=cc;
    for(int k=k0+1;k<=L;k++)T[o+k-1]+=c*(L-k+1);
  }
  x[i]=-x[i];
}
static int perm[N+1];
static void descend(int plateau){
  int improved=1,pass=0;
  while(improved && pass<200){
    improved=0; pass++;
    for(int i=1;i<=N;i++){int j=1+(int)(rnd()%N);int t=perm[i];perm[i]=perm[j];perm[j]=t;}
    for(int t=1;t<=N;t++){int i=perm[t]; int d=delta(i); if(d<0 || (plateau && d==0 && (rnd()&1))){flip(i);improved=1;}}
  }
}
static void save(const char*path,int *v){
  FILE*f=fopen(path,"w"); for(int i=1;i<=N;i++) fputc(v[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
  int seed=argc>1?atoi(argv[1]):1; double secs=argc>2?atof(argv[2]):10.0;
  int mode=argc>3?atoi(argv[3]):0; double T0=argc>4?atof(argv[4]):8.0;
  rs^=seed*0x9E3779B97F4A7C15ULL;
  for(int i=1;i<=N;i++)perm[i]=i;
  if(mode==1){for(int i=1;i<=N;i++){int t=i,c=0;for(int p=2;p*p<=t;p++)while(t%p==0){t/=p;c++;}if(t>1)c++;x[i]=(c%2)?-1:1;}}
  else if(mode==2){for(int i=1;i<=N;i++)x[i]=(__builtin_popcount(i)%2)?-1:1;}
  else if(mode==3){for(int i=1;i<=N;i++){unsigned v=i;int b=0;while(v){b^=((v&3)==3);v>>=1;}x[i]=b?-1:1;}}
  else {for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;}
  init(); descend(0);
  bestE=E; memcpy(best_x,x,sizeof(x)); save("best.txt",x);
  clock_t t0=clock(); long long iters=0;
  double secper=(double)secs;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < secper){
    // SA burst from current (which is best_x)
    double T=T0; int steps=4000;
    for(int s=0;s<steps;s++){
      int i=1+(int)(rnd()%N); int d=delta(i);
      if(d<=0 || urand()<exp(-d/T)) flip(i);
      T*=0.9995; if(T<0.35)T=0.35;
      if(E<bestE){bestE=E;memcpy(best_x,x,sizeof(x));save("best.txt",x);}
    }
    descend(1);
    iters++;
    if(E<bestE){bestE=E;memcpy(best_x,x,sizeof(x));save("best.txt",x);}
    memcpy(x,best_x,sizeof(x)); init();
  }
  printf("seed %d mode %d bestE %d score %lld iters %lld flips %lld\n",seed,mode,bestE,1000000000LL/bestE,iters,nflip);
  save("best.txt",best_x);
  return 0;
}
