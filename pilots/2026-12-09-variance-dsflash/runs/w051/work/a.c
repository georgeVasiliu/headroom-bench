#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 650
static int L[N+1], off[N+2];
static int S[4400], SS[4400];
static int x[N+1];
static int divs[N+1][32]; static int nd[N+1];
static long long E;
static int total;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd01(){ return (rnd()>>11)*(1.0/9007199254740992.0); }

void init_tables(){
  int o=0;
  for(int d=1;d<=N;d++){ L[d]=N/d; off[d]=o; o+=L[d]; }
  off[N+1]=o; total=o;
  for(int p=1;p<=N;p++) nd[p]=0;
  for(int d=1;d<=N;d++) for(int m=d;m<=N;m+=d) divs[m][nd[m]++]=d;
}

void build(){
  for(int d=1;d<=N;d++){
    int s=0;
    for(int m=1;m<=L[d];m++){ s+=x[d*m]; S[off[d]+m-1]=s; }
    int ss=0;
    for(int m=L[d];m>=1;m--){ ss+=S[off[d]+m-1]; SS[off[d]+m-1]=ss; }
  }
  E=0;
  for(int i=0;i<total;i++) E+=(long long)S[i]*S[i];
}

static inline long long delta(int p){
  long long t=0,cnt=0;
  for(int k=0;k<nd[p];k++){ int d=divs[p][k]; int m0=p/d; t+=SS[off[d]+m0-1]; cnt+=L[d]-m0+1; }
  return 4*(cnt-(long long)x[p]*t);
}

void flip(int p){
  int xp=x[p]; x[p]=-xp;
  for(int k=0;k<nd[p];k++){ int d=divs[p][k]; int m0=p/d; int b=off[d];
    for(int m=m0;m<=L[d];m++) S[b+m-1]-=2*xp;
    int ss=0;
    for(int m=L[d];m>=m0;m--){ ss+=S[b+m-1]; SS[b+m-1]=ss; }
  }
}

int main(int argc,char**argv){
  init_tables();
  int mode = argc>1?atoi(argv[1]):0;
  rs = argc>2?strtoull(argv[2],0,10):12345;
  // seeds
  for(int i=1;i<=N;i++) x[i]=1;
  if(mode==1){ // thue-morse
    for(int i=1;i<=N;i++){ int b=__builtin_popcount(i-1); x[i]= (b&1)?-1:1; }
  } else if(mode==2){ // liouville
    for(int i=1;i<=N;i++){ int n=i,c=0; for(int p=2;(long long)p*p<=n;p++) while(n%p==0){n/=p;c++;} if(n>1)c++; x[i]=(c&1)?-1:1; }
  } else if(mode==3){ // rudin-shapiro
    int r[N+1]; r[0]=1;
    for(int i=1;i<=N;i++){ if(i%2==0) r[i]=r[i/2]; else r[i]= ((i/2)&1)? -r[i/2] : r[i/2]; }
    for(int i=1;i<=N;i++) x[i]=r[i-1];
  } else if(mode==4){ for(int i=1;i<=N;i++) x[i]= (i&1)?1:-1; }
  else if(mode>=100){ for(int i=1;i<=N;i++) x[i]= (rnd()&1)?1:-1; }
  build();
  printf("mode %d seed E=%lld\n",mode,E);
  return 0;
}
