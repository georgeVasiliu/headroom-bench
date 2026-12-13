#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 178
static int a[N], C[N];
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double urand(){return (xr()>>11)*(1.0/9007199254740992.0);}
static int bestA[N]; static long long bestE=1LL<<60;
static void init(){
  for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];C[k]=c;}
  E=0;for(int k=1;k<N;k++)E+=(long long)C[k]*C[k];
}
static inline long long dE(int i){
  long long d=0; int ai=a[i];
  for(int k=1;k<N;k++){
    int t=0;
    if(i+k<N)t+=a[i+k];
    if(i-k>=0)t+=a[i-k];
    int dk=-2*ai*t;
    d+=2LL*C[k]*dk+(long long)dk*dk;
  }
  return d;
}
static inline void flip(int i){
  int ai=a[i];
  for(int k=1;k<N;k++){
    int t=0;
    if(i+k<N)t+=a[i+k];
    if(i-k>=0)t+=a[i-k];
    C[k]+=-2*ai*t;
  }
  a[i]=-ai;
  E=0;for(int k=1;k<N;k++)E+=(long long)C[k]*C[k];
}
static void save(const char*name){
  FILE*f=fopen(name,"w");
  for(int i=0;i<N;i++)fputc(a[i]>0?'+':'-',f);
  fputc('\n',f);fclose(f);
}
int main(int argc,char**argv){
  double T0=atof(argv[1]), T1=atof(argv[2]);
  long long steps=atoll(argv[3]);
  rs ^= (unsigned long long)atoll(argv[4])*2654435761ULL+12345;
  for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1;
  init();
  double lr=log(T1/T0);
  for(long long s=0;s<steps;s++){
    double T=T0*exp(lr*(double)s/(double)steps);
    int i=xr()%N;
    long long d=dE(i);
    if(d<=0 || urand()<exp(-(double)d/T)) flip(i);
    if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));}
  }
  // polish
  memcpy(a,bestA,sizeof(a));init();
  int improved=1;
  while(improved){improved=0;
    long long bd=0;int bi=-1;
    for(int i=0;i<N;i++){long long d=dE(i);if(d<bd){bd=d;bi=i;}}
    if(bi>=0){flip(bi);improved=1;}
  }
  if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));}
  save("best2.txt");
  printf("bestE=%lld finalE=%lld\n",bestE,E);
}
