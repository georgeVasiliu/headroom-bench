#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifndef N
#define N 178
#endif
static int a[N], C[N];
static int W[N], S[N];
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int bestA[N]; static long long bestE=1LL<<60;
static void init(){
  for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];C[k]=c;}
  E=0;for(int k=1;k<N;k++)E+=(long long)C[k]*C[k];
}
static void computeD(){
  memset(W,0,sizeof(int)*N); memset(S,0,sizeof(int)*N);
  for(int k=1;k<N;k++){
    int ck=C[k];
    for(int i=0;i+k<N;i++) W[i]+=ck*a[i+k];
    for(int i=k;i<N;i++) W[i]+=ck*a[i-k];
    for(int i=k;i+k<N;i++) S[i]+=a[i-k]*a[i+k];
  }
}
static inline long long dval(int i){ return -4LL*a[i]*W[i] + 4LL*(N-1) + 8LL*S[i]; }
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
static long long bruteD(int i){
  long long d=0;int ai=a[i];
  for(int k=1;k<N;k++){int t=0;if(i+k<N)t+=a[i+k];if(i-k>=0)t+=a[i-k];int dk=-2*ai*t;d+=2LL*C[k]*dk+(long long)dk*dk;}
  return d;
}
int main(int argc,char**argv){
  long long iters=atoll(argv[1]);
  int ten=atoi(argv[2]);
  rs ^= (unsigned long long)atoll(argv[3])*2654435761ULL+12345;
#ifdef TEST
  for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1;
  init(); computeD();
  for(int t=0;t<500;t++){
    for(int i=0;i<N;i++){ if(dval(i)!=bruteD(i)){printf("MISMATCH i=%d %lld vs %lld\n",i,dval(i),bruteD(i));return 1;} }
    flip(xr()%N); computeD();
  }
  printf("incremental OK\n"); return 0;
#endif
  static long long tabu[N];
  for(int i=0;i<N;i++)tabu[i]=0;
  for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1;
  init();
  bestE=E;memcpy(bestA,a,sizeof(a));
  long long lastImp=0;
  for(long long it=1;it<=iters;it++){
    computeD();
    long long bd=1LL<<60; int bi=-1;
    for(int i=0;i<N;i++){
      long long d=dval(i);
      if((tabu[i]<=it || E+d<bestE) && d<bd){bd=d;bi=i;}
    }
    if(bi<0){bi=xr()%N;}
    flip(bi);
    tabu[bi]=it+ten+(long long)(xr()%3);
    if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));lastImp=it;}
    if(it-lastImp>50000){
      memcpy(a,bestA,sizeof(a));init();
      for(int j=0;j<N/8+1;j++) flip(xr()%N);
      for(int i=0;i<N;i++)tabu[i]=0;
      lastImp=it;
    }
  }
  memcpy(a,bestA,sizeof(a));init();
  save("ts2_best.txt");
  printf("bestE=%lld\n",bestE);
}
