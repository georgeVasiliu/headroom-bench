#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifndef N
#define N 178
#endif
#define M (2*N)
static int a[N], C[N], W[N], S[N], D[M];
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int bestA[N]; static long long bestE=1LL<<60;
static void fullrecompute(){
  for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];C[k]=c;}
  E=0;for(int k=1;k<N;k++)E+=(long long)C[k]*C[k];
  for(int i=0;i<N;i++){W[i]=0;S[i]=0;}
  for(int k=1;k<N;k++){
    for(int i=0;i+k<N;i++) W[i]+=C[k]*a[i+k];
    for(int i=k;i<N;i++) W[i]+=C[k]*a[i-k];
    for(int i=k;i+k<N;i++) S[i]+=a[i-k]*a[i+k];
  }
  for(int s=0;s<M;s++){
    int v=0; for(int m=0;m<N;m++){int j=s-m; if(j>=0&&j<N)v+=a[m]*a[j];} D[s]=v;
  }
}
static int dC[N], dD[M], dS[N], dW[N];
static inline long long dval(int i){ return -4LL*a[i]*W[i] + 4LL*(N-1) + 8LL*S[i]; }
static void flipInc(int p){
  int ap=a[p];
  for(int k=1;k<N;k++){
    int t=0; if(p+k<N)t+=a[p+k]; if(p-k>=0)t+=a[p-k];
    dC[k]=-2*ap*t;
  }
  for(int s=0;s<M;s++){
    int q=s-p;
    if(s!=2*p && q>=0 && q<N) dD[s]=-4*ap*a[q]; else dD[s]=0;
  }
  for(int i=0;i<N;i++){
    int q=2*i-p;
    if(i!=p && q>=0 && q<N) dS[i]=-2*ap*a[q]; else dS[i]=0;
  }
  for(int i=0;i<N;i++){
    int m = i>p? i-p : p-i;
    int cm = (m==0)? N : C[m];
    int Gi = cm + D[p+i] - 2*ap*a[i];
    int v = -2*ap*Gi;
    if(i!=p) v += -2*ap*cm - 2*ap*dC[m];
    dW[i]=v;
  }
  for(int k=1;k<N;k++) C[k]+=dC[k];
  for(int s=0;s<M;s++) D[s]+=dD[s];
  for(int i=0;i<N;i++){ S[i]+=dS[i]; W[i]+=dW[i]; }
  a[p]=-ap;
  E=0;for(int k=1;k<N;k++)E+=(long long)C[k]*C[k];
}
#ifdef TEST
static void dump(const char*tag){
  static int c0[N],w0[N],s0[N],d0[M]; long long e0=E;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];c0[k]=c;}
  for(int i=0;i<N;i++){w0[i]=0;s0[i]=0;}
  for(int k=1;k<N;k++){for(int i=0;i+k<N;i++)w0[i]+=c0[k]*a[i+k];for(int i=k;i<N;i++)w0[i]+=c0[k]*a[i-k];for(int i=k;i+k<N;i++)s0[i]+=a[i-k]*a[i+k];}
  for(int s=0;s<M;s++){int v=0;for(int m=0;m<N;m++){int j=s-m;if(j>=0&&j<N)v+=a[m]*a[j];}d0[s]=v;}
  for(int k=1;k<N;k++) if(c0[k]!=C[k]){printf("%s C mismatch k=%d %d %d\n",tag,k,c0[k],C[k]);exit(1);}
  for(int i=0;i<N;i++){ if(w0[i]!=W[i]){printf("%s W mismatch i=%d %d %d\n",tag,i,w0[i],W[i]);exit(1);} if(s0[i]!=S[i]){printf("%s S mismatch i=%d %d %d\n",tag,i,s0[i],S[i]);exit(1);} }
  for(int s=0;s<M;s++) if(d0[s]!=D[s]){printf("%s D mismatch s=%d %d %d\n",tag,s,d0[s],D[s]);exit(1);}
  for(int i=0;i<N;i++){ long long dd=0;int ai=a[i];
    for(int k=1;k<N;k++){int t=0;if(i+k<N)t+=a[i+k];if(i-k>=0)t+=a[i-k];int dk=-2*ai*t;dd+=2LL*C[k]*dk+(long long)dk*dk;}
    if(dd!=dval(i)){printf("%s dval mismatch i=%d %lld %lld\n",tag,i,dd,dval(i));exit(1);} }
}
#endif
int MODE=0;
static void doflip(int i){ if(MODE==0) flipInc(i); else if(MODE==1){ flipInc(i); if(N-1-i!=i) flipInc(N-1-i);} else { flipInc(i); if(N-1-i!=i) flipInc(N-1-i);} }
int main(int argc,char**argv){
  long long iters=atoll(argv[1]);
  int ten=atoi(argv[2]); MODE=atoi(argv[5]);
  rs ^= (unsigned long long)atoll(argv[3])*2654435761ULL+12345;
#ifdef TEST
  for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1;
  if(MODE==1){for(int i=0;i<N/2;i++)a[N-1-i]=a[i];}
  if(MODE==2){for(int i=0;i<N/2;i++)a[N-1-i]=-a[i];}
  fullrecompute(); dump("init");
  for(int t=0;t<3000;t++){ flipInc(xr()%N); dump("step"); }
  printf("incremental2 OK\n"); return 0;
#endif
  static long long tabu[N];
  for(int i=0;i<N;i++)tabu[i]=0;
  for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1;
  if(MODE==1){for(int i=0;i<N/2;i++)a[N-1-i]=a[i];}
  if(MODE==2){for(int i=0;i<N/2;i++)a[N-1-i]=-a[i];}
  fullrecompute();
  bestE=E;memcpy(bestA,a,sizeof(a));
  long long lastImp=0; long long patience=atoll(argv[4]);
  for(long long it=1;it<=iters;it++){
    long long bd=1LL<<60; int bi=-1;
    int lim = (MODE==0)? N : N/2;
    for(int i=0;i<lim;i++){
      long long d=dval(i);
      if((tabu[i]<=it || E+d<bestE) && d<bd){bd=d;bi=i;}
    }
    if(bi<0) bi=(int)(xr()%N);
    doflip(bi);
    tabu[bi]=it+ten+(long long)(xr()%3);
    if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));lastImp=it;}
    if(it-lastImp>patience){
      memcpy(a,bestA,sizeof(a));fullrecompute();
      for(int j=0;j<N/8+1;j++) doflip((int)(xr()%((MODE==0)?N:N/2)));
      for(int i=0;i<N;i++)tabu[i]=0;
      lastImp=it;
    }
  }
  memcpy(a,bestA,sizeof(a));fullrecompute();
  FILE*f=fopen("ts3_best.txt","w");
  for(int i=0;i<N;i++)fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  printf("bestE=%lld\n",bestE);
}
