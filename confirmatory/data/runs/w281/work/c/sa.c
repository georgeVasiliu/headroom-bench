#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
int K[N+1];
int off[N+1];
int Sarr[4400];
int *S[N+1];
int x[N+1];
int divs[N+1][24];
int ndiv[N+1];
long long E;

void build(void){
  int tot=0;
  for(int d=1;d<=N;d++){ K[d]=N/d; off[d]=tot; tot+=K[d]+1; }
  for(int d=1;d<=N;d++) S[d]=Sarr+off[d];
  for(int d=1;d<=N;d++) ndiv[d]=0;
  for(int d=1;d<=N;d++) for(int j=d;j<=N;j+=d) divs[j][ndiv[j]++]=d;
}
void recompute(void){
  E=0;
  for(int d=1;d<=N;d++){ int t=0; for(int m=1;m<=K[d];m++){ t+=x[m*d]; S[d][m]=t; E+=(long long)t*t; } }
}
long long naive(void){
  long long e=0;
  for(int d=1;d<=N;d++){ int t=0; for(int m=1;m<=K[d];m++){ t+=x[m*d]; e+=(long long)t*t; } }
  return e;
}
/* returns delta and applies */
long long flip(int j){
  int a=x[j]; long long delta=0;
  for(int q=0;q<ndiv[j];q++){
    int d=divs[j][q]; int m0=j/d; int cnt=K[d]-m0+1;
    int s=0; for(int m=m0;m<=K[d];m++) s+=S[d][m];
    delta += 4LL*cnt - 4LL*a*s;
    for(int m=m0;m<=K[d];m++) S[d][m]-=2*a;
  }
  x[j]=-a; E+=delta;
  return delta;
}
int main(int argc,char**argv){
  build();
  unsigned seed = argc>1? atoi(argv[1]):1;
  long long iters = argc>2? atoll(argv[2]):20000000;
  double T0 = argc>3? atof(argv[3]):50.0;
  double T1 = argc>4? atof(argv[4]):0.3;
  srand(seed);
  if(argc>5){
    FILE*f=fopen(argv[5],"r"); char buf[100000]; size_t n=fread(buf,1,sizeof(buf)-1,f); fclose(f);
    int k=0; for(size_t i=0;i<n && k<N;i++){ if(buf[i]=='+') x[++k]=1; else if(buf[i]=='-') x[++k]=-1; }
    if(k!=N){ fprintf(stderr,"bad init %d\n",k); return 1; }
  } else {
    for(int j=1;j<=N;j++) x[j]= (rand()&1)?1:-1;
  }
  recompute();
  if(naive()!=E){ fprintf(stderr,"MISMATCH\n"); return 1; }
  long long best=E; int bestx[N+1]; memcpy(bestx,x,sizeof(x));
  double T=T0; double cool=pow(T1/T0,1.0/iters);
  for(long long it=0;it<iters;it++){
    int j=1+rand()%N;
    long long d=flip(j);
    if(d<=0 || (rand()/(double)RAND_MAX) < exp(-(double)d/T)) {
      if(E<best){ best=E; memcpy(bestx,x,sizeof(x)); }
    } else { flip(j); }
    T*=cool;
    if((it&0xFFFFFF)==0xFFFFFF){ fprintf(stderr,"it %lld T %.3f E %lld best %lld\n",it,T,E,best); }
  }
  printf("BEST %lld\n",best);
  FILE*f=fopen("best.txt","w"); for(int j=1;j<=N;j++) fputc(bestx[j]==1?'+':'-',f); fputc('\n',f); fclose(f);
  return 0;
}
