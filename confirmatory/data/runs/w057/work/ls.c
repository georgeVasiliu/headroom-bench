#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int B[N][N];
static int C[N];
static int x[N+1], W[N+1];
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd01(){return (xr()>>11)*(1.0/9007199254740992.0);}

void computeWE(){
  long long e=0; memset(W,0,sizeof(W));
  for(int d=1;d<=N;d++){ int t=0;
    for(int i=d;i<=N;i+=d){ t+=x[i]; e+=(long long)t*t; for(int k=d;k<=i;k+=d) W[k]+=t; }
  }
  E=e;
}
void flip(int j){
  E += 4LL*((long long)C[j-1] - (long long)x[j]*W[j]);
  int k=2*x[j];
  int*col=&B[j-1][0];
  for(int i=1;i<=N;i++) W[i]-=k*col[i-1];
  x[j]=-x[j];
}
int main(int argc,char**argv){
  for(int d=1;d<=N;d++){
    int M=N/d;
    for(int a=1;a<=M;a++) for(int b=1;b<=M;b++){
      int lo = a>b?a:b;
      B[a*d-1][b*d-1] += M-lo+1;
    }
  }
  for(int i=0;i<N;i++) C[i]=B[i][i];
  // init
  const char* init = argc>1?argv[1]:NULL;
  int mode = argc>2?atoi(argv[2]):0;
  long long iters = argc>3?atoll(argv[3]):1000000;
  int seed = argc>4?atoi(argv[4]):12345;
  rs ^= (unsigned long long)seed*2654435761ULL + 12345;
  for(int i=0;i<50;i++) xr();
  FILE*f=fopen(init,"r");
  if(f){ char buf[4096]; int n=0; while(fgets(buf,sizeof buf,f)){ for(char*p=buf;*p;p++){ if(*p=='+'||*p=='-'){ if(n<N){ x[++n]= *p=='+'?1:-1; } } } } fclose(f); 
    if(n!=N){ fprintf(stderr,"bad init %d\n",n); return 1; } }
  else { for(int i=1;i<=N;i++) x[i]= (xr()&1)?1:-1; }
  computeWE();
  long long bestE=E; int bestx[N+1]; memcpy(bestx,x,sizeof x);
  FILE*out=fopen("best.txt","w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',out); fputc('\n',out); fflush(out);
  printf("init E=%lld\n",E); fflush(stdout);
  for(long long it=0; it<iters; it++){
    // steepest descent
    while(1){
      int bestj=-1; long long bestd=0;
      for(int i=1;i<=N;i++){ long long d=4LL*((long long)C[i-1]-(long long)x[i]*W[i]); if(d<bestd){bestd=d;bestj=i;} }
      if(bestj<0) break;
      flip(bestj);
    }
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof x);
      for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',out); fputc('\n',out); fflush(out);
      printf("it %lld E=%lld\n",it,E); fflush(stdout);
    }
    // perturb
    int k;
    if(mode==0) k = 2 + (int)(xr()%7);
    else if(mode==1) k = 1 + (int)(xr()%3);
    else if(mode==2) k = 5 + (int)(xr()%20);
    else k = 1 + (int)(xr()%2);
    for(int t=0;t<k;t++){ int j=1+(int)(xr()%N); flip(j); }
    if((it&0xFFFFF)==0){ fprintf(stderr,"it %lld E %lld best %lld\n",it,E,bestE); }
  }
  computeWE();
  if(E<bestE){bestE=E;memcpy(bestx,x,sizeof x);}
  printf("final best E=%lld\n",bestE);
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',out); fputc('\n',out); fclose(out);
  return 0;
}
