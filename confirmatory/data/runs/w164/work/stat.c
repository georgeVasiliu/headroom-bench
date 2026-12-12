#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int W[N+1][N+1];
static int g_[N+1];
static signed char x[N+1];
static unsigned long long rs=12345;
static inline unsigned int rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>33); }
int main(){
  for(int d=1;d<=N;d++){int L=N/d; for(int i=1;i<=L;i++)for(int j=1;j<=L;j++){int mx=i>j?i:j; W[i*d][j*d]+=L-mx+1;}}
  for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
  for(int p=1;p<=N;p++){int s=0;for(int q=1;q<=N;q++)s+=x[q]*W[p][q]; g_[p]=s;}
  long long E=0; for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];E+=(long long)t*t;}}
  printf("E=%lld\n",E);
  // delta stats
  long long sum=0; int cnt[8]={0}; int maxd=0;
  for(int p=1;p<=N;p++){int d=-4*(x[p]*g_[p]-W[p][p]); if(d<0)d=-d; sum+=d; if(d>maxd)maxd=d;}
  printf("mean|delta|=%lld max=%d\n",sum/N,maxd);
  // greedy descent
  int improved=1;
  while(improved){improved=0;for(int p=1;p<=N;p++){int delta=-4*(x[p]*g_[p]-W[p][p]); if(delta<0){x[p]=-x[p];int d2=2*x[p];for(int q=1;q<=N;q++)g_[q]+=d2*W[p][q];improved=1;}}}
  E=0; for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];E+=(long long)t*t;}}
  printf("after greedy E=%lld\n",E);
  return 0;
}
