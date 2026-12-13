#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define N 650
static int32_t *M; static int64_t x[N],g[N];
static void buildM(void){
  M=calloc((size_t)N*N,sizeof(int32_t));
  for(int d=1;d<=N;d++){int K=N/d;
    for(int l=1;l<=K;l++){int j=l*d-1;int64_t c=K-l+1;
      for(int k=1;k<l;k++){int i=k*d-1;M[i*N+j]+=c;M[j*N+i]+=c;}
      M[j*N+j]+=c;}}
}
static void setg(void){for(int i=0;i<N;i++){int64_t s=0;int32_t*r=M+i*N;for(int j=0;j<N;j++)s+=(int64_t)r[j]*x[j];g[i]=s;}}
static int64_t energy(void){int64_t s=0;for(int i=0;i<N;i++)s+=x[i]*g[i];return s;}
static int B=12; static int64_t xa[32],ga[32],h[32]; static int32_t Bl[32*32];
static int winopt(int p){
  for(int a=0;a<B;a++){xa[a]=x[p+a];ga[a]=g[p+a];
    for(int c=0;c<B;c++)Bl[a*B+c]=M[(p+a)*N+(p+c)];}
  for(int a=0;a<B;a++)h[a]=0;
  int64_t S=0,Q=0,bestD=0; uint32_t bestT=0,T=0,total=1u<<B;
  for(uint32_t k=1;k<total;k++){
    int a=__builtin_ctz(k);
    if(T>>a&1){ Q-=2*xa[a]*h[a]-Bl[a*B+a]; S-=xa[a]*ga[a]; for(int c=0;c<B;c++)h[c]-=(int64_t)Bl[c*B+a]*xa[a]; T&=~(1u<<a);}
    else { Q+=2*xa[a]*h[a]+Bl[a*B+a]; S+=xa[a]*ga[a]; for(int c=0;c<B;c++)h[c]+=(int64_t)Bl[c*B+a]*xa[a]; T|=1u<<a;}
    int64_t D=-4*S+4*Q; if(D<bestD){bestD=D;bestT=T;}
  }
  if(bestD>=0)return 0;
  for(int a=0;a<B;a++) if(bestT>>a&1){int i=p+a;int64_t xi=x[i];int32_t*r=M+i*N;for(int j=0;j<N;j++)g[j]-=2*(int64_t)r[j]*xi;}
  for(int a=0;a<B;a++) if(bestT>>a&1) x[p+a]=-x[p+a];
  return 1;
}
int main(int argc,char**argv){
  if(argc>1)B=atoi(argv[1]);
  buildM();
  for(int i=0;i<N;i++)x[i]=(__builtin_popcount(i)&1)?-1:1;
  setg(); printf("E0=%lld\n",(long long)energy());fflush(stdout);
  for(int sweep=0;sweep<12;sweep++){
    int cnt=0;
    for(int p=0;p+B<=N;p++) if(winopt(p))cnt++;
    int64_t e=energy();
    // verify against direct
    int64_t Ed=0;
    for(int d=1;d<=N;d++){int64_t t=0;for(int i=d;i<=N;i+=d){t+=x[i-1];Ed+=t*t;}}
    printf("sweep %d changes=%d E=%lld direct=%lld %s\n",sweep,cnt,(long long)e,(long long)Ed,e==Ed?"OK":"BAD");fflush(stdout);
    if(cnt==0)break;
  }
  return 0;
}
