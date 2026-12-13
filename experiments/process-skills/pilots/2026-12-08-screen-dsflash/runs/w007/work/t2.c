#include <stdio.h>
#include <stdlib.h>
#define N 12
int x[N+1],M[N+1],off[N+2],S[200]; long long P[200];
int main(){
  off[1]=0;
  for(int d=1;d<=N;d++){M[d]=N/d; if(d>1) off[d]=off[d-1]+M[d-1]+1;}
  srand(1); for(int i=1;i<=N;i++) x[i]=(rand()&1)?1:-1;
  for(int d=1;d<=N;d++){int m=M[d],b=off[d];long long t=0,p=0;P[b]=0;
    for(int i=1;i<=m;i++){S[b+i]=x[i*d];t+=S[b+i];p+=t;P[b+i]=p;}}
  long long E=0; for(int d=1;d<=N;d++){long long t=0;for(int i=1;i<=M[d];i++){t+=x[i*d];E+=t*t;}}
  printf("E=%lld d1 block:",E); for(int i=1;i<=M[1];i++)printf(" %d",S[off[1]+i]); printf("\n");
  int j=6, dx=-2*x[j];
  long long delta=0;
  for(int d=1;d<=N;d++) if(j%d==0){int k=j/d;int b=off[d];
    long long sumS=P[b+M[d]]-P[b+k-1];int cnt=M[d]-k+1;
    delta+=2*dx*sumS+4LL*cnt;
    printf("d=%d k=%d sumS=%lld cnt=%d\n",d,k,sumS,cnt);}
  x[j]+=dx; long long E2=0;for(int d=1;d<=N;d++){long long t=0;for(int i=1;i<=M[d];i++){t+=x[i*d];E2+=t*t;}}
  printf("delta=%lld true=%lld\n",delta,E2-E);
  x[j]=x[j]; /* already updated */
  for(int d=1;d<=N;d++) if(j%d==0){int k=j/d;int b=off[d];int m=M[d];
    for(int t=k;t<=m;t++){S[b+t]+=dx;P[b+t]+=(long long)dx*(t-k+1);} }
  for(int d=1;d<=N;d++){int b=off[d];long long t=0,p=0;
    for(int i=1;i<=M[d];i++){ if(S[b+i]!=x[i*d]) printf("BADD x d=%d i=%d S=%d x=%d\n",d,i,S[b+i],x[i*d]); t+=x[i*d]; p+=t; if(P[b+i]!=p) printf("BADP d=%d i=%d P=%lld p=%lld\n",d,i,P[b+i],p);}}
  printf("done\n");
  return 0;
}
