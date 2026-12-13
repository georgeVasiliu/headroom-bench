#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
int p;
long long A[64][64];
int a[64];
int main(int argc,char**argv){
  p=atoi(argv[1]);
  int p2=argc>2?atoi(argv[2]):p; /* variable count = p2 (<=p) for partial enumeration */
  /* build A: E = sum_{d,m} (sum_{i<=m} a[(i*d) mod p])^2 */
  long long cnt[64];
  for(int d=1;d<=N;d++){
    int Md=N/d;
    memset(cnt,0,sizeof(cnt));
    for(int m=1;m<=Md;m++){
      int r=(int)(((long long)m*d)%p);
      cnt[r]++;
      for(int x=0;x<p;x++) if(cnt[x]) for(int y=0;y<p;y++) if(cnt[y]) A[x][y]+=cnt[x]*cnt[y];
    }
  }
  /* sanity: check a random pattern */
  for(int i=0;i<p;i++)a[i]=1;
  long long cost=0;
  for(int x=0;x<p;x++)for(int y=0;y<p;y++)cost+=A[x][y]*a[x]*a[y];
  printf("p=%d all-plus cost=%lld\n",p,cost);
  /* enumerate 2^p2 assignments of first p2 vars, rest fixed to +1 */
  long long g[64];
  for(int x=0;x<p2;x++){long long s=0;for(int y=0;y<p;y++)s+=A[x][y]*a[y];g[x]=s;}
  long long bestcost=cost; int besta[64]; memcpy(besta,a,sizeof(a));
  long long total=1LL<<p2; int prev=0;
  for(long long step=1;step<total;step++){
    int gray=(int)(step^(step>>1)); int diff=gray^prev; int t=__builtin_ctz(diff); prev=gray;
    cost-=4LL*a[t]*g[t]-4LL*A[t][t];
    int old=a[t];
    for(int x=0;x<p2;x++) if(x!=t) g[x]-=2LL*A[x][t]*old;
    a[t]=-old;
    if(cost<bestcost){bestcost=cost;memcpy(besta,a,sizeof(a));}
  }
  printf("BESTCOST %lld\n",bestcost);
  for(int i=0;i<p;i++)putchar(besta[i]>0?'+':'-');
  putchar('\n');
  /* verify by direct computation */
  FILE*f=fopen("/tmp/per.txt","w");
  for(int i=1;i<=N;i++)fputc(besta[(i-1)%p]>0?'+':'-',f);
  fputc('\n',f);fclose(f);
  return 0;
}
