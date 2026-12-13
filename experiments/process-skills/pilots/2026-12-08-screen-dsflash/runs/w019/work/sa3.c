#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 20
static int L[N][N],BEST[N][N],SAVE[N][N];
static int bestcount=-1;
static int cnt(int M[N][N]){int tot=0;static int lo[400],hi[400];
 for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++){memset(lo,0,sizeof lo);memset(hi,0,sizeof hi);
  for(int c=0;c<N;c++){int a=M[r1][c],b=M[r2][c];if(a<b)lo[a*N+b]++;else hi[b*N+a]++;}
  for(int k=0;k<400;k++)tot+=lo[k]*hi[k];}
 return tot;}
static unsigned long long rs;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double ur(){return (xr()>>11)*0x1.0p-53;}
static void trade(int isrow,int p,int q){
 static int perm[N],vis[N],pos[N];int other[N];
 for(int c=0;c<N;c++){int s=isrow?L[p][c]:L[c][p];perm[s]=isrow?L[q][c]:L[c][q];}
 memset(vis,0,sizeof vis);int ncyc=0,starts[N],lens[N];
 for(int s=0;s<N;s++)if(!vis[s]){int x=s,len=0;while(!vis[x]){vis[x]=1;x=perm[x];len++;}if(len>=2){starts[ncyc]=s;lens[ncyc]=len;ncyc++;}}
 if(!ncyc)return;
 int pick=xr()%ncyc,s0=starts[pick],len=lens[pick],m=0,x=s0;
 for(int i=0;i<len;i++){int idx=0;while((isrow?L[p][idx]:L[idx][p])!=x)idx++;other[m++]=idx;x=perm[x];}
 for(int i=0;i<m;i++){int c=other[i];int t=isrow?L[p][c]:L[c][p];if(isrow){L[p][c]=L[q][c];L[q][c]=t;}else{L[c][p]=L[c][q];L[c][q]=t;}}
}
int main(int argc,char**argv){
 int seed=atoi(argv[1]);long tot_it=atol(argv[2]);int mode=atoi(argv[3]);double T0=atof(argv[4]),T1=atof(argv[5]);
 rs=88172645463325252ULL+seed*0x9E3779B97F4A7C15ULL;for(int i=0;i<5;i++)xr();
 if(mode==1)for(int r=0;r<N;r++)for(int c=0;c<N;c++)L[r][c]=(r%2==0)?(c+r)%N:((r-c)%N+N)%N;
 else if(mode==2)for(int e=0;e<N;e++)for(int f=0;f<N;f++){int i=e/2,t=e%2,j=f/2,s=f%2;int k=(i+(t?(10-j)%10:j))%10;L[e][f]=k*2+(t^s);}
 else for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=(i+j)%N;
 int cur=cnt(L);memcpy(BEST,L,sizeof L);bestcount=cur;
 long per=tot_it;
 for(long it=0;it<per;it++){
  double T=T0*pow(T1/T0,(double)it/per);
  memcpy(SAVE,L,sizeof L);
  int p=xr()%N,q=xr()%N;if(p==q)continue;
  trade(xr()&1,p,q);
  int nc=cnt(L),d=nc-cur;
  if(d>=0||ur()<exp(d/(double)T)){cur=nc;if(nc>bestcount){bestcount=nc;memcpy(BEST,L,sizeof L);}}
  else memcpy(L,SAVE,sizeof L);
  if(it%20000==19999){ if(cur<bestcount-20){ memcpy(L,BEST,sizeof L); cur=bestcount; } }
 }
 printf("seed%d mode%d best %d\n",seed,mode,bestcount);
 char fn[64];sprintf(fn,"/work/b%d_%d.txt",seed,mode);FILE*f=fopen(fn,"w");
 for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%d ",BEST[i][j]);fprintf(f,"\n");}fclose(f);
 return 0;}
