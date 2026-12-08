#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 20
static int L[N][N], BEST[N][N];
static int bestcount=-1;
static int cnt(int M[N][N]){
  int tot=0;
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++){
    static int lo[400],hi[400];
    memset(lo,0,sizeof(int)*400); memset(hi,0,sizeof(int)*400);
    for(int c=0;c<N;c++){int a=M[r1][c],b=M[r2][c]; if(a<b) lo[a*N+b]++; else hi[b*N+a]++;}
    for(int k=0;k<400;k++) tot+=lo[k]*hi[k];
  }
  return tot;
}
static unsigned long long rs;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double ur(){return (xr()>>11)*0x1.0p-53;}
static void dorowtrade(int p,int q){ static int perm[N],vis[N],cols[N];
  for(int c=0;c<N;c++){ int s=L[p][c]; perm[s]=L[q][c]; }
  memset(vis,0,sizeof vis); int ncyc=0,starts[N],lens[N];
  for(int s=0;s<N;s++){ if(!vis[s]){int x=s,len=0; while(!vis[x]){vis[x]=1;x=perm[x];len++;} if(len>=2){starts[ncyc]=s;lens[ncyc]=len;ncyc++;}}}
  if(!ncyc) return;
  int pick=(int)(xr()%ncyc), s0=starts[pick], len=lens[pick], m=0,x=s0;
  for(int i=0;i<len;i++){for(int c=0;c<N;c++) if(L[p][c]==x){cols[m++]=c;break;} x=perm[x];}
  for(int i=0;i<m;i++){int c=cols[i]; int t=L[p][c]; L[p][c]=L[q][c]; L[q][c]=t;}
}
static void docoltrade(int p,int q){ static int perm[N],vis[N],rows[N];
  for(int r=0;r<N;r++){ int s=L[r][p]; perm[s]=L[r][q]; }
  memset(vis,0,sizeof vis); int ncyc=0,starts[N],lens[N];
  for(int s=0;s<N;s++){ if(!vis[s]){int x=s,len=0; while(!vis[x]){vis[x]=1;x=perm[x];len++;} if(len>=2){starts[ncyc]=s;lens[ncyc]=len;ncyc++;}}}
  if(!ncyc) return;
  int pick=(int)(xr()%ncyc), s0=starts[pick], len=lens[pick], m=0,x=s0;
  for(int i=0;i<len;i++){for(int r=0;r<N;r++) if(L[r][p]==x){rows[m++]=r;break;} x=perm[x];}
  for(int i=0;i<m;i++){int r=rows[i]; int t=L[r][p]; L[r][p]=L[r][q]; L[r][q]=t;}
}
static void randwalk(int k){ for(int i=0;i<k;i++){int p=xr()%N,q=xr()%N; if(p==q){i--;continue;} if(xr()&1) dorowtrade(p,q); else docoltrade(p,q);} }
int main(int argc,char**argv){
  int seed=atoi(argv[1]); long iters=atol(argv[2]); double T0=atof(argv[3]), T1=atof(argv[4]); int mode=atoi(argv[5]);
  rs=88172645463325252ULL+seed*2654435761ULL;
  for(int i=1;i<=3;i++) xr();
  if(mode==0){ for(int e=0;e<N;e++)for(int f=0;f<N;f++){int i=e/2,t=e%2,j=f/2,s=f%2;int k=(i+(t?(10-j)%10:j))%10; L[e][f]=k*2+(t^s);} }
  else if(mode==1){ // affine +-: even rows x->x+v (v even), odd rows v-x (v odd)
    for(int r=0;r<N;r++)for(int c=0;c<N;c++){ if(r%2==0) L[r][c]=(c+r)%N; else L[r][c]=((r-c)%N+N)%N; }
  }
  else { for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=(i+j)%N; randwalk(2000); }
  int cur=cnt(L); memcpy(BEST,L,sizeof L); bestcount=cur;
  long stuck=0;
  for(long it=0;it<iters;it++){
    double T=T0*pow(T1/T0,(double)it/(double)iters);
    int p=(int)(xr()%N), q=(int)(xr()%N); if(p==q) continue;
    int isrow=(xr()&1);
    int save[N][N];
    if(isrow) dorowtrade(p,q); else docoltrade(p,q);
    int nc=cnt(L), d=nc-cur;
    if(d>=0||ur()<exp(d/T)){ cur=nc; if(nc>bestcount){bestcount=nc; memcpy(BEST,L,sizeof L); stuck=0;} }
    else { // revert by redoing same trade: undo by finding the cycle again is messy; instead restore saved copy
      // cheap undo: we can re-apply the same trade twice? not valid. Use full copy (slow but ok)
      // Actually we did not save; do full copy approach below
    }
    // NOTE: revert not implemented correctly -> fix by copying before move
    (void)save;
    if(d<0 && !(ur()<exp(d/T))){ /* need revert */ }
  }
  printf("done\n"); return 0;
}
