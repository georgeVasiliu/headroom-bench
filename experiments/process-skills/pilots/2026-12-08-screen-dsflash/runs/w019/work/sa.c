#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 20
static int L[N][N], T[N][N], BEST[N][N];
static int bestcount=-1;
int cnt(int M[N][N]){
  int tot=0;
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++){
    static int lo[400],hi[400];
    memset(lo,0,sizeof(int)*400); memset(hi,0,sizeof(int)*400);
    for(int c=0;c<N;c++){int a=M[r1][c],b=M[r2][c]; if(a<b) lo[a*N+b]++; else hi[b*N+a]++;}
    for(int k=0;k<400;k++) tot+=lo[k]*hi[k];
  }
  return tot;
}
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double ur(){return (xr()>>11)*0x1.0p-53;}
int main(int argc,char**argv){
  int seed=atoi(argv[1]); long iters=atol(argv[2]); double T0=atof(argv[3]), T1=atof(argv[4]);
  rs+=seed*2654435761ULL;
  // init: dihedral group D_10 table : elements (i,t) i in Z10, t in Z2 ; rows=elements, cols=elements, symbol = product
  // represent element index e = i*2+t ; product (i,t)*(j,s) = (i + (t? -j: j) mod 10, t^s)
  for(int e=0;e<N;e++)for(int f=0;f<N;f++){
    int i=e/2,t=e%2,j=f/2,s=f%2;
    int k = (i + (t? (10-j)%10 : j))%10;
    L[e][f] = k*2 + (t^s);
  }
  if(argc>5){ FILE*f=fopen(argv[5],"r"); for(int i=0;i<N;i++)for(int j=0;j<N;j++) fscanf(f,"%d",&L[i][j]); fclose(f);}
  int cur=cnt(L); memcpy(BEST,L,sizeof L); bestcount=cur;
  int vis[N],cyc[N];
  for(long it=0;it<iters;it++){
    double T=T0*pow(T1/T0,(double)it/(double)iters);
    int isrow = (xr()&1);
    // choose pair
    int p=(int)(xr()%N), q=(int)(xr()%N); if(p==q) continue;
    static int perm[N]; 
    if(isrow){
      for(int c=0;c<N;c++){ int s=L[p][c]; perm[s]=L[q][c]; }
    } else {
      for(int r=0;r<N;r++){ int s=L[r][p]; perm[s]=L[r][q]; }
    }
    // find cycles
    int ncyc=0, cycstart[N], cycloops=0; int tot=0;
    memset(vis,0,sizeof vis);
    int starts[N],lens[N];
    for(int s=0;s<N;s++){ if(!vis[s]){ int x=s,len=0; while(!vis[x]){vis[x]=1;x=perm[x];len++;} if(len>=2){starts[ncyc]=s;lens[ncyc]=len;ncyc++;} } }
    if(!ncyc) continue;
    int pick=(int)(xr()%ncyc); int s0=starts[pick], len=lens[pick];
    // gather
    int cols[N], m=0, x=s0;
    for(int i=0;i<len;i++){ if(isrow){ for(int c=0;c<N;c++) if(L[p][c]==x){cols[m++]=c;break;} } else { for(int r=0;r<N;r++) if(L[r][p]==x){cols[m++]=r;break;} } x=perm[x]; }
    // apply swap
    if(isrow){ for(int i=0;i<m;i++){int c=cols[i]; int t2=L[p][c]; L[p][c]=L[q][c]; L[q][c]=t2;} }
    else { for(int i=0;i<m;i++){int r=cols[i]; int t2=L[r][p]; L[r][p]=L[r][q]; L[r][q]=t2;} }
    int nc=cnt(L);
    int d=nc-cur;
    if(d>=0 || ur()<exp(d/T)){ cur=nc; if(nc>bestcount){bestcount=nc; memcpy(BEST,L,sizeof L);} }
    else { if(isrow){ for(int i=0;i<m;i++){int c=cols[i]; int t2=L[p][c]; L[p][c]=L[q][c]; L[q][c]=t2;} }
           else { for(int i=0;i<m;i++){int r=cols[i]; int t2=L[r][p]; L[r][p]=L[r][q]; L[r][q]=t2;} } }
  }
  // verify and write best
  int bc=cnt(BEST);
  printf("seed %d  final %d  best %d\n",seed,cur,bc);
  char fn[64]; sprintf(fn,"/work/best_%d.txt",seed); FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++) fprintf(f,"%d ",BEST[i][j]); fprintf(f,"\n");} fclose(f);
  return 0;
}
