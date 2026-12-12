#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 20
static int A[2][N][N], IV[2][N][N];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int m){return (int)(xr()%(unsigned long long)m);}
static long long total,best,nmov=0,nacc=0;

static int pc(int o,int i,int j){
  int c=0; const int*ri=IV[o][i]; const int*rj=A[o][j];
  for(int s=0;s<N;s++){int t=rj[ri[s]]; if(t!=s&&rj[ri[t]]==s)c++;}
  return c>>1;
}
static void rebuild(int o){
  for(int r=0;r<N;r++)for(int s=0;s<N;s++)IV[o][r][s]=0;
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)IV[o][r][A[o][r][c]]=c;
}
static void mirror(int o){
  int p=1-o;
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)A[p][c][r]=A[o][r][c];
  rebuild(p);
}
static long long fullcount(void){
  long long t=0;
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)t+=pc(0,i,j);
  return t;
}
static void apply(int o,int i,int j,int*cols,int k){
  int p=1-o;
  for(int x=0;x<k;x++){
    int c=cols[x];
    int a=A[o][i][c],b=A[o][j][c];
    A[o][i][c]=b;A[o][j][c]=a;
    IV[o][i][b]=c;IV[o][j][a]=c;
    /* mirror: A[p][c][i] and A[p][c][j] swap */
    A[p][c][i]=b;A[p][c][j]=a;
    IV[p][c][b]=i;IV[p][c][a]=j;
  }
}
static int pickcycle(int o,int i,int j,int*cols){
  int sig[N],buf[N],cyc[N],nc=0; char seen[N];
  for(int s=0;s<N;s++) sig[s]=A[o][j][IV[o][i][s]];
  memset(seen,0,N);
  for(int s=0;s<N;s++){ if(seen[s])continue; int len=0,x=s;
    while(!seen[x]){seen[x]=1;buf[len++]=x;x=sig[x];}
    if(len>=2&&(nc==0||rnd(nc+1)==0)){for(int q=0;q<len;q++)cyc[q]=buf[q];nc=len;}
  }
  if(!nc)return 0;
  for(int q=0;q<nc;q++)cols[q]=IV[o][i][cyc[q]];
  return nc;
}
static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,c?" %d":"%d",A[0][r][c]);fprintf(f,"\n");}
  fclose(f);
}
int main(int argc,char**argv){
  rs^=(unsigned long long)time(NULL)*2654435761ULL;
  int idx[10][2];int cnt=0;
  for(int i=0;i<10;i++)for(int j=0;j<2;j++)idx[i][j]=cnt++;
  for(int i=0;i<10;i++)for(int j=0;j<2;j++){int r=idx[i][j];
    for(int k=0;k<10;k++)for(int l=0;l<2;l++){
      int s=(j==0)?(i+k)%10:(i-k+10)%10;
      A[0][r][idx[k][l]]=idx[s][(j+l)%2];}}
  rebuild(0);mirror(0);
  total=fullcount();best=total;
  fprintf(stderr,"start %lld\n",total);
  save("/work/best.txt");
  long long iters=atoll(argv[1]); int segs=atoi(argv[2]);
  double T0=atof(argv[3]),T1=atof(argv[4]);
  long long per=iters/segs;
  int cols[N];
  for(int seg=0;seg<segs;seg++){
    double T=T0*pow(T1/T0,segs>1?(double)seg/(segs-1):0.0);
    for(long long it=0;it<per;it++){
      int o=rnd(2);
      int i=rnd(N),j=rnd(N); if(i==j)continue;
      int k=pickcycle(o,i,j,cols); if(!k)continue;
      int a=i<j?i:j,b=i<j?j:i;
      long long before=0,after=0;
      for(int q=0;q<N;q++){if(q==a||q==b)continue;
        before+=(a<q)?pc(o,a,q):pc(o,q,a); before+=(b<q)?pc(o,b,q):pc(o,q,b);}
      before+=pc(o,a,b);
      apply(o,i,j,cols,k);nmov++;
      for(int q=0;q<N;q++){if(q==a||q==b)continue;
        after+=(a<q)?pc(o,a,q):pc(o,q,a); after+=(b<q)?pc(o,b,q):pc(o,q,b);}
      after+=pc(o,a,b);
      long long d=after-before; if(it<6)fprintf(stderr,"it %lld o %d d %lld before %lld after %lld k %d\n",it,o,d,before,after,k);
      if(d>=0||(double)(xr()%1000000)/1e6<exp((double)d/T)){
        total+=d;nacc++;
        if(total>best){best=total;save("/work/best.txt");
          if(best%10==0)fprintf(stderr,"best %lld seg %d it %lld\n",best,seg,it);}
      } else apply(o,i,j,cols,k);
    }
    total=fullcount();
    fprintf(stderr,"seg %d total %lld best %lld mov %lld acc %lld\n",seg,total,best,nmov,nacc);
    if(total>best){best=total;save("/work/best.txt");}
  }
  printf("best %lld\n",best);
  return 0;
}
