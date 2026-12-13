#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 20
typedef unsigned long long u64;
u64 rs;
static inline u64 rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int ri(int n){return (int)(rnd()%(u64)n);}
int L[N][N],T[N][N],total,best;
int tpair(int i,int j){
  int col[N],sig[N];
  for(int c=0;c<N;c++)col[L[i][c]]=c;
  for(int a=0;a<N;a++)sig[a]=L[j][col[a]];
  int cnt=0;
  for(int a=0;a<N;a++)if(a<sig[a]&&sig[sig[a]]==a)cnt++;
  return cnt;
}
int valid(void){
  for(int i=0;i<N;i++){int s=0;for(int j=0;j<N;j++)s|=1<<L[i][j];if(s!=0xFFFFF)return 0;}
  for(int j=0;j<N;j++){int s=0;for(int i=0;i<N;i++)s|=1<<L[i][j];if(s!=0xFFFFF)return 0;}
  return 1;
}
void save(const char*p){
  if(!valid()){fprintf(stderr,"BADSAVE\n");return;}
  FILE*f=fopen(p,"w");
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)fprintf(f,"%d%c",L[i][j],j==N-1?'\n':' ');
  fclose(f);
}
void recompute(void){total=0;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){T[i][j]=tpair(i,j);total+=T[i][j];}}
int mv_cols[N],mv_oi[N],mv_oj[N],mv_k;
int do_move(int i,int j){
  int col[N],sig[N],cyc[N];
  if(!valid()){fprintf(stderr,"PREINVALID\n");exit(1);}
  for(int c=0;c<N;c++)col[L[i][c]]=c;
  for(int a=0;a<N;a++)sig[a]=L[j][col[a]];
  int a0=ri(N),k=0,a=a0;
  do{cyc[k]=a;mv_cols[k]=col[a];k++;a=sig[a];}while(a!=a0&&k<N);
  if(k<2)return 0;
  mv_k=k;
  for(int m=0;m<k;m++){mv_oi[m]=L[i][mv_cols[m]];mv_oj[m]=L[j][mv_cols[m]];}
  int s=ri(k),d=1+ri(k-1);
  for(int m=0;m<k;m++){L[i][mv_cols[m]]=cyc[(m+s)%k];L[j][mv_cols[m]]=cyc[(m+s+d)%k];}
  if(!valid()){fprintf(stderr,"CORRUPT i=%d j=%d k=%d s=%d d=%d\n",i,j,k,s,d);for(int q=0;q<k;q++)fprintf(stderr,"%d ",cyc[q]);fprintf(stderr,"\n");exit(1);}
  return 1;
}
void undo(int i,int j){for(int m=0;m<mv_k;m++){L[i][mv_cols[m]]=mv_oi[m];L[j][mv_cols[m]]=mv_oj[m];}}
int local_sum(int i,int j){
  int s=T[i][j];
  for(int x=0;x<N;x++){if(x==i||x==j)continue;s+=T[x<i?x:i][x<i?i:x]+T[x<j?x:j][x<j?j:x];}
  return s;
}
void refresh(int i,int j){
  for(int x=0;x<N;x++){if(x==i||x==j)continue;int p=x<i?x:i,q=x<i?i:x;T[p][q]=tpair(p,q);int r=x<j?x:j,u=x<j?j:x;T[r][u]=tpair(r,u);}
  T[i][j]=tpair(i,j);
}
int main(int argc,char**argv){
  rs=argc>1?strtoull(argv[1],0,10):12345ULL;
  long long iters=argc>2?atoll(argv[2]):1000000;
  double T0=argc>3?atof(argv[3]):1.5;
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=(i+j)%N;
  recompute();
  best=total; save("solution.txt");
  double T1=0.05;
  for(long long it=0;it<iters;it++){
    double temp=T0*pow(T1/T0,(double)it/(double)iters);
    int i=ri(N),j=ri(N);if(i==j)continue;if(i>j){int t=i;i=j;j=t;}
    if(!do_move(i,j))continue;
    int old=local_sum(i,j);
    refresh(i,j);
    int nw=local_sum(i,j);
    int delta=nw-old;
    int acc=(delta>=0);
    if(!acc){double u=(double)(rnd()>>11)/9007199254740992.0;if(u<exp((double)delta/temp))acc=1;}
    if(acc){
      total+=delta;
      if(total>best){best=total;save("solution.txt");fprintf(stderr,"it=%lld best=%d\n",it,best);}
    } else {
      undo(i,j);
      refresh(i,j);
    }
  }
  fprintf(stderr,"end total=%d best=%d valid=%d\n",total,best,valid());
  return 0;
}
