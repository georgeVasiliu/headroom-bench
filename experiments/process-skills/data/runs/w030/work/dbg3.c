#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 40
static int n;
static int L[MAXN][MAXN], inv[MAXN][MAXN], pos[MAXN][MAXN];
static int T[MAXN][MAXN];
static long long total;
static unsigned long long rngstate;
static inline unsigned long long rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline int rndi(int m){ return (int)(rnd()%(unsigned long long)m); }
static inline int pairt(int r1,int r2){ int c=0; for(int s=0;s<n;s++){ int t2=L[r2][inv[r1][s]]; if(t2>s && L[r2][inv[r1][t2]]==s) c++; } return c; }
static long long recompute(){ long long t=0; for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++) t+=pairt(r1,r2); return t;}
static inline void setcell(int r,int c,int v){ L[r][c]=v; inv[r][v]=c; pos[v][c]=r; }
static int inrow[MAXN];
static long long sumAffected(int*rows,int k){
  for(int i=0;i<n;i++) inrow[i]=0;
  for(int i=0;i<k;i++) inrow[rows[i]]=1;
  long long s=0;
  for(int i=0;i<k;i++){ int r=rows[i];
    for(int r2=0;r2<n;r2++){ if(r2==r) continue; if(inrow[r2] && r2<r) continue; int lo=r<r2?r:r2, hi=r<r2?r2:r; s+=T[lo][hi]; } }
  return s;
}
static void updateAffected(int*rows,int k){
  for(int i=0;i<k;i++){ int r=rows[i];
    for(int r2=0;r2<n;r2++){ if(r2==r) continue; int lo=r<r2?r:r2, hi=r<r2?r2:r; T[lo][hi]=pairt(lo,hi); } }
}
int main(int argc,char**argv){
  n=atoi(argv[1]); int iters=atoi(argv[2]);
  rngstate=12345;
  for(int r=0;r<n;r++)for(int c=0;c<n;c++) L[r][c]=(r+c)%n;
  for(int r=0;r<n;r++)for(int s=0;s<n;s++) inv[r][s]=-1;
  for(int s=0;s<n;s++)for(int c=0;c<n;c++) pos[s][c]=-1;
  for(int r=0;r<n;r++)for(int c=0;c<n;c++){ inv[r][L[r][c]]=c; pos[L[r][c]][c]=r; }
  total=0; for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++){ T[r1][r2]=pairt(r1,r2); total+=T[r1][r2]; }
  int rows[MAXN];
  for(int it=0;it<iters;it++){
    int a=rndi(n),b=rndi(n); if(a==b) continue;
    int visited[MAXN]={0}, allcyc[MAXN][MAXN], cylen[MAXN], ncyc=0;
    for(int start=0;start<n;start++){ if(visited[start])continue; int len=0,r=start;
      do{ visited[r]=1; allcyc[ncyc][len++]=r; r=pos[b][inv[r][a]]; }while(r!=start&&len<n);
      cylen[ncyc++]=len; }
    int cnt=0; for(int i=0;i<ncyc;i++) if(cylen[i]>=3) cnt++;
    if(cnt==0) continue;
    int which=rndi(cnt),pick=-1; for(int i=0;i<ncyc;i++){ if(cylen[i]>=3){ if(which==0){pick=i;break;} which--; } }
    int k=cylen[pick]; memcpy(rows,allcyc[pick],sizeof(int)*k);
    long long olds=sumAffected(rows,k);
    for(int i=0;i<k;i++){ int r=rows[i]; int ca=inv[r][a], cb=inv[r][b]; setcell(r,ca,b); setcell(r,cb,a); }
    updateAffected(rows,k);
    long long news=sumAffected(rows,k);
    long long delta=news-olds;
    if(delta>=0 || rnd()%2){ total+=delta; }
    else { for(int i=0;i<k;i++){ int r=rows[i]; int ca=inv[r][a], cb=inv[r][b]; setcell(r,ca,b); setcell(r,cb,a); } updateAffected(rows,k); }
    long long rc=recompute();
    if(rc!=total){ printf("MISMATCH it=%d total=%lld recompute=%lld olds=%lld news=%lld k=%d\n",it,total,rc,olds,news,k); return 0;}
  }
  printf("ok total=%lld\n",total);
  return 0;
}
