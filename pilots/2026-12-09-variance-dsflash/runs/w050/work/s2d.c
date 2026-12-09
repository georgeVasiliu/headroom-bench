#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define DX 7
#define DY 8
#define N (DX*DY)
static int adj[N][4],adjcnt[N],path_[N],pos_[N],len_,best_[N],bestlen_,cur_[N];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned long long)n); }
static void addv(int v){pos_[v]=len_;path_[len_++]=v;for(int i=0;i<4;i++)adjcnt[adj[v][i]]++;}
static void rollback(int L){while(len_>L){len_--;int v=path_[len_];pos_[v]=-1;for(int i=0;i<4;i++)adjcnt[adj[v][i]]--;}}
static void reverse_path(){int i=0,j=len_-1;while(i<j){int t=path_[i];path_[i]=path_[j];path_[j]=t;i++;j--;}for(int k=0;k<len_;k++)pos_[path_[k]]=k;}
static int cands(int*c){int u=path_[len_-1],n=0;for(int i=0;i<4;i++){int v=adj[u][i];if(pos_[v]<0&&adjcnt[v]==1)c[n++]=v;}return n;}
static void ext(){int c[4],n;while(1){n=cands(c);if(!n){reverse_path();n=cands(c);if(!n){reverse_path();break;}}addv(c[rndn(n)]);}}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):5.0;
  for(int x=0;x<DX;x++)for(int y=0;y<DY;y++){int v=x*DY+y;
    adj[v][0]=((x+1)%DX)*DY+y; adj[v][1]=((x+DX-1)%DX)*DY+y;
    adj[v][2]=x*DY+(y+1)%DY; adj[v][3]=x*DY+(y+DY-1)%DY;}
  rs^=(unsigned long long)time(NULL);
  clock_t t0=clock(); bestlen_=0; memset(pos_,-1,sizeof(pos_)); memset(adjcnt,0,sizeof(adjcnt)); len_=0;
  while(1){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlim)break;
    if(len_<3){rollback(0);addv(rndn(N));ext();continue;}
    int L=len_; memcpy(cur_,path_,sizeof(int)*L);
    if(rndn(2))reverse_path();
    int maxk=L-1;int k;unsigned r=rndn(100);
    if((int)r<70)k=1+rndn(maxk<4?maxk:4); else if((int)r<95)k=1+rndn(maxk<12?maxk:12); else k=1+rndn(maxk);
    if(k>maxk)k=maxk;
    rollback(L-k); ext();
    if(len_>bestlen_){bestlen_=len_;memcpy(best_,path_,sizeof(int)*len_);}
    if(len_<L){ if((double)(rnd()%1000000)/1e6 >= exp((double)(len_-L)/1.5)){ rollback(0); for(int i=0;i<L;i++)addv(cur_[i]); } }
  }
  printf("%d\n",bestlen_);
  for(int i=0;i<bestlen_;i++){int v=best_[i];printf("%d %d\n",v/DY,v%DY);}
  return 0;
}
