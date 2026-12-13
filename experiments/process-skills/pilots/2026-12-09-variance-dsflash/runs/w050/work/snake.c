#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define DX 7
#define DY 8
#define DZ 9
#define N (DX*DY*DZ)

static int adj[N][6];
static int adjcnt[N];
static int path_[N], pos_[N], len_;
static int best_[N], bestlen_;
static int suffix[N];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned long long)n); }

static void addv(int v){
  pos_[v]=len_; path_[len_++]=v;
  for(int i=0;i<6;i++) adjcnt[adj[v][i]]++;
}
static void rollback(int L){
  while(len_>L){
    len_--; int v=path_[len_];
    pos_[v]=-1;
    for(int i=0;i<6;i++) adjcnt[adj[v][i]]--;
  }
}
static void reverse_path(){
  int i=0,j=len_-1;
  while(i<j){int t=path_[i];path_[i]=path_[j];path_[j]=t;i++;j--;}
  for(int k=0;k<len_;k++) pos_[path_[k]]=k;
}
static int extend_greedy(){
  int added=0;
  while(1){
    int u=path_[len_-1];
    int cand[6],nc=0;
    for(int i=0;i<6;i++){int v=adj[u][i]; if(pos_[v]<0 && adjcnt[v]==1) cand[nc++]=v;}
    if(!nc) break;
    addv(cand[rndn(nc)]);
    added++;
  }
  return added;
}

static void write_best(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestlen_;i++){
    int v=best_[i];
    int x=v/(DY*DZ), y=(v/DZ)%DY, z=v%DZ;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

int main(int argc,char**argv){
  double tlim = argc>1? atof(argv[1]) : 10.0;
  const char* outfn = argc>2? argv[2] : "best.txt";
  // build graph
  for(int x=0;x<DX;x++)for(int y=0;y<DY;y++)for(int z=0;z<DZ;z++){
    int v=(x*DY+y)*DZ+z; int d=0;
    adj[v][d++]=((x+1)%DX*DY+y)*DZ+z;
    adj[v][d++]=((x+DX-1)%DX*DY+y)*DZ+z;
    adj[v][d++]=(x*DY+(y+1)%DY)*DZ+z;
    adj[v][d++]=(x*DY+(y+DY-1)%DY)*DZ+z;
    adj[v][d++]=(x*DY+y)*DZ+(z+1)%DZ;
    adj[v][d++]=(x*DY+y)*DZ+(z+DZ-1)%DZ;
  }
  rs ^= (unsigned long long)time(NULL);
  for(int i=0;i<10;i++) rnd();
  clock_t t0=clock();
  bestlen_=0;
  memset(pos_,-1,sizeof(pos_));
  memset(adjcnt,0,sizeof(adjcnt));
  len_=0;
  long long iters=0;
  double T=1.5;
  while(1){
    if((iters&63)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlim) break;
    }
    iters++;
    if(len_<5){
      // random restart
      rollback(0);
      addv(rndn(N));
      extend_greedy();
    } else {
      int mode=rndn(2);
      if(mode) reverse_path();
      int L=len_;
      int maxk = L-1; if(maxk<1) maxk=1;
      int k;
      unsigned r=rndn(100);
      if(r<70) k=1+rndn(maxk<4?maxk:4);
      else if(r<95) k=1+rndn(maxk<16?maxk:16);
      else k=1+rndn(maxk);
      if(k>maxk) k=maxk;
      // save suffix
      for(int i=0;i<k;i++) suffix[i]=path_[L-k+i];
      rollback(L-k);
      extend_greedy();
      int newlen=len_;
      if(newlen>bestlen_){
        bestlen_=newlen; memcpy(best_,path_,sizeof(int)*newlen);
        write_best(outfn);
      }
      int accept = (newlen>=L);
      if(!accept){
        double p = exp((double)(newlen-L)/T);
        if((double)(rnd()%1000000)/1000000.0 < p) accept=1;
      }
      if(!accept){
        rollback(L-k);
        for(int i=0;i<k;i++) addv(suffix[i]);
      }
    }
  }
  fprintf(stderr,"iters=%lld best=%d\n",iters,bestlen_);
  write_best(outfn);
  printf("%d\n",bestlen_);
  return 0;
}
