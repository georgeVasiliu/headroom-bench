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
static int cur_[N];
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
static int cands(int *cand){
  int u=path_[len_-1],nc=0;
  for(int i=0;i<6;i++){int v=adj[u][i]; if(pos_[v]<0 && adjcnt[v]==1) cand[nc++]=v;}
  return nc;
}
static int extend_greedy(){
  int added=0,cand[6],nc;
  while(1){
    nc=cands(cand);
    if(!nc){
      // try other end
      reverse_path();
      nc=cands(cand);
      if(!nc){ reverse_path(); break; }
    }
    addv(cand[rndn(nc)]);
    added++;
  }
  return added;
}

static int dfs_budget;
static int bestseq[N];
static int dfs_ext(){
  int base=len_;
  int cand[6],nc=cands(cand);
  if(!nc) return 0;
  for(int i=nc-1;i>0;i--){int j=rndn(i+1);int t=cand[i];cand[i]=cand[j];cand[j]=t;}
  int bestadd=0;
  for(int i=0;i<nc;i++){
    if(dfs_budget<=0) break;
    dfs_budget--;
    addv(cand[i]);
    int a=1+dfs_ext();
    if(a>bestadd){
      bestadd=a;
      for(int t=0;t<a;t++) bestseq[base+t]=path_[base+t];
    }
    rollback(base);
  }
  for(int t=0;t<bestadd;t++) addv(bestseq[base+t]);
  return bestadd;
}
static int extend_dfs(int budget){
  int total=0;
  while(1){
    dfs_budget=budget;
    int a=dfs_ext();
    if(a==0){
      reverse_path();
      dfs_budget=budget;
      a=dfs_ext();
      if(a==0){ reverse_path(); break; }
    }
    total+=a;
  }
  return total;
}

static int validate(){
  int seen[N]; for(int i=0;i<N;i++) seen[i]=0;
  for(int i=0;i<len_;i++){ if(seen[path_[i]]) {fprintf(stderr,"DUP at %d val %d\n",i,path_[i]); return 0;} seen[path_[i]]=1; }
  for(int i=0;i+1<len_;i++){
    int ok=0; for(int j=0;j<6;j++) if(adj[path_[i]][j]==path_[i+1]) ok=1;
    if(!ok){fprintf(stderr,"NONADJ at %d\n",i); return 0;}
  }
  for(int i=0;i<len_;i++) for(int j=i+2;j<len_;j++){
    for(int k=0;k<6;k++) if(adj[path_[i]][k]==path_[j]){fprintf(stderr,"CHORD %d %d\n",i,j);return 0;}
  }
  return 1;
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
  int budget = argc>3? atoi(argv[3]) : 0;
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
    if((iters&15)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlim) break;
    }
    iters++;
    if(len_<5){
      rollback(0);
      addv(rndn(N));
      if(budget) extend_dfs(budget); else extend_greedy();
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
      memcpy(cur_,path_,sizeof(int)*L);
      rollback(L-k);
      if(budget) extend_dfs(budget); else extend_greedy();
      if(!validate()){ fprintf(stderr,"INVALID after move, L=%d k=%d len=%d\n",L,k,len_); exit(1);} 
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
        rollback(0);
        for(int i=0;i<L;i++) addv(cur_[i]);
      }
    }
  }
  fprintf(stderr,"iters=%lld best=%d\n",iters,bestlen_);
  write_best(outfn);
  printf("%d\n",bestlen_);
  return 0;
}
