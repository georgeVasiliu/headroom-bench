#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>
#include <math.h>

#define DX 7
#define DY 8
#define DZ 9
#define N (DX*DY*DZ)

static int adj[N][6];
static int adjcnt[N];
static int path_[N], pos_[N], len_;
static int best_[N], bestlen_;
static int cur_[N], tail_[N];
static int blocked[N];
static int gen=0;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned long long)n); }

static double T=1.5;
static int SBUDGET=300;
static long long since=0;
static long long RESTART=1000000000;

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
    if(!nc){ reverse_path(); nc=cands(cand); if(!nc){ reverse_path(); break; } }
    addv(cand[rndn(nc)]); added++;
  }
  return added;
}

// splice move
static int si, svj, sbestq, sbudget;
static int sbestseq[N];
static int sdfs(){
  int base=len_;
  int u=path_[len_-1];
  if(len_>si+1 && adjcnt[svj]==1){
    int adjac=0; for(int k=0;k<6;k++) if(adj[u][k]==svj){adjac=1;break;}
    if(adjac){
      int q=len_-si;
      if(q>sbestq){
        sbestq=q;
        for(int t=0;t<q-1;t++) sbestseq[t]=path_[si+1+t];
        sbestseq[q-1]=svj;
      }
    }
  }
  int cand[6],nc=0;
  for(int k=0;k<6;k++){ int v=adj[u][k]; if(pos_[v]<0 && adjcnt[v]==1 && v!=svj && blocked[v]!=gen) cand[nc++]=v; }
  for(int t=nc-1;t>0;t--){int j=rndn(t+1);int tmp=cand[t];cand[t]=cand[j];cand[j]=tmp;}
  for(int t=0;t<nc;t++){
    if(sbudget<=0) break;
    sbudget--;
    addv(cand[t]);
    sdfs();
    rollback(base);
  }
  return 0;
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
  T = argc>3? atof(argv[3]) : 1.5;
  SBUDGET = argc>4? atoi(argv[4]) : 300;
  int DMAX = argc>5? atoi(argv[5]) : 10;
  int sp = argc>6? atoi(argv[6]) : 50;
  RESTART = argc>7? atoll(argv[7]) : 1000000000;
  for(int x=0;x<DX;x++)for(int y=0;y<DY;y++)for(int z=0;z<DZ;z++){
    int v=(x*DY+y)*DZ+z; int d=0;
    adj[v][d++]=((x+1)%DX*DY+y)*DZ+z;
    adj[v][d++]=((x+DX-1)%DX*DY+y)*DZ+z;
    adj[v][d++]=(x*DY+(y+1)%DY)*DZ+z;
    adj[v][d++]=(x*DY+(y+DY-1)%DY)*DZ+z;
    adj[v][d++]=(x*DY+y)*DZ+(z+1)%DZ;
    adj[v][d++]=(x*DY+y)*DZ+(z+DZ-1)%DZ;
  }
  rs ^= (unsigned long long)time(NULL)*2654435761ULL + (unsigned long long)getpid()*1099511628211ULL;
  for(int i=0;i<10;i++) rnd();
  clock_t t0=clock();
  bestlen_=0;
  memset(pos_,-1,sizeof(pos_));
  memset(adjcnt,0,sizeof(adjcnt));
  memset(blocked,0,sizeof(blocked));
  len_=0;
  long long iters=0,succ=0;
  while(1){
    if((iters&7)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlim) break;
      static double last=0;
      if(el>last+2.0){ last=el; fprintf(stderr,"t=%.0f best=%d iters=%lld succ=%lld\n",el,bestlen_,iters,succ); }
      if(since>RESTART && bestlen_>0){ rollback(0); for(int i=0;i<bestlen_;i++) addv(best_[i]); since=0; }
    }
    iters++; since++;
    if(len_<5){
      rollback(0);
      addv(rndn(N));
      extend_greedy();
      continue;
    }
    int L=len_;
    memcpy(cur_,path_,sizeof(int)*L);
    int improved=0;
    if(rndn(100)<sp && L>6){
      // splice move
      int d=2+rndn(DMAX-1);
      if(d>L-2) d=L-2;
      if(d<2){ rollback(0); for(int i=0;i<L;i++) addv(cur_[i]); continue; }
      si=rndn(L-d-1);
      svj=path_[si+d];
      gen++;
      for(int t=si+d+1;t<L;t++){
        int v=path_[t]; blocked[v]=gen;
        for(int k=0;k<6;k++) blocked[adj[v][k]]=gen;
      }
      for(int t=si+d+1;t<L;t++) tail_[t]=path_[t];
      rollback(si+1);
      sbestq=0; sbudget=SBUDGET;
      sdfs();
      if(sbestq>0){
        for(int t=0;t<sbestq-1;t++) addv(sbestseq[t]);
        addv(svj);
        for(int t=si+d+1;t<L;t++) addv(tail_[t]);
        int newlen=len_;
        if(newlen>L){ improved=1; succ++; }
        if(newlen>bestlen_){ bestlen_=newlen; memcpy(best_,path_,sizeof(int)*newlen); write_best(outfn); since=0; }
        int accept = improved || newlen==L || ((double)(rnd()%1000000)/1000000.0 < exp((double)(newlen-L)/T));
        if(!accept){ rollback(0); for(int i=0;i<L;i++) addv(cur_[i]); }
      } else {
        rollback(0); for(int i=0;i<L;i++) addv(cur_[i]);
      }
    } else {
      // tail LNS
      int mode=rndn(2); if(mode) reverse_path();
      int maxk=L-1; if(maxk<1) maxk=1;
      int k; unsigned r=rndn(100);
      if((int)r<70) k=1+rndn(maxk<4?maxk:4);
      else if((int)r<95) k=1+rndn(maxk<16?maxk:16);
      else k=1+rndn(maxk);
      if(k>maxk) k=maxk;
      rollback(L-k);
      extend_greedy();
      int newlen=len_;
      if(newlen>bestlen_){ bestlen_=newlen; memcpy(best_,path_,sizeof(int)*newlen); write_best(outfn); since=0; }
      int accept = (newlen>=L);
      if(!accept) accept = ((double)(rnd()%1000000)/1000000.0 < exp((double)(newlen-L)/T));
      if(!accept){ rollback(0); for(int i=0;i<L;i++) addv(cur_[i]); }
    }
  }
  fprintf(stderr,"iters=%lld succ=%lld best=%d\n",iters,succ,bestlen_);
  write_best(outfn);
  printf("%d\n",bestlen_);
  return 0;
}
