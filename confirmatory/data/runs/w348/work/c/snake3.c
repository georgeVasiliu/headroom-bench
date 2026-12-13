#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define MAXL 1100

static int nbr[N][6];
static int buf[MAXL], head, len;
static int cnt[N]; static char inpath[N];
static int best[MAXL], bestlen=0;
static int cur[MAXL], curlen=0;
static unsigned long long rs;
static double RANDOMNESS=10.0;
static int KMAX=12; static int ACCMAX=0; static int PBEST=30; static int SINCEIMP=20000;
static long long iters=0, restarts=0;

static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>16);}
static inline int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}

static void push_back(int v){ buf[head+len]=v; len++; inpath[v]=1; for(int k=0;k<6;k++) cnt[nbr[v][k]]++; }
static void pop_back(){ int v=buf[head+len-1]; len--; inpath[v]=0; for(int k=0;k<6;k++) cnt[nbr[v][k]]--; }
static void push_front(int v){ head--; buf[head]=v; len++; inpath[v]=1; for(int k=0;k<6;k++) cnt[nbr[v][k]]++; }
static void pop_front(){ int v=buf[head]; head++; len--; inpath[v]=0; for(int k=0;k<6;k++) cnt[nbr[v][k]]--; }

static void savebest(){
  if(len>bestlen){
    bestlen=len; memcpy(best,buf+head,len*sizeof(int));
    FILE*f=fopen("/work/best.txt","w");
    for(int i=0;i<len;i++){int v=best[i]; fprintf(f,"%d %d %d\n", v/(NY*NZ), (v/NZ)%NY, v%NZ);}
    fclose(f);
  }
}

static void loadpath(const int*P,int n){
  memset(cnt,0,sizeof(cnt)); memset(inpath,0,sizeof(inpath));
  head=MAXL/2; len=0;
  for(int i=0;i<n;i++) push_back(P[i]);
}

static int cand[6], cscore[6];
static int trygrow(int front){
  int e = front ? buf[head] : buf[head+len-1];
  int nc=0;
  for(int k=0;k<6;k++){
    int v=nbr[e][k];
    if(!inpath[v] && cnt[v]==1){
      int s=0;
      for(int j=0;j<6;j++) if(cnt[nbr[v][j]]==0) s++;
      cand[nc]=v; cscore[nc]=s; nc++;
    }
  }
  if(nc==0) return 0;
  int bs=cscore[0];
  for(int i=1;i<nc;i++) if(cscore[i]<bs) bs=cscore[i];
  int pick;
  if((rnd()%1000) < (unsigned)(RANDOMNESS*10.0)) pick=rnd()%nc;
  else {
    int c=0; for(int i=0;i<nc;i++) if(cscore[i]==bs) c++;
    int t=rnd()%c;
    for(int i=0;i<nc;i++) if(cscore[i]==bs){ if(t==0){pick=i;break;} t--; }
  }
  if(front) push_front(cand[pick]); else push_back(cand[pick]);
  return 1;
}

static void grow(){
  while(1){
    if(trygrow(0)) continue;
    if(trygrow(1)) continue;
    break;
  }
}

int main(int argc,char**argv){
  double tlim = argc>1? atof(argv[1]) : 30.0;
  rs = argc>2? (unsigned long long)atoll(argv[2])*2654435761ULL+12345ULL : 88172645463325252ULL;
  if(argc>3) RANDOMNESS=atof(argv[3]); if(argc>4) KMAX=atoi(argv[4]); if(argc>5) ACCMAX=atoi(argv[5]); if(argc>6) PBEST=atoi(argv[6]); if(argc>7) SINCEIMP=atoi(argv[7]);
  if(rs==0) rs=12345;
  for(int i=0;i<50;i++) rnd();

  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),c=0;
    nbr[v][c++]=idx((x+1)%NX,y,z); nbr[v][c++]=idx((x+NX-1)%NX,y,z);
    nbr[v][c++]=idx(x,(y+1)%NY,z); nbr[v][c++]=idx(x,(y+NY-1)%NY,z);
    nbr[v][c++]=idx(x,y,(z+1)%NZ); nbr[v][c++]=idx(x,y,(z+NZ-1)%NZ);
  }
  // load previous best if exists
  FILE*bf=fopen("/work/best.txt","r"); 
  if(bf){ int a,b,c; while(fscanf(bf,"%d %d %d",&a,&b,&c)==3 && bestlen<MAXL){ best[bestlen++]=idx(a,b,c);} fclose(bf);}
  clock_t t0=clock();

  long long sinceimp=0;
  while(1){
    double e=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(e>tlim) break;
    // restart from best or scratch
    restarts++;
    if(bestlen>0 && (int)(rnd()%100)<PBEST){
      loadpath(best,bestlen);
    } else {
      int start = rnd()%N;
      memset(cnt,0,sizeof(cnt)); memset(inpath,0,sizeof(inpath)); head=MAXL/2; len=0;
      push_back(start);
    }
    grow();
    savebest();
    memcpy(cur,buf+head,len*sizeof(int)); curlen=len;
    int localbest=len;
    // ILS
    while(1){
      if((iters++ & 255)==0){
        double e2=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(e2>tlim) goto done;
      }
      // perturb
      loadpath(cur,curlen);
      int K;
      if((rnd()%100)<15) K = 1 + rnd()%250; else K = 1 + rnd()%KMAX;
      int side = rnd()&1;
      if(side==0){ int k=K; if(k>len-1) k=len-1; for(int i=0;i<k;i++) pop_back(); }
      else { int k=K; if(k>len-1) k=len-1; for(int i=0;i<k;i++) pop_front(); }
      grow();
      savebest();
      if(len>=curlen-((int)(rnd()%(ACCMAX+1)))){ curlen=len; memcpy(cur,buf+head,len*sizeof(int)); if(len>localbest){localbest=len; sinceimp=0;} }
      if(sinceimp>SINCEIMP){ break; }
      sinceimp++;
    }
  }
done:
  fprintf(stderr,"bestlen=%d iters=%lld restarts=%lld\n",bestlen,iters,restarts);
  return 0;
}
