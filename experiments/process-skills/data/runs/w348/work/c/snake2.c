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
static int dfsbest[MAXL], dfsbestlen;
static unsigned long long rs;
static int KMAX=30, BUDGET=300, ACC=0, SINCEIMP=3000;
static long long iters=0, restarts=0, nodes=0;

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

static int cand[12];
static int gencand(){
  int nc=0;
  int b=buf[head+len-1];
  for(int k=0;k<6;k++){int v=nbr[b][k]; if(!inpath[v]&&cnt[v]==1) cand[nc++]=v;}
  int f=buf[head];
  for(int k=0;k<6;k++){int v=nbr[f][k]; if(!inpath[v]&&cnt[v]==1){int dup=0; for(int j=0;j<nc;j++) if(cand[j]==v) dup=1; if(!dup) cand[nc++]=v;}}
  return nc;
}
static int sideof[12];

static int budget;
static void dfs(){
  if(--budget<0) return;
  nodes++;
  if(len>dfsbestlen){ dfsbestlen=len; memcpy(dfsbest,buf+head,len*sizeof(int)); }
  if(len>bestlen) savebest();
  int nc=gencand();
  if(nc==0) return;
  // compute warnsdorff score
  int sc[12];
  for(int i=0;i<nc;i++){int s=0; for(int j=0;j<6;j++) if(cnt[nbr[cand[i]][j]]==0) s++; sc[i]=s; if(cand[i]==buf[head]||cand[i]==buf[head+len-1]) {} }
  // shuffle by score with randomness: simple insertion sort by score+random jitter
  for(int i=1;i<nc;i++){int v=cand[i],s=sc[i]; int j=i-1; while(j>=0 && sc[j]>s){cand[j+1]=cand[j];sc[j+1]=sc[j];j--;} cand[j+1]=v;sc[j+1]=s;}
  for(int i=0;i<nc;i++){
    int v=cand[i];
    if(cnt[v]!=1||inpath[v]) continue;
    int isfront = (v==buf[head]); // wrong check: need whether v adjacent to front only
    isfront = 0;
    for(int k=0;k<6;k++) if(nbr[v][k]==buf[head] && buf[head]!=buf[head+len-1]) { isfront=1; }
    if(isfront) push_front(v); else push_back(v);
    dfs();
    if(isfront) pop_front(); else pop_back();
    if(budget<0) return;
  }
}

int main(int argc,char**argv){
  double tlim = argc>1? atof(argv[1]) : 30.0;
  rs = argc>2? (unsigned long long)atoll(argv[2])*2654435761ULL+12345ULL : 88172645463325252ULL;
  if(rs==0) rs=12345;
  if(argc>3) KMAX=atoi(argv[3]);
  if(argc>4) BUDGET=atoi(argv[4]);
  if(argc>5) ACC=atoi(argv[5]);
  if(argc>6) SINCEIMP=atoi(argv[6]);
  for(int i=0;i<50;i++) rnd();
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),c=0;
    nbr[v][c++]=idx((x+1)%NX,y,z); nbr[v][c++]=idx((x+NX-1)%NX,y,z);
    nbr[v][c++]=idx(x,(y+1)%NY,z); nbr[v][c++]=idx(x,(y+NY-1)%NY,z);
    nbr[v][c++]=idx(x,y,(z+1)%NZ); nbr[v][c++]=idx(x,y,(z+NZ-1)%NZ);
  }
  FILE*bf=fopen("/work/best.txt","r");
  if(bf){ int a,b,c; while(fscanf(bf,"%d %d %d",&a,&b,&c)==3 && bestlen<MAXL){ best[bestlen++]=idx(a,b,c);} fclose(bf);}
  clock_t t0=clock();
  long long sinceimp=0;
  while(1){
    double e=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(e>tlim) break;
    restarts++;
    int start = rnd()%N;
    memset(cnt,0,sizeof(cnt)); memset(inpath,0,sizeof(inpath)); head=MAXL/2; len=0;
    push_back(start);
    budget=BUDGET; dfsbestlen=0; dfs();
    savebest();
    memcpy(cur,dfsbest,dfsbestlen*sizeof(int)); curlen=dfsbestlen;
    int localbest=curlen;
    while(1){
      if((iters++ & 63)==0){
        double e2=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(e2>tlim) goto done;
      }
      loadpath(cur,curlen);
      int K = 1 + rnd()%KMAX;
      if(rnd()&1){ int k=K; if(k>len-1)k=len-1; for(int i=0;i<k;i++) pop_back(); }
      else { int k=K; if(k>len-1)k=len-1; for(int i=0;i<k;i++) pop_front(); }
      budget=BUDGET; dfsbestlen=0; memcpy(dfsbest,buf+head,len*sizeof(int)); dfsbestlen=len; dfs();
      savebest();
      if(dfsbestlen>=curlen-ACC){ curlen=dfsbestlen; memcpy(cur,dfsbest,curlen*sizeof(int)); if(curlen>localbest){localbest=curlen; sinceimp=0;} }
      sinceimp++;
      if(sinceimp>SINCEIMP) break;
    }
  }
done:
  fprintf(stderr,"bestlen=%d iters=%lld restarts=%lld nodes=%lld\n",bestlen,iters,restarts,nodes);
  return 0;
}
