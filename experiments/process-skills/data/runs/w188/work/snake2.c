#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

int nb[NV][6];
int cnt[NV];
char inpath[NV];
int path[NV], plen;
int best[NV], bestlen;
long long nodes, budget;
int freeCount;
int mode, Kmax, B;

static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long rnd(){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return rngstate; }

static inline void addv(int v){
  if(cnt[v]==0) freeCount--;
  inpath[v]=1; path[plen++]=v;
  for(int i=0;i<6;i++){int u=nb[v][i]; if(cnt[u]==0) freeCount--; cnt[u]++;}
}
static inline void remv(int v){
  plen--; inpath[v]=0;
  for(int i=0;i<6;i++){int u=nb[v][i]; cnt[u]--; if(cnt[u]==0) freeCount++;}
  if(cnt[v]==0) freeCount++;
}

static void save(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestlen;i++){
    int v=best[i]; int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

static void load(int*arr,int len){
  plen=0; memset(cnt,0,sizeof(cnt)); memset(inpath,0,sizeof(inpath)); freeCount=NV;
  for(int i=0;i<len;i++) addv(arr[i]);
}

static inline int fcount(int w){
  int c=0;
  for(int i=0;i<6;i++){int u=nb[w][i]; if(!inpath[u]&&cnt[u]==0) c++;}
  return c;
}

void dfs(int e){
  if(nodes>=budget) return;
  nodes++;
  if(plen>bestlen){bestlen=plen; memcpy(best,path,sizeof(int)*plen); save();}
  if(plen+freeCount<=bestlen) return;
  int cand[6], sc[6], k=0;
  for(int i=0;i<6;i++){int w=nb[e][i]; if(!inpath[w]&&cnt[w]==1){cand[k]=w; sc[k]=0; k++;}}
  if(k==0) return;
  if(k>1){
    if(mode==0){
      for(int i=k-1;i>0;i--){int j=(int)(rnd()%(unsigned)(i+1)); int t=cand[i];cand[i]=cand[j];cand[j]=t;}
    } else {
      for(int i=0;i<k;i++) sc[i]=fcount(cand[i]);
      for(int i=k-1;i>0;i--) for(int j=0;j<i;j++){
        if(sc[j]>sc[j+1] || (sc[j]==sc[j+1] && (rnd()&1))){
          int t=sc[j];sc[j]=sc[j+1];sc[j+1]=t; t=cand[j];cand[j]=cand[j+1];cand[j+1]=t;
        }
      }
    }
  }
  for(int i=0;i<k;i++){
    int w=cand[i];
    addv(w);
    dfs(w);
    remv(w);
    if(nodes>=budget) return;
  }
}

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 10.0;
  B = argc>2? atoi(argv[2]) : 5000;
  mode = argc>3? atoi(argv[3]) : 1;
  Kmax = argc>4? atoi(argv[4]) : 40;
  if(argc>5) rngstate = (unsigned long long)atoll(argv[5])*2654435761ULL+12345;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z), k=0;
    nb[v][k++]=vid((x+1)%NX,y,z); nb[v][k++]=vid((x+NX-1)%NX,y,z);
    nb[v][k++]=vid(x,(y+1)%NY,z); nb[v][k++]=vid(x,(y+NY-1)%NY,z);
    nb[v][k++]=vid(x,y,(z+1)%NZ); nb[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
  bestlen=0; budget=B;
  clock_t t0=clock();
  long long iters=0, fails=0;
  int stale=0;
  /* initial: random greedy */
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
    int k;
    if(bestlen==0){ k=1; load(best,0); int s=(int)(rnd()%(unsigned)NV); addv(s); path[0]=s; }
    else {
      int kk = 1 + (int)(rnd()%(unsigned)Kmax);
      if(kk>bestlen) kk=bestlen;
      k = bestlen - kk;  /* prefix length */
      load(best,k);
    }
    if(plen==0){ int st=(int)(rnd()%(unsigned)NV); addv(st); }
    nodes=0;
    dfs(path[plen-1]);
    iters++;
    if(bestlen==k) {} 
  }
  fprintf(stderr,"best=%d iters=%lld time=%.2f\n",bestlen,iters,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
