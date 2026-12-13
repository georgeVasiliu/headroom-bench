#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
static int nbr[N][6];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
static int used[N];
static int cnt[N];
static int path[N];
static int best=0,bestpath[N];
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
static long long nodes=0, nodelimit=0;
static int stopped=0;
static int q[N]; static int mark[N]; static int stamp=0; static int markstamp[N];

static void addv(int u){used[u]=1;for(int i=0;i<6;i++)cnt[nbr[u][i]]++;}
static void remv(int u){used[u]=0;for(int i=0;i<6;i++)cnt[nbr[u][i]]--;}

static int reach(int u){
  stamp++;
  int head=0,tail=0,tot=0;
  for(int i=0;i<6;i++){
    int w=nbr[u][i];
    if(!used[w]&&cnt[w]==1){markstamp[w]=stamp;q[tail++]=w;tot++;}
  }
  while(head<tail){
    int v=q[head++];
    for(int i=0;i<6;i++){
      int w=nbr[v][i];
      if(markstamp[w]!=stamp && !used[w] && cnt[w]==0){markstamp[w]=stamp;q[tail++]=w;tot++;}
    }
  }
  return tot;
}

static void dfs(int u,int depth){
  if(depth>best){best=depth;memcpy(bestpath,path,sizeof(int)*depth);
    printf("best %d (nodes %lld)\n",best,nodes);fflush(stdout);}
  if(++nodes>nodelimit){stopped=1;return;}
  int cand[6],f[6],nc=0;
  for(int i=0;i<6;i++){int w=nbr[u][i];if(!used[w]&&cnt[w]==1){cand[nc++]=w;}}
  if(nc==0)return;
  // bound
  int r=reach(u);
  if(depth+r<=best)return;
  // compute warnsdorff counts
  for(int i=0;i<nc;i++){
    int w=cand[i],c=0;
    for(int j=0;j<6;j++){int x=nbr[w][j];if(!used[x]&&cnt[x]==0)c++;}
    f[i]=c;
  }
  // sort ascending with random tiebreak
  for(int i=0;i<nc;i++){
    int bi=i;
    for(int j=i+1;j<nc;j++){ if(f[j]<f[bi]||(f[j]==f[bi]&&rnd(2))) bi=j; }
    int t=cand[i];cand[i]=cand[bi];cand[bi]=t; t=f[i];f[i]=f[bi];f[bi]=t;
  }
  for(int i=0;i<nc;i++){
    int w=cand[i];
    path[depth]=w;addv(w);
    dfs(w,depth+1);
    remv(w);
    if(stopped)return;
  }
}

int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    nbr[v][k++]=vid((x+1)%NX,y,z);nbr[v][k++]=vid((x+NX-1)%NX,y,z);
    nbr[v][k++]=vid(x,(y+1)%NY,z);nbr[v][k++]=vid(x,(y+NY-1)%NY,z);
    nbr[v][k++]=vid(x,y,(z+1)%NZ);nbr[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
  int restarts = argc>1?atoi(argv[1]):1000;
  nodelimit = argc>2?atoll(argv[2]):100000;
  if(argc>3) rngstate = (unsigned long long)atoll(argv[3])*2654435761ULL+12345;
  long long total=0;
  for(int r=0;r<restarts;r++){
    memset(used,0,sizeof used);memset(cnt,0,sizeof cnt);
    int s=rnd(N);
    path[0]=s;addv(s);stopped=0;
    dfs(s,1);
    total+=nodes;nodes=0;
  }
  printf("FINAL %d total nodes %lld\n",best,total);
  FILE*f=fopen("/work/best_dfs.txt","w");
  for(int i=0;i<best;i++){int v=bestpath[i];int z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
  return 0;
}
