#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

int adj[NV][6];
int deg[NV];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

void build(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z), d=0;
    adj[v][d++]=vid((x+1)%NX,y,z);
    adj[v][d++]=vid((x+NX-1)%NX,y,z);
    adj[v][d++]=vid(x,(y+1)%NY,z);
    adj[v][d++]=vid(x,(y+NY-1)%NY,z);
    adj[v][d++]=vid(x,y,(z+1)%NZ);
    adj[v][d++]=vid(x,y,(z+NZ-1)%NZ);
    deg[v]=d;
  }
}

unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}

int visited[NV];
int path[NV];
int best[NV]; int bestlen=0;

int main(int argc,char**argv){
  build();
  long iters = argc>1?atol(argv[1]):1000000;
  unsigned long long seed = argc>2?strtoull(argv[2],0,10):12345;
  rs = seed*2654435761ULL+1234567ULL;
  if(rs==0)rs=1;
  int mode = argc>3?atoi(argv[3]):0;
  for(long it=0; it<iters; it++){
    memset(visited,0,sizeof(visited));
    int start = (int)(rnd()%NV);
    int len=0; path[len++]=start; visited[start]=1;
    int cur=start;
    while(1){
      int cand[6], nc=0;
      for(int k=0;k<6;k++){
        int w=adj[cur][k];
        if(visited[w])continue;
        int cnt=0;
        for(int j=0;j<6;j++) if(visited[adj[w][j]]) cnt++;
        if(cnt==1) cand[nc++]=w;
      }
      if(nc==0)break;
      int pick;
      if(mode==0) pick=cand[rnd()%nc];
      else {
        // Warnsdorff-ish: choose candidate minimizing its own free-neighbor count
        int bestc=-1,bestscore=1000,nb=0;
        int scores[6];
        for(int i=0;i<nc;i++){
          int w=cand[i], cnt=0;
          for(int j=0;j<6;j++){int u=adj[w][j]; if(!visited[u]){ /* free */ 
              int cc=0; for(int q=0;q<6;q++) if(visited[adj[u][q]]) cc++;
              if(cc==0) cnt++; else if(cc==1) cnt++; // approx
          }}
          scores[i]=cnt;
          if(cnt<bestscore){bestscore=cnt;nb=0;}
          if(cnt==bestscore){ }
        }
        // random among min
        int cntmin=0; for(int i=0;i<nc;i++) if(scores[i]==bestscore) cntmin++;
        int r=rnd()%cntmin; for(int i=0;i<nc;i++){ if(scores[i]==bestscore){ if(r==0){pick=cand[i];break;} r--; } }
      }
      path[len++]=pick; visited[pick]=1; cur=pick;
    }
    if(len>bestlen){
      bestlen=len; memcpy(best,path,sizeof(int)*len);
      fprintf(stderr,"iter %ld len %d\n",it,bestlen);
      FILE*f=fopen("best.txt","w");
      for(int i=0;i<len;i++){int v=best[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);}
      fclose(f);
    }
  }
  printf("%d\n",bestlen);
  return 0;
}
