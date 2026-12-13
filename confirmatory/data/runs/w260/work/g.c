#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
static int nx=7,ny=8,nz=9;
static int id[7][8][9];
static int adj[N][6];
static void build(void){
  int c=0;
  for(int x=0;x<nx;x++)for(int y=0;y<ny;y++)for(int z=0;z<nz;z++) id[x][y][z]=c++;
  for(int x=0;x<nx;x++)for(int y=0;y<ny;y++)for(int z=0;z<nz;z++){
    int v=id[x][y][z],k=0;
    adj[v][k++]=id[(x+1)%nx][y][z];
    adj[v][k++]=id[(x+nx-1)%nx][y][z];
    adj[v][k++]=id[x][(y+1)%ny][z];
    adj[v][k++]=id[x][(y+ny-1)%ny][z];
    adj[v][k++]=id[x][y][(z+1)%nz];
    adj[v][k++]=id[x][y][(z+nz-1)%nz];
  }
}
static int c[N], used[N], path[N], bestpath[N], bestlen=0;
static unsigned long long rngs=88172645463325252ULL;
static unsigned long long rnd(void){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static void save(const char*fn,int *p,int len){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<len;i++){int v=p[i];int z=v%nz;int t=v/nz;int y=t%ny;int x=t/ny;fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}
static int greedy(int start,int*warn){
  memset(c,0,sizeof(c)); memset(used,0,sizeof(used));
  int len=0; path[len++]=start; used[start]=1;
  for(int k=0;k<6;k++) c[adj[start][k]]++;
  while(len<N){
    int last=path[len-1];
    int bestv=-1,bestsc=1<<30,cnt=0, cand[6];
    for(int k=0;k<6;k++){
      int u=adj[last][k];
      if(used[u]||c[u]!=1) continue;
      int on=0;
      if(warn){
        for(int j=0;j<6;j++){int w=adj[u][j]; if(!used[w]&&c[w]==0) on++;}
        if(on<bestsc){bestsc=on;cnt=0;cand[cnt++]=u;}
        else if(on==bestsc) cand[cnt++]=u;
      } else { cand[cnt++]=u; }
    }
    if(cnt==0) break;
    int u = warn? cand[rnd()%cnt] : cand[rnd()%cnt];
    path[len++]=u; used[u]=1;
    for(int k=0;k<6;k++) c[adj[u][k]]++;
  }
  return len;
}
int main(int argc,char**argv){
  build();
  double secs = argc>1?atof(argv[1]):10.0;
  int warn = argc>2?atoi(argv[2]):1;
  rngs ^= (unsigned long long)time(NULL)*2654435761ULL;
  clock_t t0=clock();
  long long tries=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < secs){
    int s=(int)(rnd()%N);
    int len=greedy(s,warn);
    tries++;
    if(len>bestlen){bestlen=len;memcpy(bestpath,path,sizeof(int)*len);save("/work/best.txt",bestpath,bestlen);
      printf("best %d after %lld tries\n",bestlen,tries); fflush(stdout);}
  }
  printf("final %d tries %lld\n",bestlen,tries);
  return 0;
}
