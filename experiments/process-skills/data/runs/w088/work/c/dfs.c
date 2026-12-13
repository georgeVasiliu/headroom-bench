#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

static int nbr[NV][6];
static unsigned char inpath[NV];
static int cnt[NV];
static int stk[NV+2];
static int bestlen=0;
static int best[NV+2];
static long long nodes=0, budget=0;
static int mode=0;

static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
static inline void coords(int v,int*c){int z=v%NZ;int t=v/NZ;int y=t%NY;int x=t/NY;c[0]=x;c[1]=y;c[2]=z;}

static void savebest(int depth){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<depth;i++){int c[3];coords(stk[i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}
  fclose(f);
}

static int dfs(int depth){
  nodes++;
  if(depth>bestlen){bestlen=depth;memcpy(best,stk,sizeof(int)*depth);savebest(depth);}
  if(nodes>budget) return 1;
  int v=stk[depth-1];
  int c[6],key[6],nc=0;
  for(int k=0;k<6;k++){int u=nbr[v][k]; if(!inpath[u]&&cnt[u]==1){c[nc++]=u;}}
  /* compute keys: onward option count */
  for(int i=0;i<nc;i++){
    int u=c[i],o=0;
    for(int k=0;k<6;k++){int w=nbr[u][k]; if(!inpath[w]&&cnt[w]==0)o++;}
    key[i]=o;
  }
  /* insertion sort by key asc (Warnsdorff) with random tie-break */
  for(int i=1;i<nc;i++){
    int cu=c[i],ku=key[i],j=i-1;
    while(j>=0&&key[j]>ku){c[j+1]=c[j];key[j+1]=key[j];j--;}
    c[j+1]=cu;key[j+1]=ku;
  }
  for(int i=0;i<nc;i++){
    int u=c[i];
    inpath[u]=1; for(int k=0;k<6;k++) cnt[nbr[u][k]]++;
    stk[depth]=u;
    if(dfs(depth+1)) return 1;
    inpath[u]=0; for(int k=0;k<6;k++) cnt[nbr[u][k]]--;
    if(nodes>budget) return 1;
  }
  return 0;
}

int main(int argc,char**argv){
  budget=atoll(argv[1]);
  unsigned seed=argc>2?(unsigned)atoi(argv[2]):12345;
  srand(seed);
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    nbr[v][k++]=vid((x+1)%NX,y,z); nbr[v][k++]=vid((x+NX-1)%NX,y,z);
    nbr[v][k++]=vid(x,(y+1)%NY,z); nbr[v][k++]=vid(x,(y+NY-1)%NY,z);
    nbr[v][k++]=vid(x,y,(z+1)%NZ); nbr[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
  memset(inpath,0,sizeof(inpath)); memset(cnt,0,sizeof(cnt));
  int s=vid(0,0,0);
  inpath[s]=1; for(int k=0;k<6;k++)cnt[nbr[s][k]]++;
  stk[0]=s;
  clock_t t0=clock();
  dfs(1);
  fprintf(stderr,"nodes=%lld best=%d time=%.2f\n",nodes,bestlen,(double)(clock()-t0)/CLOCKS_PER_SEC);
  printf("%d\n",bestlen);
  return 0;
}
