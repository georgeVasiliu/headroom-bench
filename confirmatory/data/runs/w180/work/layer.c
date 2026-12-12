#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define DX 7
#define DY 8
#define N2 (DX*DY)
#define NZ 9
#define N3 (N2*NZ)

static int nb[N2][4];
static int allowed[N2];
static signed char inpath[N2], cnt[N2];
static int zc;
static int P[N2+2];
static int len;
static int bestLen, bestP[N2+2];
static long long nodesLeft;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }

static inline void addv(int v){
  if(cnt[v]==0) zc--;
  inpath[v]=1;
  for(int j=0;j<4;j++){int w=nb[v][j]; if(allowed[w]&&!inpath[w]&&cnt[w]==0) zc--; cnt[w]++;}
  P[len++]=v;
}
static inline void remv(void){
  int v=P[--len]; inpath[v]=0;
  for(int j=0;j<4;j++){int w=nb[v][j]; cnt[w]--; if(allowed[w]&&!inpath[w]&&cnt[w]==0) zc++;}
  if(cnt[v]==0) zc++;
}

static void dfs(void){
  if(len>bestLen){ bestLen=len; memcpy(bestP,P,len*sizeof(int)); }
  if(nodesLeft<=0) return;
  nodesLeft--;
  int cv[4]; int nc=0;
  int u=P[len-1];
  for(int i=0;i<4;i++){int v=nb[u][i]; if(allowed[v]&&!inpath[v]&&cnt[v]==1) cv[nc++]=v;}
  if(nc==0) return;
  if(len+nc+zc<=bestLen) return;
  int key[4],ord[4];
  for(int i=0;i<nc;i++){int v=cv[i],o=0; for(int j=0;j<4;j++){int w=nb[v][j]; if(allowed[w]&&!inpath[w]&&cnt[w]==0)o++;} key[i]=o*4+rnd(4); ord[i]=i;}
  for(int i=1;i<nc;i++){int t=ord[i],j=i-1; while(j>=0&&key[ord[j]]>key[t]){ord[j+1]=ord[j];j--;} ord[j+1]=t;}
  for(int i=0;i<nc;i++){ addv(cv[ord[i]]); dfs(); remv(); if(nodesLeft<=0) return; }
}

/* returns best length path from start avoiding forbidden[] (forbidden[start] must be 0) */
static int solve_plane(int start,int *out,int budget){
  memset(inpath,0,sizeof(inpath)); memset(cnt,0,sizeof(cnt));
  zc=0; for(int v=0;v<N2;v++) if(allowed[v]) zc++;
  len=0; bestLen=0;
  addv(start);
  nodesLeft=budget;
  dfs();
  memcpy(out,bestP,bestLen*sizeof(int));
  return bestLen;
}

int main(int argc,char**argv){
  double timelimit=argc>1?atof(argv[1]):10.0;
  int seed=argc>2?atoi(argv[2]):1;
  int budget=argc>3?atoi(argv[3]):20000;
  rs^=(unsigned long long)seed*2654435761ULL+777;
  for(int t=0;t<1000;t++) xr();
  for(int x=0;x<DX;x++)for(int y=0;y<DY;y++){
    int v=x*DY+y,k=0;
    nb[v][k++]=((x+1)%DX)*DY+y; nb[v][k++]=((x+DX-1)%DX)*DY+y;
    nb[v][k++]=x*DY+(y+1)%DY; nb[v][k++]=x*DY+(y+DY-1)%DY;
  }
  clock_t t0=clock();
  int bestTotal=0; int bestSeq[9][N2+2]; int bestSeqLen[9]; int bestConn[10];
  int trial=0;
  while(1){
    if((trial&7)==0){ if(((double)(clock()-t0))/CLOCKS_PER_SEC>timelimit) break; }
    trial++;
    int planes[9][N2+2]; int plen[9]; int conn[10];
    /* plane 0: no forbidden */
    for(int v=0;v<N2;v++) allowed[v]=1;
    int start=rnd(N2);
    conn[0]=start;
    for(int z=0;z<NZ;z++){
      if(z>0){
        for(int v=0;v<N2;v++) allowed[v]=1;
        for(int i=0;i<plen[z-1];i++) if(planes[z-1][i]!=conn[z]) allowed[planes[z-1][i]]=0;
      }
      int L=solve_plane(conn[z],planes[z],budget);
      plen[z]=L;
      conn[z+1]=planes[z][L-1];
    }
    int tot=0; for(int z=0;z<NZ;z++) tot+=plen[z];
    if(tot>bestTotal){
      bestTotal=tot;
      for(int z=0;z<NZ;z++){bestSeqLen[z]=plen[z]; memcpy(bestSeq[z],planes[z],plen[z]*sizeof(int)); bestConn[z]=conn[z];}
      bestConn[NZ]=conn[NZ];
      fprintf(stderr,"trial=%d total=%d lens:",trial,tot);
      for(int z=0;z<NZ;z++) fprintf(stderr," %d",plen[z]);
      fprintf(stderr,"\n");
      /* write 3D path */
      FILE*f=fopen("best.tmp","w");
      for(int z=0;z<NZ;z++) for(int i=0;i<bestSeqLen[z];i++){
        int v=bestSeq[z][i]; int x=v/DY,y=v%DY;
        fprintf(f,"%d %d %d\n",x,y,z);
      }
      fclose(f); rename("best.tmp","best.txt");
    }
  }
  fprintf(stderr,"DONE trials=%d best=%d t=%.2f\n",trial,bestTotal,((double)(clock()-t0))/CLOCKS_PER_SEC);
  printf("%d\n",bestTotal);
  return 0;
}
