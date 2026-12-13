#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
static int adj[N][6];
static int inpath[N], bc[N], path[N], best[N], pos[N];
static int plen, blen, avail;
static long long nodes, nodecap;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }
static int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
static void build(void){int x,y,z;for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){int v=vid(x,y,z),c=0;
 adj[v][c++]=vid((x+1)%NX,y,z);adj[v][c++]=vid((x+NX-1)%NX,y,z);
 adj[v][c++]=vid(x,(y+1)%NY,z);adj[v][c++]=vid(x,(y+NY-1)%NY,z);
 adj[v][c++]=vid(x,y,(z+1)%NZ);adj[v][c++]=vid(x,y,(z+NZ-1)%NZ);}}
static inline void addv(int v){int i;inpath[v]=1;if(bc[v]==0)avail--;for(i=0;i<6;i++){int u=adj[v][i];if(bc[u]==0)avail--;bc[u]++;}}
static inline void remv(int v){int i;for(i=0;i<6;i++){int u=adj[v][i];bc[u]--;if(bc[u]==0)avail++;}inpath[v]=0;if(bc[v]==0)avail++;}
static void reset(void){memset(inpath,0,sizeof(int)*N);memset(bc,0,sizeof(int)*N);plen=0;avail=N;}
static void savebest(void){FILE*f=fopen("/work/best.txt","w");int i;
 for(i=0;i<blen;i++){int v=best[i],z=v%NZ,t=v/NZ,y=t%NY,x=t/NY;fprintf(f,"%d %d %d\n",x,y,z);}fclose(f);}
static void dfs(void){
  int i,cand[6],nc=0;
  nodes++;
  if(plen>blen){blen=plen;memcpy(best,path,sizeof(int)*plen);}
  if(plen+avail<=blen)return;
  if(nodes>nodecap)return;
  {int v=path[plen-1];
   for(i=0;i<6;i++){int u=adj[v][i];if(!inpath[u]&&bc[u]==1)cand[nc++]=u;}}
  for(i=nc-1;i>0;i--){int j=rnd()%(unsigned)(i+1);int t=cand[i];cand[i]=cand[j];cand[j]=t;}
  for(i=0;i<nc;i++){int u=cand[i];addv(u);path[plen++]=u;dfs();plen--;remv(u);if(nodes>nodecap)return;}
}
static int polish(void){
  int changed=0,u,i,k;
  for(i=0;i<plen;i++) pos[path[i]]=i;
  for(u=0;u<N;u++){
    if(inpath[u]||bc[u]!=2) continue;
    int a=-1,b=-1;
    for(k=0;k<6;k++){int w=adj[u][k]; if(inpath[w]){ if(a<0)a=pos[w]; else b=pos[w]; } }
    if(a>=0&&b>=0&&abs(a-b)==1){
      int ins=a<b?a:b;
      memmove(&path[ins+2],&path[ins+1],sizeof(int)*(plen-ins-1));
      path[ins+1]=u; plen++;
      addv(u);
      for(i=ins+1;i<plen;i++) pos[path[i]]=i;
      changed=1;
    }
  }
  return changed;
}
static void load(const char*fn){FILE*f=fopen(fn,"r");int x,y,z;if(!f)return;
 while(fscanf(f,"%d %d %d",&x,&y,&z)==3){path[plen]=vid(x,y,z);addv(path[plen]);plen++;}
 fclose(f);}
static void restore(void){ /* set state to best */
  int i;
  if(plen>blen){ while(plen>blen){plen--;remv(path[plen]);} }
  while(plen<blen){path[plen]=best[plen];addv(path[plen]);plen++;}
  for(i=0;i<plen;i++) if(path[i]!=best[i]){ /* mismatch: full rebuild */
    reset(); for(i=0;i<blen;i++){path[plen]=best[i];addv(path[plen]);plen++;} break; }
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):10.0; nodecap=argc>2?atoll(argv[2]):5000; int seed=argc>3?atoi(argv[3]):1;
  int W=argc>4?atoi(argv[4]):100;
  rs^=(unsigned long long)seed*2654435761u;
  build(); reset();
  load("/work/init.txt");
  if(plen==0){int s=rnd()%N;addv(s);path[plen++]=s;}
  polish();
  blen=plen; memcpy(best,path,sizeof(int)*plen);
  clock_t t0=clock(); long long iters=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    iters++;
    int lo=blen-W; if(lo<1)lo=1;
    int k=lo+(int)(rnd()%(unsigned)(blen-lo+1));
    while(plen>k){plen--;remv(path[plen]);}
    nodes=0; dfs();
    restore();
    if(polish()){ blen=plen; memcpy(best,path,sizeof(int)*plen); }
    if((iters%2000)==0){ /* diversify: restart from scratch occasionally */
      if((rnd()%3)==0){ reset(); int s=rnd()%N; addv(s); path[plen++]=s; nodes=0; dfs(); if(plen>blen){blen=plen;memcpy(best,path,sizeof(int)*plen);} restore(); }
    }
  }
  printf("best=%d iters=%lld\n",blen,iters);
  savebest();
  return 0;
}
