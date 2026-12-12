#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int D0,D1,D2,N;
#define MAXN 2000
static int nbr[MAXN][6];
static int deg[MAXN];
static inline int vid(int x,int y,int z){return (x*D1+y)*D2+z;}
static void coord(int v,int*c){int z=v%D2;int t=v/D2;int y=t%D1;int x=t/D1;c[0]=x;c[1]=y;c[2]=z;}

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd64()%(unsigned long long)n);}
static inline double rndf(){return (rnd64()>>11)*(1.0/9007199254740992.0);}

static int path[MAXN],plen,pos[MAXN];
static int best[MAXN],bestlen=0;
static int lbest[MAXN],lbestlen;
static int nodebudget;
static const char*outfn;

static void build(void){
  N=D0*D1*D2;
  for(int v=0;v<N;v++){
    int c[3];coord(v,c);int k=0;
    for(int a=0;a<3;a++){ if(D2==1&&a==2)break; int d=(a==0)?D0:((a==1)?D1:D2);
      int c2[3]={c[0],c[1],c[2]};
      c2[a]=(c[a]+1)%d; nbr[v][k++]=vid(c2[0],c2[1],c2[2]);
      c2[a]=(c[a]-1+d)%d; nbr[v][k++]=vid(c2[0],c2[1],c2[2]);
    }
    deg[v]=k;
  }
}
static void save(void){
  FILE*f=fopen(outfn,"w");
  for(int i=0;i<bestlen;i++){int c[3];coord(best[i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}
  fclose(f);
}
static int cands[MAXN],onw[MAXN];
static int getcands(int v){
  int nc=0;
  for(int i=0;i<deg[v];i++){
    int w=nbr[v][i];
    if(pos[w]>=0)continue;
    int cnt=0;
    for(int j=0;j<deg[w];j++) if(pos[nbr[w][j]]>=0)cnt++;
    if(cnt==1)cands[nc++]=w;
  }
  return nc;
}
static int onward(int w,int v){
  int nc=0;
  for(int i=0;i<deg[w];i++){
    int u=nbr[w][i];
    if(u==v||pos[u]>=0)continue;
    int cnt=0;
    for(int j=0;j<deg[u];j++) if(pos[nbr[u][j]]>=0)cnt++;
    if(cnt==1)nc++;
  }
  return nc;
}
static void dfs(void){
  if(plen>lbestlen){lbestlen=plen;memcpy(lbest,path,sizeof(int)*plen);
    if(plen>bestlen){bestlen=plen;memcpy(best,path,sizeof(int)*plen);save();}}
  if(nodebudget<=0)return;
  nodebudget--;
  int v=path[plen-1];
  int nc=getcands(v);
  if(nc==0)return;
  int mc[6],mo[6];
  for(int i=0;i<nc;i++){mc[i]=cands[i];mo[i]=onward(cands[i],v)*4+rndi(4);}
  for(int i=1;i<nc;i++){int c=mc[i],o=mo[i],j=i-1;
    while(j>=0&&mo[j]>o){mc[j+1]=mc[j];mo[j+1]=mo[j];j--;}
    mc[j+1]=c;mo[j+1]=o;}
  for(int i=0;i<nc;i++){
    int w=mc[i];
    pos[w]=plen;path[plen++]=w;
    dfs();
    plen--;pos[w]=-1;
    if(nodebudget<=0)return;
  }
}
static void reverse_path(void){for(int i=0,j=plen-1;i<j;i++,j--){int t=path[i];path[i]=path[j];path[j]=t;pos[path[i]]=i;pos[path[j]]=j;}}

int main(int argc,char**argv){
  D0=atoi(argv[1]);D1=atoi(argv[2]);D2=atoi(argv[3]);
  double tlim=atof(argv[4]); rs=strtoull(argv[5],0,10); if(!rs)rs=12345;
  outfn=argv[6];
  int B=atoi(argv[7]); double meanr=atof(argv[8]);
  build();
  clock_t t0=clock();
  long iters=0;
  for(int i=0;i<N;i++)pos[i]=-1;
  while(1){
    if((iters&63)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlim)break;
    }
    iters++;
    lbestlen=0;
    double r=rndf();
    int mode = (bestlen<3)?0:((r<0.15)?0:1);
    if(mode==0){
      int s=rndi(N);path[0]=s;plen=1;for(int i=0;i<N;i++)pos[i]=-1;pos[s]=0;
    } else {
      memcpy(path,best,sizeof(int)*bestlen);plen=bestlen;
      for(int i=0;i<N;i++)pos[i]=-1;for(int i=0;i<plen;i++)pos[path[i]]=i;
      if(rndf()<0.5)reverse_path();
      if(rndf()<0.35){
        /* pivot move: last vertex adjacent to path[i], i<=plen-3 */
        int v=path[plen-1];int found[6],nf=0;
        for(int i=0;i<deg[v];i++){int j=pos[nbr[v][i]];if(j>=1&&j<=plen-3)found[nf++]=j;}
        if(nf>0){
          int j=found[rndi(nf)];
          /* new path: v1..v_j, v_m, v_{m-1},...,v_{j+2} ; length plen-1 */
          static int tmp[MAXN];int t=0;
          for(int i=0;i<=j;i++)tmp[t++]=path[i];
          for(int i=plen-1;i>=j+2;i--)tmp[t++]=path[i];
          for(int i=0;i<N;i++)pos[i]=-1;
          for(int i=0;i<t;i++){path[i]=tmp[i];pos[tmp[i]]=i;}
          plen=t;
        }
      }
      /* remove suffix of geometric mean meanr (at least 1) */
      int r2=1; while(rndf()<1.0-1.0/meanr && r2<plen-1)r2++;
      int k=plen-r2; if(k<1)k=1;
      for(int i=k;i<plen;i++)pos[path[i]]=-1;
      plen=k;
    }
    nodebudget=B;
    dfs();
  }
  fprintf(stderr,"final best %d iters %ld\n",bestlen,iters);
  save();
  return 0;
}
