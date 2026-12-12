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
static int cur[MAXN],curlen=0;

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
static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestlen;i++){int c[3];coord(best[i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}
  fclose(f);
}
static void setpath_from_best(void){memcpy(path,best,sizeof(int)*bestlen);plen=bestlen;
  for(int i=0;i<N;i++)pos[i]=-1; for(int i=0;i<plen;i++)pos[path[i]]=i;}
static void setpath_from_cur(void){memcpy(path,cur,sizeof(int)*curlen);plen=curlen;
  for(int i=0;i<N;i++)pos[i]=-1; for(int i=0;i<plen;i++)pos[path[i]]=i;}
static void reverse_path(void){for(int i=0,j=plen-1;i<j;i++,j--){int t=path[i];path[i]=path[j];path[j]=t;pos[path[i]]=i;pos[path[j]]=j;}}

/* candidates: free neighbours of endpoint v adjacent to no other path vertex */
static int cands[MAXN];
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
/* onward count after appending w */
static int onward(int w,int v){
  int nc=0;
  for(int i=0;i<deg[w];i++){
    int u=nbr[w][i];
    if(u==v)continue;
    if(pos[u]>=0)continue;
    int cnt=0;
    for(int j=0;j<deg[u];j++) if(pos[nbr[u][j]]>=0)cnt++;
    if(cnt==1)nc++;
  }
  return nc;
}
static void grow(double pmin){
  while(plen<N){
    int v=path[plen-1];
    int nc=getcands(v);
    if(nc==0)break;
    int pick;
    if(nc==1||rndf()>=pmin)pick=cands[rndi(nc)];
    else{
      int bo=1<<30,bc=0;static int buf[MAXN];
      for(int i=0;i<nc;i++){int o=onward(cands[i],v);
        if(o<bo){bo=o;bc=0;buf[bc++]=cands[i];}else if(o==bo)buf[bc++]=cands[i];}
      pick=buf[rndi(bc)];
    }
    pos[pick]=plen;path[plen++]=pick;
  }
}

int main(int argc,char**argv){
  D0=atoi(argv[1]);D1=atoi(argv[2]);D2=atoi(argv[3]);
  double tlim=atof(argv[4]); rs=strtoull(argv[5],0,10); if(!rs)rs=12345;
  const char*outfn=argv[6];
  build();
  clock_t t0=clock();
  long iters=0;
  curlen=0;
  while(1){
    if((iters&1023)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlim)break;
    }
    iters++;
    int mode;
    if(curlen==0)mode=0;
    else{ double r=rndf(); mode = (r<0.35)?0:((r<0.75)?1:2); }
    if(mode==0){ /* fresh */
      int s=rndi(N); path[0]=s; plen=1;
      for(int i=0;i<N;i++)pos[i]=-1; pos[s]=0;
    } else if(mode==1){
      if(bestlen<2){continue;}
      setpath_from_best();
      if(rndf()<0.5)reverse_path();
      int k=1+rndi(plen);
      for(int i=k;i<plen;i++)pos[path[i]]=-1;
      plen=k;
    } else {
      if(curlen<2){continue;}
      setpath_from_cur();
      if(rndf()<0.5)reverse_path();
      int k=1+rndi(plen);
      for(int i=k;i<plen;i++)pos[path[i]]=-1;
      plen=k;
    }
    grow(0.85);
    if(plen>bestlen){bestlen=plen;memcpy(best,path,sizeof(int)*plen);save(outfn);
      fprintf(stderr,"best %d (it %ld)\n",bestlen,iters);}
    if(plen>=curlen){curlen=plen;memcpy(cur,path,sizeof(int)*plen);}
    else if(rndf()<0.02){curlen=plen;memcpy(cur,path,sizeof(int)*plen);}
  }
  fprintf(stderr,"final best %d iters %ld\n",bestlen,iters);
  save(outfn);
  return 0;
}
