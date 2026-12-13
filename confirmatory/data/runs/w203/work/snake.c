#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
static int nx=7,ny=8,nz=9;
static int nbr[N][6];
static int occ[N];
static int path[N];
static int plen;
static int best;
static int bestpath[N];
static double tlimit;

static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static int id(int x,int y,int z){ return (x*ny+y)*nz+z; }

void build(void){
  for(int x=0;x<nx;x++)for(int y=0;y<ny;y++)for(int z=0;z<nz;z++){
    int v=id(x,y,z); int k=0;
    nbr[v][k++]=id((x+1)%nx,y,z);
    nbr[v][k++]=id((x+nx-1)%nx,y,z);
    nbr[v][k++]=id(x,(y+1)%ny,z);
    nbr[v][k++]=id(x,(y+ny-1)%ny,z);
    nbr[v][k++]=id(x,y,(z+1)%nz);
    nbr[v][k++]=id(x,y,(z+nz-1)%nz);
  }
}

static inline int usable(int v,int e){
  if(occ[v]) return 0;
  for(int k=0;k<6;k++){ int w=nbr[v][k]; if(occ[w]&&w!=e) return 0; }
  return 1;
}

/* mobility of candidate v (v about to be added) */
static inline int mobility(int v){
  int f=0;
  for(int k=0;k<6;k++){
    int u=nbr[v][k];
    if(occ[u]) continue;
    int ok=1;
    for(int j=0;j<6;j++){ int w=nbr[u][j]; if(occ[w]&&w!=v){ok=0;break;} }
    f+=ok;
  }
  return f;
}

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }

void save(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<best;i++){
    int v=bestpath[i]; int z=v%nz; int y=(v/nz)%ny; int x=v/(nz*ny);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

int main(int argc,char**argv){
  tlimit = argc>1?atof(argv[1]):5.0;
  rs = argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
  build();
  best=0;
  long long runs=0;
  while(now()<tlimit){
    runs++;
    memset(occ,0,sizeof(occ));
    int s=rndint(N);
    plen=1; path[0]=s; occ[s]=1;
    for(;;){
      int e[2]; e[0]=path[plen-1]; e[1]=path[0];
      int cand[16], cs[16], nc=0;
      for(int t=0;t<2;t++){
        int ee=e[t];
        if(t==1&&plen==1) continue;
        for(int k=0;k<6;k++){
          int v=nbr[ee][k];
          if(usable(v,ee)){ cand[nc]=v; cs[nc]=mobility(v); nc++; }
        }
      }
      if(nc==0) break;
      int mx=-1; for(int i=0;i<nc;i++) if(cs[i]>mx) mx=cs[i];
      /* collect those with max score, and sometimes pick random */
      int pick=-1;
      if(rndint(100)<20){ pick=rndint(nc); }
      else{
        int cnt=0;
        for(int i=0;i<nc;i++) if(cs[i]==mx){ if(rndint(++cnt)==0) pick=i; }
      }
      int v=cand[pick];
      int t=(v==path[0])?0:0; /* not needed */
      /* determine which end it attaches to */
      int attach=-1;
      for(int k=0;k<6;k++) if(nbr[v][k]==e[0]) attach=0;
      if(attach!=0){ for(int k=0;k<6;k++) if(nbr[v][k]==e[1]) attach=1; }
      if(attach==0){ path[plen++]=v; }
      else{ /* prepend: shift */
        memmove(path+1,path,sizeof(int)*plen); path[0]=v; plen++;
      }
      occ[v]=1;
    }
    if(plen>best){ best=plen; memcpy(bestpath,path,sizeof(int)*plen); save();
      fprintf(stderr,"%lld runs best=%d t=%.1f\n",runs,best,now()); }
  }
  fprintf(stderr,"done runs=%lld best=%d\n",runs,best);
  return 0;
}
