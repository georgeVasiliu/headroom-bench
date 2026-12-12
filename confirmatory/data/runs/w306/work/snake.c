#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
#define MAXL 600

int nbr[N][6];
int path[MAXL], plen;
int inpath[N], adjc[N];
int best[MAXL], bestlen;   /* global best over restarts */
int rbest[MAXL], rbestlen; /* best in current restart */
long long nodes, nodelimit;
int free1;
int mode;
int prevv; /* previous vertex for straight detection */

static unsigned long long rngstate;
static inline unsigned long long rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }

static inline int idx(int x,int y,int z){return (x*8+y)*9+z;}

void build(){
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=idx(x,y,z),k=0;
    nbr[v][k++]=idx((x+1)%7,y,z);
    nbr[v][k++]=idx((x+6)%7,y,z);
    nbr[v][k++]=idx(x,(y+1)%8,z);
    nbr[v][k++]=idx(x,(y+7)%8,z);
    nbr[v][k++]=idx(x,y,(z+1)%9);
    nbr[v][k++]=idx(x,y,(z+8)%9);
  }
}

static inline void addv(int u){
  inpath[u]=1;
  if(adjc[u]<=1) free1--;
  for(int i=0;i<6;i++){int w=nbr[u][i]; if(!inpath[w]){ if(adjc[w]==1) free1--; adjc[w]++; }}
}
static inline void remv(int u){
  inpath[u]=0;
  if(adjc[u]<=1) free1++;
  for(int i=0;i<6;i++){int w=nbr[u][i]; if(!inpath[w]){ adjc[w]--; if(adjc[w]==1) free1++; }}
}

/* compute onward free-degree of v (neighbors with adjc==0 not in path) */
static inline int onward(int v){
  int c=0;
  for(int i=0;i<6;i++){int w=nbr[v][i]; if(!inpath[w]&&adjc[w]==0)c++;}
  return c;
}
/* straight: v continues direction from prevv->last */
static inline int isstraight(int last,int prev,int v){
  /* same axis: last and v differ in one coord; check v = 2*last - prev mod dim */
  int a[3],b[3],c[3];
  a[0]=prev/72;a[1]=(prev/9)%8;a[2]=prev%9;
  b[0]=last/72;b[1]=(last/9)%8;b[2]=last%9;
  c[0]=v/72;c[1]=(v/9)%8;c[2]=v%9;
  int dims[3]={7,8,9};
  for(int k=0;k<3;k++){
    int e=(b[k]-a[k]+dims[k])%dims[k];
    int f=(c[k]-b[k]+dims[k])%dims[k];
    int other=0;
    for(int j=0;j<3;j++) if(j!=k && ((b[j]-a[j]+dims[j])%dims[j])!=0) other=1;
    if(other) continue;
    if(e==f) return 1;
  }
  return 0;
}

char*outfile;
void savebest(void){
  FILE*f=fopen(outfile,"w");
  fprintf(f,"%d\n",bestlen);
  for(int i=0;i<bestlen;i++){int v=best[i];int z=v%9;int y=(v/9)%8;int x=v/72;fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}
void dfs(int depth){
  if(plen>rbestlen){ rbestlen=plen; memcpy(rbest,path,sizeof(int)*plen);
     if(plen>bestlen){ bestlen=plen; memcpy(best,path,sizeof(int)*plen);
       fprintf(stderr,"best %d (nodes %lld)\n",bestlen,nodes); savebest();
     }
  }
  if(++nodes>nodelimit) return;
  if(plen+free1<=bestlen) return;
  int last=path[plen-1];
  int prev = plen>=2? path[plen-2] : -1;
  int cand[6]; int nc=0;
  for(int i=0;i<6;i++){int w=nbr[last][i]; if(!inpath[w] && adjc[w]==1) cand[nc++]=w;}
  if(nc==0) return;
  /* order candidates */
  if(mode==0){
    for(int i=nc-1;i>0;i--){int j=rnd()%(i+1); int t=cand[i];cand[i]=cand[j];cand[j]=t;}
  } else if(mode==1){
    /* straight first, else random */
    int s[6];
    for(int i=0;i<nc;i++) s[i]= (prev>=0 && isstraight(last,prev,cand[i]))?0:1;
    /* shuffle first then stable sort by s */
    for(int i=nc-1;i>0;i--){int j=rnd()%(i+1); int t=cand[i];cand[i]=cand[j];cand[j]=t; int u=s[i];s[i]=s[j];s[j]=u;}
    for(int i=1;i<nc;i++){int k=i; while(k>0&&s[k-1]>s[k]){int t=cand[k];cand[k]=cand[k-1];cand[k-1]=t; int u=s[k];s[k]=s[k-1];s[k-1]=u;k--;}}
  } else {
    /* warnsdorff: ascending onward count */
    int s[6];
    for(int i=0;i<nc;i++) s[i]=onward(cand[i]);
    for(int i=nc-1;i>0;i--){int j=rnd()%(i+1); int t=cand[i];cand[i]=cand[j];cand[j]=t; int u=s[i];s[i]=s[j];s[j]=u;}
    for(int i=1;i<nc;i++){int k=i; while(k>0&&s[k-1]>s[k]){int t=cand[k];cand[k]=cand[k-1];cand[k-1]=t; int u=s[k];s[k]=s[k-1];s[k-1]=u;k--;}}
  }
  for(int i=0;i<nc;i++){
    int v=cand[i];
    path[plen++]=v; addv(v);
    dfs(depth+1);
    plen--; remv(v);
    if(nodes>nodelimit) return;
  }
}

int main(int argc,char**argv){
  build();
  double tl = argc>1? atof(argv[1]) : 10.0;
  rngstate = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
  mode = argc>3? atoi(argv[3]) : 0;
  int start = argc>4? atoi(argv[4]) : 0;
  outfile = argc>6? argv[6] : "best_path.txt";
  long long restart_budget = argc>5? atoll(argv[5]) : 200000000LL;
  clock_t t0=clock();
  bestlen=0; nodes=0;
  int restarts=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
    memset(inpath,0,sizeof(inpath)); memset(adjc,0,sizeof(adjc)); free1=N;
    plen=0; rbestlen=0;
    path[plen++]=start; addv(start);
    nodelimit = nodes + restart_budget;
    dfs(0);
    restarts++;
  }
  fprintf(stderr,"TOTALNODES %lld restarts %d\n",nodes,restarts);
  printf("%d\n",bestlen);
  for(int i=0;i<bestlen;i++){
    int v=best[i]; int z=v%9; int y=(v/9)%8; int x=v/72;
    printf("%d %d %d\n",x,y,z);
  }
  return 0;
}
