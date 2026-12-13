#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* generic torus grid, dims given on command line (up to 3) */
static int D[3], ND;
static int n;
static int *adjm; /* n x 6 */
#define ADJ(v,i) adjm[(v)*6+(i)]
static int *inpath,*bc,*path,*best;
static int w[6];
static int plen,blen,avail;
static long long nodes,nodecap;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }

static int idx(int*c){ int i,r=0; for(i=0;i<ND;i++) r=r*D[i]+c[i]; return r; }
static void build(void){
  int v,i,k;
  n=1; for(i=0;i<ND;i++) n*=D[i];
  adjm=malloc(sizeof(int)*n*6);
  for(i=0;i<n*6;i++) adjm[i]=-1;
  for(v=0;v<n;v++){
    int c[3],t=v,dd[3];
    for(i=ND-1;i>=0;i--){ c[i]=t%D[i]; t/=D[i]; }
    int cnt=0;
    for(i=0;i<ND;i++){ for(dd[i]=-1;dd[i]<=1;dd[i]+=2){
        int w[3],j; for(j=0;j<ND;j++) w[j]=c[j];
        w[i]=(w[i]+dd[i]+D[i])%D[i];
        ADJ(v,cnt++)=idx(w);
    }}
  }
  inpath=calloc(n,sizeof(int)); bc=calloc(n,sizeof(int));
  path=malloc(sizeof(int)*n); best=malloc(sizeof(int)*n);
}
static inline void addv(int v){ int i; inpath[v]=1; if(bc[v]==0) avail--;
  for(i=0;i<6;i++){ int u=ADJ(v,i); if(u<0) continue; if(bc[u]==0) avail--; bc[u]++; } }
static inline void remv(int v){ int i; for(i=0;i<6;i++){ int u=ADJ(v,i); if(u<0)continue; bc[u]--; if(bc[u]==0) avail++; }
  inpath[v]=0; if(bc[v]==0) avail++; }
static void reset(void){ memset(inpath,0,sizeof(int)*n); memset(bc,0,sizeof(int)*n); plen=0; avail=n; }
static void dfs(void){
  int i,cand[6],nc=0,candk[6];
  nodes++;
  if(plen>blen){ blen=plen; memcpy(best,path,sizeof(int)*plen); }
  if(plen+avail<=blen) return;
  if(nodes>nodecap) return;
  { int v=path[plen-1];
    for(i=0;i<6;i++){ int u=ADJ(v,i); if(u>=0&&!inpath[u]&&bc[u]==1){ candk[nc]=i; cand[nc++]=u; } } }
  { int ci[6],k; for(i=0;i<nc;i++) ci[i]=candk[i];
    for(i=nc-1;i>0;i--){ int j=rnd()%(unsigned)(i+1); int t=ci[i];ci[i]=ci[j];ci[j]=t; }
    /* insertion sort by weight desc */
    for(i=1;i<nc;i++){ int t=ci[i],u=cand[i]; int j=i-1;
      while(j>=0&&w[ci[j]]<w[t]){ ci[j+1]=ci[j]; cand[j+1]=cand[j]; j--; }
      ci[j+1]=t; cand[j+1]=u; } }
  for(i=0;i<nc;i++){ int u=cand[i]; addv(u); path[plen++]=u; dfs(); plen--; remv(u); if(nodes>nodecap) return; }
}
int main(int argc,char**argv){
  double tl=atof(argv[1]); int seed=atoi(argv[2]); nodecap=atoll(argv[3]);
  ND=0; { int i; for(i=4;i<argc;i++) D[ND++]=atoi(argv[i]); }
  rs^=(unsigned long long)seed*2654435761u;
  build();
  clock_t t0=clock(); blen=0;
  long long restarts=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    reset(); restarts++; nodes=0;
    { int a,b; for(a=0;a<6;a++) w[a]=a; for(a=5;a>0;a--){ b=rnd()%(unsigned)(a+1); int t=w[a];w[a]=w[b];w[b]=t; } }
    int s=rnd()%n; addv(s); path[plen++]=s; dfs();
  }
  printf("dims"); {int i; for(i=0;i<ND;i++) printf(" %d",D[i]);}
  printf("  n=%d best=%d restarts=%lld\n",n,blen,restarts);
  if(ND==2){
    char g[64][64]; int i,j;
    for(i=0;i<D[0];i++)for(j=0;j<D[1];j++) g[i][j]='.';
    for(i=0;i<blen;i++){ int v=best[i]; g[v/D[1]][v%D[1]]='#'; }
    /* mark start/end */
    { int v=best[0]; g[v/D[1]][v%D[1]]='S'; v=best[blen-1]; g[v/D[1]][v%D[1]]='E'; }
    for(j=0;j<D[1];j++){ for(i=0;i<D[0];i++) putchar(g[i][j]); putchar('\n'); }
    printf("order:\n");
    for(i=0;i<blen;i++){ int v=best[i]; printf("(%d,%d) ",v/D[1],v%D[1]); }
    printf("\n");
  }
  return 0;
}
