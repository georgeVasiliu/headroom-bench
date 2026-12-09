#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define PC 7
static int piece[PC][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int orient[8][PC][2]; static int norient;
static void norm7(int cs[PC][2]){int mx=100,my=100,i;for(i=0;i<PC;i++){if(cs[i][0]<mx)mx=cs[i][0];if(cs[i][1]<my)my=cs[i][1];}for(i=0;i<PC;i++){cs[i][0]-=mx;cs[i][1]-=my;}}
static int cmpc(const void*a,const void*b){const int*x=a,*y=b;if(x[0]!=y[0])return x[0]-y[0];return x[1]-y[1];}
static int same(int a[PC][2],int b[PC][2]){int i;for(i=0;i<PC;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void build_orients(void){int cur[PC][2],i,k,r,m;norient=0;for(i=0;i<PC;i++){cur[i][0]=piece[i][0];cur[i][1]=piece[i][1];}
 for(r=0;r<4;r++){for(m=0;m<2;m++){int t[PC][2];for(i=0;i<PC;i++){t[i][0]=m?-cur[i][0]:cur[i][0];t[i][1]=cur[i][1];}norm7(t);qsort(t,PC,sizeof(t[0]),cmpc);int f=0;for(k=0;k<norient;k++)if(same(t,orient[k])){f=1;break;}if(!f){for(i=0;i<PC;i++){orient[norient][i][0]=t[i][0];orient[norient][i][1]=t[i][1];}norient++;}}
  int t2[PC][2];for(i=0;i<PC;i++){t2[i][0]=cur[i][1];t2[i][1]=-cur[i][0];}for(i=0;i<PC;i++){cur[i][0]=t2[i][0];cur[i][1]=t2[i][1];}}}
static int W,H,nc;
static char occ[4096];
static int plcells[8192*PC]; static int npl;
static int covstart[4096]; static int covlist[8192*PC];
static int sel[600],nsel,best,bestsel[600],bestn;
static long long nodes,limit;
static clock_t t0; static double tlim;
static int dfs(int idx,int placed){
    if(nodes++>limit) return -1;
    if((nodes&4095)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) return -1;
    while(idx<nc && occ[idx]) idx++;
    if(idx>=nc){ if(placed>best){best=placed;bestn=nsel;memcpy(bestsel,sel,sizeof(int)*nsel);} return 0; }
    if(placed+(nc-idx)/PC<=best) return 0;
    int c=idx,i,j;
    for(i=covstart[c];i<covstart[c+1];i++){
        int p=covlist[i],ok=1;
        for(j=0;j<PC;j++) if(occ[plcells[p*PC+j]]){ok=0;break;}
        if(!ok)continue;
        for(j=0;j<PC;j++) occ[plcells[p*PC+j]]=1;
        sel[nsel++]=p;
        int r=dfs(idx+1,placed+1);
        nsel--; for(j=0;j<PC;j++) occ[plcells[p*PC+j]]=0;
        if(r==-1) return -1;
    }
    return dfs(idx+1,placed);
}
int main(int argc,char**argv){
    build_orients();
    W=atoi(argv[1]);H=atoi(argv[2]);
    limit=argc>3?atoll(argv[3]):100000000LL;
    tlim=argc>4?atof(argv[4]):1e9;
    nc=W*H;
    npl=0; int o,dx,dy,i;
    for(o=0;o<norient;o++){int mx=0,my=0;for(i=0;i<PC;i++){if(orient[o][i][0]>mx)mx=orient[o][i][0];if(orient[o][i][1]>my)my=orient[o][i][1];}
        for(dy=0;dy<H;dy++)for(dx=0;dx<W;dx++){for(i=0;i<PC;i++)plcells[npl*PC+i]=((orient[o][i][0]+dx)%W)+((orient[o][i][1]+dy)%H)*W;npl++;}}
    int cnt[4096];memset(cnt,0,sizeof(int)*nc);
    for(i=0;i<npl*PC;i++)cnt[plcells[i]]++;
    covstart[0]=0;for(i=0;i<nc;i++)covstart[i+1]=covstart[i]+cnt[i];
    int*fill=malloc(sizeof(int)*nc);memcpy(fill,covstart,sizeof(int)*nc);
    for(int p=0;p<npl;p++)for(i=0;i<PC;i++)covlist[fill[plcells[p*PC+i]]++]=p;
    t0=clock(); best=0;bestn=0;nsel=0;nodes=0;
    dfs(0,0);
    printf("%dx%d max=%d (area %d, bound %d) density=%.3f nodes=%lld\n",W,H,best,best*7,nc/PC,(double)best*7/nc,nodes);
    return 0;
}
