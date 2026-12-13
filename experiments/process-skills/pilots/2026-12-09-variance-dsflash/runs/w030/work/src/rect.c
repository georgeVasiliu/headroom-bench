#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define PC 7
static int piece[PC][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int orient[8][PC][2]; static int norient;
static void norm7(int cs[PC][2]){int mx=100,my=100,i;for(i=0;i<PC;i++){if(cs[i][0]<mx)mx=cs[i][0];if(cs[i][1]<my)my=cs[i][1];}for(i=0;i<PC;i++){cs[i][0]-=mx;cs[i][1]-=my;}}
static int cmpc(const void*a,const void*b){const int*x=a,*y=b;if(x[0]!=y[0])return x[0]-y[0];return x[1]-y[1];}
static int same(int a[PC][2],int b[PC][2]){int i;for(i=0;i<PC;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void build_orients(void){int cur[PC][2],i,k,r,m;norient=0;for(i=0;i<PC;i++){cur[i][0]=piece[i][0];cur[i][1]=piece[i][1];}
 for(r=0;r<4;r++){for(m=0;m<2;m++){int t[PC][2];for(i=0;i<PC;i++){t[i][0]=m?-cur[i][0]:cur[i][0];t[i][1]=cur[i][1];}norm7(t);qsort(t,PC,sizeof(t[0]),cmpc);int f=0;for(k=0;k<norient;k++)if(same(t,orient[k])){f=1;break;}if(!f){for(i=0;i<PC;i++){orient[norient][i][0]=t[i][0];orient[norient][i][1]=t[i][1];}norient++;}}
  int t2[PC][2];for(i=0;i<PC;i++){t2[i][0]=cur[i][1];t2[i][1]=-cur[i][0];}for(i=0;i<PC;i++){cur[i][0]=t2[i][0];cur[i][1]=t2[i][1];}}}

static int W,H;
static int *occ; /* W*H */
static int *covers; /* for each cell, list of placements */
static int *covstart, *covlist; static int npl;
static int *plcells; /* npl*PC */
static int sol[1000]; static int nsol; static long long nodes, nodeLimit;

static int dfs(void){
    nodes++; if(nodes>nodeLimit) return -1;
    /* find first free cell */
    int c; for(c=0;c<W*H;c++) if(!occ[c]) break;
    if(c==W*H) return 1;
    if(W*H - c < PC*( (W*H)/PC ) ) {}
    int i,j;
    for(i=covstart[c];i<covstart[c+1];i++){
        int p=covlist[i]; int ok=1;
        for(j=0;j<PC;j++) if(occ[plcells[p*PC+j]]){ok=0;break;}
        if(!ok) continue;
        for(j=0;j<PC;j++) occ[plcells[p*PC+j]]=1;
        sol[nsol++]=p;
        int r=dfs();
        if(r==1) return 1;
        if(r==-1) return -1;
        nsol--; for(j=0;j<PC;j++) occ[plcells[p*PC+j]]=0;
    }
    return 0;
}

int main(int argc,char**argv){
    build_orients();
    int w=atoi(argv[1]), h=atoi(argv[2]);
    nodeLimit = argc>3? atoll(argv[3]) : 2000000LL;
    W=w;H=h;
    /* enumerate placements */
    int maxpl=8*W*H; plcells=malloc(sizeof(int)*PC*maxpl);
    int *tmpcov=malloc(sizeof(int)*maxpl); npl=0;
    int o,dx,dy,i;
    int cnt[W*H]; memset(cnt,0,sizeof(int)*W*H);
    for(o=0;o<norient;o++){
        int mx=0,my=0; for(i=0;i<PC;i++){if(orient[o][i][0]>mx)mx=orient[o][i][0];if(orient[o][i][1]>my)my=orient[o][i][1];}
        for(dy=0;dy+my<H;dy++)for(dx=0;dx+mx<W;dx++){
            for(i=0;i<PC;i++){ plcells[npl*PC+i]=(orient[o][i][0]+dx)+(orient[o][i][1]+dy)*W; cnt[plcells[npl*PC+i]]++; }
            npl++;
        }
    }
    covstart=malloc(sizeof(int)*(W*H+1)); covstart[0]=0;
    for(i=0;i<W*H;i++) covstart[i+1]=covstart[i]+cnt[i];
    covlist=malloc(sizeof(int)*covstart[W*H]);
    int *fill=malloc(sizeof(int)*W*H); memcpy(fill,covstart,sizeof(int)*W*H);
    int p; for(p=0;p<npl;p++) for(i=0;i<PC;i++){ int c=plcells[p*PC+i]; covlist[fill[c]++]=p; }
    printf("norient %d npl %d cov0 %d\n",norient,npl,covstart[1]-covstart[0]);
    occ=calloc(W*H,sizeof(int));
    int r=dfs();
    if(r==1){ printf("TILED %dx%d pieces %d nodes %lld\n",W,H,nsol,nodes); }
    else printf("FAIL %dx%d nodes %lld\n",W,H,nodes);
    return 0;
}
