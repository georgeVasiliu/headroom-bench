#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 64
static int N, M; /* N width, M height */
static int NN;
static int grid[MAXN*MAXN];
static int pieceid[MAXN*MAXN]; /* which placement occupies */
static int bestcnt;
static int bestgrid[MAXN*MAXN];

static int base[8][7][2];
static int norient=8;
static int noff[8]; /* number of cells */
static int PL[8*MAXN*MAXN][7][2];
static int nplace;
static int placeOff[8*MAXN*MAXN]; /* index into PL */

static int holeBudget;
static int holesUsed;
static int placed;
static long long nodes, nodeLimit;
static int aborted;

/* placements covering each cell: build as linked list arrays */
static int *cellHead; /* size NN */
static int *nextPl;   /* size nplace*? each placement covers 7 cells, so 7*nplace entries */
static int *plOfEntry;
static int nEntries;

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}

static int ORDER[8*MAXN*MAXN]; /* shuffle order of entries per cell? simpler: per-cell ordering via linked list order */

/* For randomization we shuffle the placement list globally once per run and build linked lists in that order. */

static int bestplace[MAXN*MAXN];
static int bestpl_count;
static int curplace[MAXN*MAXN];

static int dfs(void){
    if(aborted) return 0;
    nodes++;
    if(nodes>nodeLimit){aborted=1;return 0;}
    int c=-1;
    for(int i=0;i<NN;i++) if(grid[i]==0){c=i;break;}
    if(c<0){ return 1; }
    /* try placements covering c */
    for(int e=cellHead[c]; e>=0; e=nextPl[e]){
        int p=plOfEntry[e];
        int ok=1;
        for(int k=0;k<7;k++){
            int x=PL[p][k][0], y=PL[p][k][1];
            if(grid[y*N+x]){ok=0;break;}
        }
        if(!ok) continue;
        for(int k=0;k<7;k++){int x=PL[p][k][0],y=PL[p][k][1]; grid[y*N+x]=1; pieceid[y*N+x]=p;}
        placed++;
        if(dfs()) return 1;
        placed--;
        for(int k=0;k<7;k++){int x=PL[p][k][0],y=PL[p][k][1]; grid[y*N+x]=0;}
    }
    if(holesUsed<holeBudget){
        holesUsed++; grid[c]=2;
        if(dfs()) return 1;
        grid[c]=0; holesUsed--;
    }
    return 0;
}

int main(int argc,char**argv){
    N=atoi(argv[1]); M=atoi(argv[2]); NN=N*M;
    holeBudget=atoi(argv[3]);
    nodeLimit=atoll(argv[4]);
    int runs=atoi(argv[5]);
    unsigned long long seed=atoll(argv[6]);
    rngstate=seed?seed:1;
    /* base orientations */
    int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cur[7][2]; memcpy(cur,P,sizeof(P));
    int cnt=0;
    for(int r=0;r<4;r++){
        for(int f=0;f<2;f++){
            int mx=999,my=999;
            for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1]; if(f){x=-x;} if(x<mx)mx=x; if(y<my)my=y;}
            int found=0;
            /* dedupe */
            int tmp[7][2];
            for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1]; if(f)x=-x; tmp[i][0]=x-mx; tmp[i][1]=y-my;}
            /* sort */
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
                if(tmp[j][0]<tmp[i][0]||(tmp[j][0]==tmp[i][0]&&tmp[j][1]<tmp[i][1])){int a=tmp[i][0],b=tmp[i][1];tmp[i][0]=tmp[j][0];tmp[i][1]=tmp[j][1];tmp[j][0]=a;tmp[j][1]=b;}
            }
            for(int o=0;o<cnt;o++){
                int same=1; for(int i=0;i<7;i++) if(base[o][i][0]!=tmp[i][0]||base[o][i][1]!=tmp[i][1]){same=0;break;}
                if(same){found=1;break;}
            }
            if(!found){ for(int i=0;i<7;i++){base[cnt][i][0]=tmp[i][0];base[cnt][i][1]=tmp[i][1];} cnt++; }
        }
        /* rotate cur: (x,y)->(y,-x) */
        int nx[7][2];
        for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}
        memcpy(cur,nx,sizeof(cur));
    }
    norient=cnt;
    /* generate placements */
    nplace=0;
    for(int o=0;o<norient;o++){
        int w=0,h=0;
        for(int i=0;i<7;i++){ if(base[o][i][0]+1>w)w=base[o][i][0]+1; if(base[o][i][1]+1>h)h=base[o][i][1]+1;}
        for(int ty=0;ty+h<=M;ty++)for(int tx=0;tx+w<=N;tx++){
            for(int i=0;i<7;i++){PL[nplace][i][0]=tx+base[o][i][0];PL[nplace][i][1]=ty+base[o][i][1];}
            nplace++;
        }
    }
    fprintf(stderr,"orientations %d placements %d\n",norient,nplace);
    /* linked lists */
    cellHead=malloc(sizeof(int)*NN);
    int *perm=malloc(sizeof(int)*nplace);
    nextPl=malloc(sizeof(int)*nplace*7);
    plOfEntry=malloc(sizeof(int)*nplace*7);
    bestpl_count=0;
    int best=0;
    for(int run=0;run<runs;run++){
        for(int i=0;i<nplace;i++)perm[i]=i;
        for(int i=nplace-1;i>0;i--){int j=(int)(xr()%(unsigned)(i+1)); int t=perm[i];perm[i]=perm[j];perm[j]=t;}
        nEntries=0;
        for(int i=0;i<NN;i++)cellHead[i]=-1;
        for(int q=0;q<nplace;q++){
            int p=perm[q];
            for(int k=0;k<7;k++){
                int c=PL[p][k][1]*N+PL[p][k][0];
                plOfEntry[nEntries]=p; nextPl[nEntries]=cellHead[c]; cellHead[c]=nEntries; nEntries++;
            }
        }
        memset(grid,0,sizeof(int)*NN);
        holesUsed=0; placed=0; nodes=0; aborted=0;
        int r=dfs();
        if(r){
            best=placed;
            memcpy(bestgrid,grid,sizeof(int)*NN);
            memcpy(bestplace,pieceid,sizeof(int)*NN);
            fprintf(stderr,"run %d SOLVED pieces %d holes %d nodes %lld\n",run,placed,holesUsed,nodes);
            break;
        } else {
            fprintf(stderr,"run %d fail nodes %lld aborted %d\n",run,nodes,aborted);
        }
    }
    if(best){
        printf("%d\n",best);
        /* output pieces: reconstruct by scanning cells with grid==1 and grouping by pieceid */
        char *done=calloc(NN,1);
        int cntp=0;
        for(int i=0;i<NN;i++){
            if(bestgrid[i]==1 && !done[i]){
                int p=bestplace[i]; cntp++;
                for(int k=0;k<7;k++){int x=PL[p][k][0],y=PL[p][k][1]; done[y*N+x]=1;}
                for(int k=0;k<7;k++){printf("%d %d ",PL[p][k][0],PL[p][k][1]);}
                printf("\n");
            }
        }
        fprintf(stderr,"emitted %d\n",cntp);
    } else printf("0\n");
    return 0;
}
