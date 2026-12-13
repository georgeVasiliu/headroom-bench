#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int N,M,NN;
static unsigned char grid[4096];
static int firstEmpty;
static int holesUsed,holeBudget;
static long long nodes,nodeLimit; static int aborted;
static int base[8][7][2]; static int norient;
static int PLN; static int (*PL)[7][2];
static int *cellHead,*nextPl,*plOfEntry;
static unsigned long long rng=1;
static inline unsigned long long xr(){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;}
static int bestplaced; static int placedCount;
static unsigned char bestgrid[4096];
static int bestpiece[4096]; static int pieceid[4096];

static int dfs(void){
    if(aborted) return 0;
    nodes++;
    if(nodes>nodeLimit){aborted=1;return 0;}
    int c=firstEmpty;
    if(c>=NN){ if(placedCount>bestplaced){bestplaced=placedCount;memcpy(bestgrid,grid,NN);memcpy(bestpiece,pieceid,4*NN);} return 1; }
    for(int e=cellHead[c];e>=0;e=nextPl[e]){
        int p=plOfEntry[e];
        int ok=1;
        for(int k=0;k<7;k++){int x=PL[p][k][0],y=PL[p][k][1]; if(grid[y*N+x]){ok=0;break;}}
        if(!ok) continue;
        for(int k=0;k<7;k++){int x=PL[p][k][0],y=PL[p][k][1]; grid[y*N+x]=1; pieceid[y*N+x]=p;}
        placedCount++;
        int nf=c+1; while(nf<NN && grid[nf]) nf++;
        int old=firstEmpty; firstEmpty=nf;
        if(dfs()) return 1;
        firstEmpty=old;
        placedCount--;
        for(int k=0;k<7;k++){int x=PL[p][k][0],y=PL[p][k][1]; grid[y*N+x]=0;}
    }
    if(holesUsed<holeBudget){
        holesUsed++; grid[c]=2; pieceid[c]=-1;
        int nf=c+1; while(nf<NN && grid[nf]) nf++;
        int old=firstEmpty; firstEmpty=nf;
        if(dfs()) return 1;
        firstEmpty=old; grid[c]=0; holesUsed--;
    }
    return 0;
}

int main(int argc,char**argv){
    /* args: maskfile holeBudget nodeLimit seed */
    FILE*f=fopen(argv[1],"r");
    char line[4096]; M=0; N=0;
    int region[4096];
    while(fgets(line,sizeof line,f)){
        int L=strlen(line); while(L>0&&(line[L-1]=='\n'||line[L-1]=='\r')) line[--L]=0;
        if(L>N)N=L;
        for(int i=0;i<L;i++) region[M*4096+i]=0;
        M++;
    }
    /* re-read properly */
    fseek(f,0,SEEK_SET);
    int rmask[256][256]; memset(rmask,0,sizeof rmask);
    M=0;
    while(fgets(line,sizeof line,f)){
        int L=strlen(line); while(L>0&&(line[L-1]=='\n'||line[L-1]=='\r')) line[--L]=0;
        if(L>N)N=L;
        for(int i=0;i<L;i++) if(line[i]!='.'&&line[i]!=' ') rmask[M][i]=1;
        M++;
    }
    fclose(f);
    NN=N*M;
    holeBudget=atoi(argv[2]); nodeLimit=atoll(argv[3]); rng=atoll(argv[4]); if(!rng)rng=1;
    int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cur[7][2]; memcpy(cur,P,sizeof P); int cnt=0;
    for(int r=0;r<4;r++){
        for(int f2=0;f2<2;f2++){
            int mx=999,my=999; int tmp[7][2];
            for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1]; if(f2)x=-x; tmp[i][0]=x; tmp[i][1]=y; if(x<mx)mx=x; if(y<my)my=y;}
            for(int i=0;i<7;i++){tmp[i][0]-=mx;tmp[i][1]-=my;}
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(tmp[j][0]<tmp[i][0]||(tmp[j][0]==tmp[i][0]&&tmp[j][1]<tmp[i][1])){int a=tmp[i][0],b=tmp[i][1];tmp[i][0]=tmp[j][0];tmp[i][1]=tmp[j][1];tmp[j][0]=a;tmp[j][1]=b;}
            int found=0;
            for(int o=0;o<cnt;o++){int s=1;for(int i=0;i<7;i++)if(base[o][i][0]!=tmp[i][0]||base[o][i][1]!=tmp[i][1]){s=0;break;} if(s){found=1;break;}}
            if(!found){for(int i=0;i<7;i++){base[cnt][i][0]=tmp[i][0];base[cnt][i][1]=tmp[i][1];}cnt++;}
        }
        int nx[7][2]; for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];} memcpy(cur,nx,sizeof cur);
    }
    norient=cnt;
    PL=malloc(sizeof(int)*8*4096*7*2);
    PLN=0;
    for(int o=0;o<norient;o++){
        int w=0,h=0;
        for(int i=0;i<7;i++){if(base[o][i][0]+1>w)w=base[o][i][0]+1; if(base[o][i][1]+1>h)h=base[o][i][1]+1;}
        for(int ty=0;ty+h<=M;ty++)for(int tx=0;tx+w<=N;tx++){
            int ok=1;
            for(int i=0;i<7;i++) if(!rmask[ty+base[o][i][1]][tx+base[o][i][0]]){ok=0;break;}
            if(!ok) continue;
            for(int i=0;i<7;i++){PL[PLN][i][0]=tx+base[o][i][0];PL[PLN][i][1]=ty+base[o][i][1];}
            PLN++;
        }
    }
    fprintf(stderr,"N=%d M=%d placements=%d\n",N,M,PLN);
    cellHead=malloc(4*NN); nextPl=malloc(4*PLN*7); plOfEntry=malloc(4*PLN*7);
    for(int i=0;i<NN;i++) cellHead[i]=-1;
    int ne=0;
    for(int p=0;p<PLN;p++) for(int k=0;k<7;k++){
        int c=PL[p][k][1]*N+PL[p][k][0];
        plOfEntry[ne]=p; nextPl[ne]=cellHead[c]; cellHead[c]=ne++;
    }
    memset(grid,0,NN);
    /* cells outside region are blocked */
    for(int y=0;y<M;y++)for(int x=0;x<N;x++) if(!rmask[y][x]) grid[y*N+x]=3;
    firstEmpty=0; while(firstEmpty<NN && grid[firstEmpty]) firstEmpty++;
    bestplaced=-1; placedCount=0;
    int ok=dfs();
    fprintf(stderr,"result %d bestplaced %d nodes %lld aborted %d holes %d\n",ok,bestplaced,nodes,aborted,holesUsed);
    if(bestplaced>0){
        printf("%d\n",bestplaced);
        unsigned char *done=calloc(NN,1);
        for(int i=0;i<NN;i++) if(bestgrid[i]==1 && !done[i]){
            int p=bestpiece[i];
            for(int k=0;k<7;k++){int x=PL[p][k][0],y=PL[p][k][1];done[y*N+x]=1;printf("%d %d ",x,y);}
            printf("\n");
        }
    }
    return 0;
}
