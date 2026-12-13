#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 30000
#define MAXCAND 400000

static int basep[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int nshapes=0; int shp[8][7][2];

int np=0;
int pcells[MAXP][7];
int prow[MAXP];
uint64_t pmask[MAXP][4];
int pshape[MAXP];

int candStart[NC+1]; int candList[MAXCAND]; int ncandTotal=0;

uint64_t rows[N];
uint64_t FULL;

int bestPieces=0;
int bestStack[400];
int stackP[400];
int placed=0;
long long nodes=0, nodeLimit=0;
int aborted=0;

static unsigned long long rngstate;
static inline unsigned long long xrand(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}

void genShapes(void){
    int cur[7][2]; memcpy(cur,basep,sizeof(basep));
    int seen[8][7][2]; int ns=0;
    for(int r=0;r<4;r++){
        int nx[7][2];
        for(int i=0;i<7;i++){ nx[i][0]=cur[i][1]; nx[i][1]=-cur[i][0]; }
        memcpy(cur,nx,sizeof(nx));
        for(int m=0;m<2;m++){
            int s[7][2];
            for(int i=0;i<7;i++){ s[i][0]= m? -cur[i][0]:cur[i][0]; s[i][1]=cur[i][1]; }
            int mx=100,my=100;
            for(int i=0;i<7;i++){ if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1]; }
            for(int i=0;i<7;i++){ s[i][0]-=mx; s[i][1]-=my; }
            // sort cells
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(s[j][0]<s[i][0]||(s[j][0]==s[i][0]&&s[j][1]<s[i][1])){int t0=s[i][0],t1=s[i][1];s[i][0]=s[j][0];s[i][1]=s[j][1];s[j][0]=t0;s[j][1]=t1;}
            int dup=0;
            for(int k=0;k<ns;k++){ int same=1; for(int i=0;i<7;i++) if(seen[k][i][0]!=s[i][0]||seen[k][i][1]!=s[i][1]){same=0;break;} if(same){dup=1;break;} }
            if(!dup){ for(int i=0;i<7;i++){seen[ns][i][0]=s[i][0];seen[ns][i][1]=s[i][1];} ns++; }
        }
    }
    nshapes=ns;
    for(int k=0;k<ns;k++)for(int i=0;i<7;i++){shp[k][i][0]=seen[k][i][0];shp[k][i][1]=seen[k][i][1];}
}

void genPlacements(void){
    np=0;
    for(int k=0;k<nshapes;k++){
        int w=0,h=0;
        for(int i=0;i<7;i++){ if(shp[k][i][0]>w)w=shp[k][i][0]; if(shp[k][i][1]>h)h=shp[k][i][1]; }
        w++;h++;
        for(int dy=0;dy+h<=N;dy++)for(int dx=0;dx+w<=N;dx++){
            if(np>=MAXP){fprintf(stderr,"too many placements\n");exit(1);}
            int mnr=100;
            for(int i=0;i<7;i++){
                int x=dx+shp[k][i][0], y=dy+shp[k][i][1];
                pcells[np][i]=y*N+x;
                if(y<mnr)mnr=y;
            }
            prow[np]=mnr; pshape[np]=k;
            for(int t=0;t<4;t++)pmask[np][t]=0;
            for(int i=0;i<7;i++){
                int x=dx+shp[k][i][0], y=dy+shp[k][i][1];
                pmask[np][y-mnr] |= (1ULL<<x);
            }
            np++;
        }
    }
}

int cmpint(const void*a,const void*b){ return *(const int*)a-*(const int*)b; }

void buildCand(void){
    int cnt[NC]; memset(cnt,0,sizeof(cnt));
    for(int p=0;p<np;p++)for(int i=0;i<7;i++)cnt[pcells[p][i]]++;
    int s=0; for(int c=0;c<NC;c++){candStart[c]=s; s+=cnt[c];}
    candStart[NC]=s; ncandTotal=s;
    if(s>MAXCAND){fprintf(stderr,"too many cands %d\n",s);exit(1);}
    int pos[NC]; memcpy(pos,candStart,sizeof(pos));
    for(int p=0;p<np;p++)for(int i=0;i<7;i++){int c=pcells[p][i]; candList[pos[c]++]=p;}
}

static inline int findFirstUncovered(void){
    for(int y=0;y<N;y++) if(rows[y]!=FULL){
        uint64_t inv=~rows[y];
        int x=__builtin_ctzll(inv);
        return y*N+x;
    }
    return -1;
}

static inline int fits(int p){
    int r=prow[p];
    if(rows[r]&pmask[p][0])return 0;
    if(pmask[p][1]&&(rows[r+1]&pmask[p][1]))return 0;
    if(pmask[p][2]&&(rows[r+2]&pmask[p][2]))return 0;
    if(pmask[p][3]&&(rows[r+3]&pmask[p][3]))return 0;
    return 1;
}
static inline void applyP(int p){
    int r=prow[p];
    rows[r]|=pmask[p][0]; rows[r+1]|=pmask[p][1]; rows[r+2]|=pmask[p][2]; rows[r+3]|=pmask[p][3];
}
static inline void undoP(int p){
    int r=prow[p];
    rows[r]^=pmask[p][0]; rows[r+1]^=pmask[p][1]; rows[r+2]^=pmask[p][2]; rows[r+3]^=pmask[p][3];
}

// candidate ordering scratch
static int orderBuf[2000];

void dfs(void){
    if(aborted)return;
    if(++nodes>nodeLimit){aborted=1;return;}
    int c=findFirstUncovered();
    if(c<0){ // impossible in principle
        if(placed>bestPieces){bestPieces=placed;memcpy(bestStack,stackP,sizeof(int)*placed);} return;
    }
    if(placed>bestPieces){bestPieces=placed;memcpy(bestStack,stackP,sizeof(int)*placed);}
    int s=candStart[c], e=candStart[c+1];
    // gather valid
    int nv=0;
    for(int i=s;i<e;i++){ int p=candList[i]; if(fits(p)) orderBuf[nv++]=p; }
    // shuffle
    for(int i=nv-1;i>0;i--){int j=xrand()%(i+1); int t=orderBuf[i];orderBuf[i]=orderBuf[j];orderBuf[j]=t;}
    for(int i=0;i<nv;i++){
        int p=orderBuf[i];
        applyP(p); stackP[placed]=p; placed++;
        dfs();
        placed--; undoP(p);
        if(aborted)return;
    }
}

void writeSol(const char*path,int*st,int n){
    FILE*f=fopen(path,"w");
    for(int i=0;i<n;i++){
        int p=st[i];
        for(int j=0;j<7;j++){ int c=pcells[p][j]; fprintf(f,"%d %d",c%N,c/N); if(j<6)fprintf(f," "); }
        fprintf(f,"\n");
    }
    fclose(f);
}

int main(int argc,char**argv){
    long long nl = argc>1? atoll(argv[1]): 1000000;
    unsigned long long seed = argc>2? strtoull(argv[2],0,10):12345;
    int reps = argc>3? atoi(argv[3]):1;
    const char*out = argc>4? argv[4] : "sol_best.txt";
    rngstate=seed*2654435761ULL+1;
    FULL=(1ULL<<N)-1;
    genShapes(); genPlacements(); buildCand();
    fprintf(stderr,"shapes %d placements %d cands %d\n",nshapes,np,ncandTotal);
    bestPieces=0;
    for(int r=0;r<reps;r++){
        memset(rows,0,sizeof(rows)); placed=0; nodes=0; nodeLimit=nl; aborted=0;
        dfs();
        if(bestPieces>0) writeSol(out,bestStack,bestPieces);
        fprintf(stderr,"rep %d best %d\n",r,bestPieces);
    }
    printf("BEST %d\n",bestPieces);
    return 0;
}
