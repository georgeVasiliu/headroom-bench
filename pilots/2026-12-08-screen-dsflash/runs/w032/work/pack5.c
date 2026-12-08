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
int candStart[NC+1]; int candList[MAXCAND];
uint64_t rows[N];
uint64_t FULL;
int cnt[NC];
int mark[MAXP];
int curmark=0;
int bestPieces=0;
int bestStack[400];
int stackP[400];
int holeCells[400]; int nholesMarked=0;
int placed=0;
long long nodes=0, nodeLimit=0;
int aborted=0;
int verbose=0;
int uncoveredCount;
int holesLeft;
double tlimit=0; static double t0=0;
static unsigned long long rngstate;
static inline unsigned long long xrand(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}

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
            int mnr=100;
            for(int i=0;i<7;i++){int x=dx+shp[k][i][0], y=dy+shp[k][i][1]; pcells[np][i]=y*N+x; if(y<mnr)mnr=y;}
            prow[np]=mnr;
            for(int t=0;t<4;t++)pmask[np][t]=0;
            for(int i=0;i<7;i++){int x=dx+shp[k][i][0], y=dy+shp[k][i][1]; pmask[np][y-mnr]|=(1ULL<<x);}
            np++;
        }
    }
}

void buildCand(void){
    int c2[NC]; memset(c2,0,sizeof(c2));
    for(int p=0;p<np;p++)for(int i=0;i<7;i++)c2[pcells[p][i]]++;
    int s=0; for(int c=0;c<NC;c++){candStart[c]=s; s+=c2[c];}
    candStart[NC]=s;
    int pos[NC]; memcpy(pos,candStart,sizeof(pos));
    for(int p=0;p<np;p++)for(int i=0;i<7;i++){int c=pcells[p][i]; candList[pos[c]++]=p;}
}

static inline int isValid(int q){
    int r=prow[q];
    if(rows[r]&pmask[q][0])return 0;
    if(pmask[q][1]&&(rows[r+1]&pmask[q][1]))return 0;
    if(pmask[q][2]&&(rows[r+2]&pmask[q][2]))return 0;
    if(pmask[q][3]&&(rows[r+3]&pmask[q][3]))return 0;
    return 1;
}

void recomputeCnt(void){
    memset(cnt,0,sizeof(cnt));
    for(int q=0;q<np;q++) if(isValid(q)) for(int k=0;k<7;k++) cnt[pcells[q][k]]++;
}

static inline void applyP(int p){
    curmark++;
    for(int i=0;i<7;i++){
        int c=pcells[p][i];
        for(int j=candStart[c];j<candStart[c+1];j++){
            int q=candList[j];
            if(mark[q]==curmark)continue;
            mark[q]=curmark;
            if(isValid(q)){ for(int k=0;k<7;k++)cnt[pcells[q][k]]--; }
        }
    }
    int r=prow[p];
    rows[r]|=pmask[p][0]; rows[r+1]|=pmask[p][1]; rows[r+2]|=pmask[p][2]; rows[r+3]|=pmask[p][3];
    uncoveredCount-=7;
}
static inline void undoP(int p){
    int r=prow[p];
    rows[r]^=pmask[p][0]; rows[r+1]^=pmask[p][1]; rows[r+2]^=pmask[p][2]; rows[r+3]^=pmask[p][3];
    uncoveredCount+=7;
    curmark++;
    for(int i=0;i<7;i++){
        int c=pcells[p][i];
        for(int j=candStart[c];j<candStart[c+1];j++){
            int q=candList[j];
            if(mark[q]==curmark)continue;
            mark[q]=curmark;
            if(isValid(q)){ for(int k=0;k<7;k++)cnt[pcells[q][k]]++; }
        }
    }
}
// mark a single cell as hole: same effect as covering it (invalidates placements through it)
static inline void applyHole(int c){
    curmark++;
    for(int j=candStart[c];j<candStart[c+1];j++){
        int q=candList[j];
        if(mark[q]==curmark)continue;
        mark[q]=curmark;
        if(isValid(q)){ for(int k=0;k<7;k++)cnt[pcells[q][k]]--; }
    }
    rows[c/N]|=(1ULL<<(c%N));
    uncoveredCount--; holesLeft--;
}
static inline void undoHole(int c){
    rows[c/N]^=(1ULL<<(c%N));
    uncoveredCount++; holesLeft++;
    curmark++;
    for(int j=candStart[c];j<candStart[c+1];j++){
        int q=candList[j];
        if(mark[q]==curmark)continue;
        mark[q]=curmark;
        if(isValid(q)){ for(int k=0;k<7;k++)cnt[pcells[q][k]]++; }
    }
}

int orderBuf[4000];
int found=0;

void dfs(void){
    if(aborted)return;
    if(++nodes>nodeLimit){aborted=1;return;}
    if((nodes&65535)==0 && tlimit>0 && now()-t0>tlimit){aborted=1;return;}
    if(placed>bestPieces){
        bestPieces=placed; memcpy(bestStack,stackP,sizeof(int)*placed);
        if(verbose)fprintf(stderr,"new best %d (holes used %d) at node %lld\n",bestPieces,bestStack[0]>=0?0:0,nodes);
    }
    if(placed + (uncoveredCount-holesLeft)/7 <= bestPieces)return;
    int bestc=-1,bestv=1000000;
    for(int y=0;y<N;y++){
        uint64_t m=rows[y];
        if(m==FULL)continue;
        uint64_t inv=(~m)&FULL;
        int base=y*N;
        while(inv){
            int x=__builtin_ctzll(inv); inv&=inv-1;
            int c=base+x; int v=cnt[c];
            if(v<bestv){bestv=v;bestc=c; if(v<=1)goto found;}
        }
    }
    found:
    if(bestc<0)return;
    if(bestv==0){
        if(holesLeft<=0)return;
        applyHole(bestc);
        dfs();
        undoHole(bestc);
        return;
    }
    int s=candStart[bestc],e=candStart[bestc+1];
    int nv=0;
    for(int i=s;i<e;i++){int q=candList[i]; if(isValid(q)) orderBuf[nv++]=q;}
    for(int i=nv-1;i>0;i--){int j=xrand()%(i+1); int t=orderBuf[i];orderBuf[i]=orderBuf[j];orderBuf[j]=t;}
    for(int i=0;i<nv;i++){
        int p=orderBuf[i];
        applyP(p); stackP[placed]=p; placed++;
        dfs();
        placed--; undoP(p);
        if(aborted)return;
    }
    if(holesLeft>0){
        applyHole(bestc);
        dfs();
        undoHole(bestc);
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
    const char*out = argc>3? argv[3] : "sol_best.txt";
    int holes = argc>4? atoi(argv[4]) : 4;
    verbose = argc>5? atoi(argv[5]):0;
    tlimit = argc>6? atof(argv[6]):0;
    rngstate=seed*2654435761ULL+1;
    FULL=(1ULL<<N)-1;
    genShapes(); genPlacements(); buildCand();
    memset(mark,0,sizeof(mark));
    memset(rows,0,sizeof(rows));
    rows[0]|=1ULL; rows[0]|=(1ULL<<(N-1)); rows[N-1]|=1ULL; rows[N-1]|=(1ULL<<(N-1));
    recomputeCnt();
    placed=0;nodes=0;nodeLimit=nl;aborted=0;bestPieces=0;
    uncoveredCount=NC-4; holesLeft=holes;
    t0=now();
    dfs();
    writeSol(out,bestStack,bestPieces);
    printf("BEST %d nodes %lld aborted %d\n",bestPieces,nodes,aborted);
    return 0;
}
