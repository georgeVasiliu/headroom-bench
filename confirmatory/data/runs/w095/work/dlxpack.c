// DLX-based packer with "skip cell" budget: places max pieces of the heptomino in an M x N board.
// Usage: ./dlxpack M N holes timelimit seed [outfile]
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

static int M,Nn;
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
#define MAXROWS 40000
#define MAXCOLS 2500
#define MAXNODES (MAXROWS*8+MAXCOLS+16)
static int L[MAXNODES],R[MAXNODES],U[MAXNODES],D[MAXNODES],COL[MAXNODES],ROW[MAXNODES];
static int S[MAXCOLS];
static int sz=0;
static int *solrows; static int nsol=0;
static long long nodes=0, nodelimit=0;
static int found=0;
static int budget_left=0;
static int plc[MAXROWS][7];
static uint64_t rngstate=12345;
static inline uint64_t xr(){ uint64_t x=rngstate; x^=x<<13; x^=x>>7; x^=x<<17; rngstate=x; return x;}
static inline int rnd(int n){ return (int)(xr()%(uint64_t)n); }

static void init_cols(int n){
    for(int i=0;i<=n;i++){
        int id=sz++;
        COL[id]=i; L[id]=(i==0?n:i-1); R[id]=(i==n?0:i+1); U[id]=D[id]=id; S[i]=0;
    }
}
static void add_row(int *cols,int k,int rowid){
    int first=-1,prev=-1;
    for(int j=0;j<k;j++){
        int c=cols[j];
        int id=sz++;
        COL[id]=c; ROW[id]=rowid;
        int h=c;
        U[id]=U[h]; D[id]=h; D[U[h]]=id; U[h]=id; S[c]++;
        if(first<0){first=prev=id;} else { R[prev]=id; L[id]=prev; prev=id; }
    }
    R[prev]=first; L[first]=prev;
}
static inline void cover(int c){
    R[L[c]]=R[c]; L[R[c]]=L[c];
    for(int i=D[c];i!=c;i=D[i]) for(int j=R[i];j!=i;j=R[j]){ U[D[j]]=U[j]; D[U[j]]=D[j]; S[COL[j]]--; }
}
static inline void uncover(int c){
    for(int i=U[c];i!=c;i=U[i]) for(int j=L[i];j!=i;j=L[j]){ S[COL[j]]++; U[D[j]]=j; D[U[j]]=j; }
    R[L[c]]=c; L[R[c]]=c;
}
static int skipcol[MAXCOLS];
static int nsol_skip=0;

static int solve(){
    if(R[0]==0){ found=1; return 1; }
    if(nodes>nodelimit) return 0;
    int bestc=-1,bests=1<<30; int ties=0;
    for(int c=R[0];c!=0;c=R[c]){
        if(S[c]<bests){bests=S[c];bestc=c;ties=1;}
        else if(S[c]==bests){ ties++; if(rnd(ties)==0) bestc=c; }
    }
    nodes++;
    if(bests==0){
        if(budget_left>0){
            budget_left--; skipcol[nsol_skip++]=bestc; cover(bestc);
            if(solve()) return 1;
            uncover(bestc); nsol_skip--; budget_left++;
        }
        return 0;
    }
    cover(bestc);
    // gather rows of bestc into array to allow random order
    int cnt=0; int *rows=malloc(sizeof(int)*64);
    int cap=64;
    for(int r=D[bestc];r!=bestc;r=D[r]){ if(cnt==cap){cap*=2; rows=realloc(rows,sizeof(int)*cap);} rows[cnt++]=r; }
    // shuffle
    for(int i=cnt-1;i>0;i--){ int j=rnd(i+1); int t=rows[i];rows[i]=rows[j];rows[j]=t; }
    for(int k=0;k<cnt;k++){
        int r=rows[k];
        solrows[nsol++]=ROW[r];
        for(int j=R[r];j!=r;j=R[j]) cover(COL[j]);
        if(solve()){ free(rows); return 1; }
        for(int j=L[r];j!=r;j=L[j]) uncover(COL[j]);
        nsol--;
    }
    free(rows);
    uncover(bestc);
    // optional: skip bestc
    if(budget_left>0){
        budget_left--; skipcol[nsol_skip++]=bestc; cover(bestc);
        if(solve()) return 1;
        uncover(bestc); nsol_skip--; budget_left++;
    }
    return 0;
}

static int ori[8][7][2]; static int no=0;

int main(int argc,char**argv){
    M=atoi(argv[1]); Nn=atoi(argv[2]);
    int holes=atoi(argv[3]);
    double tl=atof(argv[4]);
    unsigned seed=atoi(argv[5]);
    const char*outfile = argc>6? argv[6] : "/work/dlxbest.txt";
    rngstate = 88172645463325252ULL ^ ((uint64_t)seed*0x9E3779B97F4A7C15ULL);
    for(int i=0;i<50;i++) xr();
    int cells=M*Nn;
    int cur[7][2];
    for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
    for(int r=0;r<4;r++){
        int refl[7][2];
        for(int i=0;i<7;i++){ refl[i][0]=-cur[i][0]; refl[i][1]=cur[i][1]; }
        int (*arrs[2])[2] = { cur, refl };
        for(int a=0;a<2;a++){
            int mnx=100,mny=100;
            for(int i=0;i<7;i++){ if(arrs[a][i][0]<mnx)mnx=arrs[a][i][0]; if(arrs[a][i][1]<mny)mny=arrs[a][i][1]; }
            int t[7][2];
            for(int i=0;i<7;i++){t[i][0]=arrs[a][i][0]-mnx;t[i][1]=arrs[a][i][1]-mny;}
            int dup=0;
            for(int o=0;o<no;o++){ int same=1; for(int i=0;i<7;i++){int f=0; for(int j=0;j<7;j++) if(ori[o][j][0]==t[i][0]&&ori[o][j][1]==t[i][1]){f=1;break;} if(!f){same=0;break;}} if(same){dup=1;break;} }
            if(!dup){ for(int i=0;i<7;i++){ori[no][i][0]=t[i][0];ori[no][i][1]=t[i][1];} no++; }
        }
        for(int i=0;i<7;i++){ int x=cur[i][0],y=cur[i][1]; cur[i][0]=y; cur[i][1]=-x; }
    }
    init_cols(cells);
    int nrows=0;
    for(int o=0;o<no;o++){
        int maxx=0,maxy=0;
        for(int i=0;i<7;i++){ if(ori[o][i][0]>maxx)maxx=ori[o][i][0]; if(ori[o][i][1]>maxy)maxy=ori[o][i][1]; }
        for(int dx=0;dx+maxx<M;dx++) for(int dy=0;dy+maxy<Nn;dy++){
            int cols[7];
            for(int i=0;i<7;i++){ int x=ori[o][i][0]+dx, y=ori[o][i][1]+dy; cols[i]=y*M+x+1; plc[nrows][i]=y*M+x; }
            add_row(cols,7,nrows); nrows++;
        }
    }
    solrows=malloc(sizeof(int)*nrows);
    long long target = (long long)(cells-holes)/7;
    fprintf(stderr,"rows=%d cells=%d target=%lld\n",nrows,cells,target);
    clock_t t0=clock();
    int attempt=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
        attempt++;
        // rebuild? we modified structure by cover/uncover but it's restored on backtrack.
        // But nodes counter resets; the matrix should be in pristine state.
        nsol=0; nsol_skip=0; budget_left=holes; found=0;
        nodelimit = nodes + 2000000;
        int r=solve();
        if(r){
            printf("FOUND %d pieces (%d holes)\n",nsol,nsol_skip);
            FILE*f=fopen(outfile,"w");
            for(int i=0;i<nsol;i++){ for(int j=0;j<7;j++) fprintf(f,"%d %d ",plc[solrows[i]][j]%M, plc[solrows[i]][j]/M); fprintf(f,"\n"); }
            fclose(f);
            fprintf(stderr,"attempts=%d\n",attempt);
            return 0;
        }
    }
    printf("NOTFOUND target=%lld nodes=%lld attempts=%d\n",target,nodes,attempt);
    return 0;
}
