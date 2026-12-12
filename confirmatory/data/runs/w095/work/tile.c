// General exact-cover tiler for m x n rectangle with the heptomino. Usage: ./tile m n [timelimit]
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

static int M,Nn;
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};

// DLX structures
#define MAXROWS 300000
#define MAXCOLS 2500
#define MAXNODES (MAXROWS*8+MAXCOLS+10)
static int L[MAXNODES],R[MAXNODES],U[MAXNODES],D[MAXNODES],COL[MAXNODES],ROW[MAXNODES];
static int S[MAXCOLS];
static int sz=0;
static int ncols=0;
static int *solrows; static int nsol=0;
static long long nodes=0, nodelimit=0;
static int found=0;

static int newnode(){ return sz++; }
static void init_cols(int n){
    ncols=n;
    for(int i=0;i<=n;i++){
        int id=newnode();
        COL[id]=i;
        L[id]= (i==0? id: id-1);
        R[id]= (i==n? 0: id+1);
        U[id]=D[id]=id;
        S[i]=0;
    }
    // fix header circularity
    L[0]=n; R[0]= (n==0?0:1); if(n>0){L[1]=0; R[n]=0;}
}
static void add_row(int *cols,int k,int rowid){
    int first=-1,prev=-1;
    for(int j=0;j<k;j++){
        int c=cols[j];
        int id=newnode();
        COL[id]=c; ROW[id]=rowid;
        // insert into column c
        int h=c; // header node index == c (since header for column i is node i)
        U[id]=U[h]; D[id]=h; D[U[h]]=id; U[h]=id; S[c]++;
        if(first<0){first=prev=id;}
        else { R[prev]=id; L[id]=prev; prev=id; }
    }
    R[prev]=first; L[first]=prev;
}
static void cover(int c){
    int h=c;
    R[L[h]]=R[h]; L[R[h]]=L[h];
    for(int i=D[h];i!=h;i=D[i]) for(int j=R[i];j!=i;j=R[j]){ U[D[j]]=U[j]; D[U[j]]=D[j]; S[COL[j]]--; }
}
static void uncover(int c){
    int h=c;
    for(int i=U[h];i!=h;i=U[i]) for(int j=L[i];j!=i;j=L[j]){ S[COL[j]]++; U[D[j]]=j; D[U[j]]=j; }
    R[L[h]]=h; L[R[h]]=h;
}
static int solve(){
    if(R[0]==0){ found=1; return 1; }
    if(nodelimit && nodes>nodelimit) return 0;
    // choose column with min S
    int bestc=-1,bests=1<<30;
    for(int c=R[0];c!=0;c=R[c]) if(S[c]<bests){bests=S[c];bestc=c; if(bests==0)break;}
    if(bests==0) return 0;
    nodes++;
    cover(bestc);
    for(int r=D[bestc];r!=bestc;r=D[r]){
        solrows[nsol++]=ROW[r];
        for(int j=R[r];j!=r;j=R[j]) cover(COL[j]);
        if(solve()) return 1;
        for(int j=L[r];j!=r;j=L[j]) uncover(COL[j]);
        nsol--;
    }
    uncover(bestc);
    return 0;
}

static int plc[MAXROWS][7];
static int ori[8][7][2]; static int no=0;

int main(int argc,char**argv){
    M=atoi(argv[1]); Nn=atoi(argv[2]);
    double tl = argc>3? atof(argv[3]):5.0;
    int cells=M*Nn;
    if(cells%7){ printf("NOTMULT\n"); return 0; }
    // orientations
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
    // build rows: columns 0..cells-1 are cells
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
    nodelimit = (long long)(tl*3000000.0);
    int r=solve();
    if(r){ printf("TILE %d %d YES rows=%d nodes=%lld\n",M,Nn,nsol,nodes); 
        FILE*f=fopen("/work/tile.txt","w");
        for(int i=0;i<nsol;i++){ for(int j=0;j<7;j++) fprintf(f,"%d %d ",plc[solrows[i]][j]%M, plc[solrows[i]][j]/M); fprintf(f,"\n"); }
        fclose(f);
    } else printf("TILE %d %d NO nodes=%lld\n",M,Nn,nodes);
    return 0;
}
