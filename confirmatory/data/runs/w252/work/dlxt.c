#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int W=47,H=47,NC;
int shapes[8][7][2] = {
{{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}},
{{0,0},{0,1},{0,2},{0,3},{1,2},{2,2},{2,3}},
{{0,0},{0,1},{1,1},{2,0},{2,1},{2,2},{2,3}},
{{0,0},{0,2},{1,0},{1,1},{1,2},{2,0},{3,0}},
{{0,0},{0,2},{1,0},{1,1},{1,2},{2,2},{3,2}},
{{0,0},{1,0},{2,0},{2,1},{2,2},{3,0},{3,2}},
{{0,2},{0,3},{1,2},{2,0},{2,1},{2,2},{2,3}},
{{0,2},{1,2},{2,0},{2,1},{2,2},{3,0},{3,2}}
};
#define MAXN 400000
int sz[MAXN],L[MAXN],R[MAXN],U[MAXN],D[MAXN],colof[MAXN],rowid[MAXN];
int nnodes=0;
int root;
int *cellcol;
int npl=0; int plcell[20000][7];
int maxholes=4;
long long nodes=0; double tlimit; int timeout=0;
int chosen[20000]; int nchosen=0; int bestn=-1; int bestsol[400][7]; int bestholes=0;
int holesused=0; int uncovered;
int *colstack; int sp=0;

int newnode(){ return nnodes++; }
void init(int ncols){
    nnodes=0;
    root=newnode();
    cellcol=malloc(sizeof(int)*ncols);
    for(int c=0;c<ncols;c++){
        int h=newnode(); cellcol[c]=h;
        sz[h]=0; colof[h]=h;
        L[h]= (c==0)? root : cellcol[c-1];
        R[L[h]]=h;
        U[h]=D[h]=h;
        rowid[h]=-1;
    }
    R[cellcol[ncols-1]]=root; L[root]=cellcol[ncols-1];
    // U/D of root not needed
}
int insertrow(int *cells,int k,int rid){
    int first=-1,prev=-1;
    for(int i=0;i<k;i++){
        int c=cellcol[cells[i]];
        int n=newnode();
        colof[n]=c; rowid[n]=rid;
        // append to column c bottom
        U[n]=U[c]; D[n]=c; D[U[c]]=n; U[c]=n;
        sz[c]++;
        if(first<0){ first=n; prev=n; L[n]=n; R[n]=n; }
        else { L[n]=prev; R[prev]=n; R[n]=first; L[first]=n; prev=n; }
    }
    return first;
}
void cover(int c){
    L[R[c]]=L[c]; R[L[c]]=R[c];
    for(int i=D[c];i!=c;i=D[i]) for(int j=R[i];j!=i;j=R[j]){ U[D[j]]=U[j]; D[U[j]]=D[j]; sz[colof[j]]--; }
}
void uncover(int c){
    for(int i=U[c];i!=c;i=U[i]) for(int j=L[i];j!=i;j=L[j]){ sz[colof[j]]++; U[D[j]]=j; D[U[j]]=j; }
    L[R[c]]=c; R[L[c]]=c;
}
int choosecol(){
    int best=-1,bs=1<<30;
    for(int c=R[root];c!=root;c=R[c]){ if(sz[c]<bs){ bs=sz[c]; best=c; if(bs<=1) break; } }
    return best;
}
int search(){
    nodes++;
    if((nodes&2047)==0){ if((double)clock()/CLOCKS_PER_SEC>tlimit){timeout=1;return 0;} }
    if(R[root]==root){
        if(nchosen>bestn){ bestn=nchosen; bestholes=holesused;
            for(int i=0;i<nchosen;i++){ for(int k=0;k<7;k++) bestsol[i][k]=plcell[chosen[i]][k]; } }
        return 1;
    }
    if((uncovered-(maxholes-holesused))%7!=0) return 0;
    int c=choosecol();
    if(c<0) return 0;
    // rows
    int nrows=0; int rows[600];
    for(int i=D[c];i!=c;i=D[i]) rows[nrows++]=i;
    // placements first, hole row last (hole rows have rowid -1)
    for(int pass=0;pass<2;pass++){
        for(int t=0;t<nrows;t++){
            int i=rows[t];
            int ishole = (rowid[i]<0);
            if((pass==0)==ishole) continue;
            if(ishole && holesused>=maxholes) continue;
            cover(c);
            for(int j=R[i];j!=i;j=R[j]) cover(colof[j]);
            if(ishole){ holesused++; uncovered--; }
            else { chosen[nchosen++]=rowid[i]; uncovered-=7; }
            int r=search();
            if(r) return 1;
            if(!ishole) nchosen--; else holesused--;
            uncovered += ishole?1:7;
            for(int j=L[i];j!=i;j=L[j]) uncover(colof[j]);
            uncover(c);
            if(timeout) return 0;
        }
    }
    return 0;
}
int main(int argc,char**argv){
    W=atoi(argv[1]); H=atoi(argv[2]);
    tlimit=argc>3?atof(argv[3]):10.0;
    if(argc>4) maxholes=atoi(argv[4]);
    NC=W*H;
    init(NC);
    for(int s=0;s<8;s++) for(int dx=0;dx<W;dx++) for(int dy=0;dy<H;dy++){
        int ok=1,cells[7];
        for(int k=0;k<7;k++){ int x=((shapes[s][k][0]+dx)%W+W)%W,y=((shapes[s][k][1]+dy)%H+H)%H; cells[k]=y*W+x; } for(int a=0;a<7;a++) for(int b=a+1;b<7;b++) if(cells[a]==cells[b]) ok=0;
        if(!ok) continue;
        for(int k=0;k<7;k++) plcell[npl][k]=cells[k];
        insertrow(cells,7,npl); npl++;
    }
    // hole rows
    for(int c=0;c<NC;c++){ int one[1]={c}; insertrow(one,1,-1); }
    uncovered=NC;
    int r=search();
    printf("W=%d H=%d res=%d bestn=%d bestholes=%d nodes=%lld timeout=%d\n",W,H,r,bestn,bestholes,nodes,timeout);
    if(bestn>0){
        char fn[64]; sprintf(fn,"sol_%dx%d_%d.txt",W,H,maxholes);
        FILE*f=fopen(fn,"w");
        for(int i=0;i<bestn;i++){ for(int k=0;k<7;k++) fprintf(f,"%d %d ",bestsol[i][k]%W,bestsol[i][k]/W); fprintf(f,"\n"); }
        fclose(f);
    }
    return 0;
}
