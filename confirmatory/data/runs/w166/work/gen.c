#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define CELLS (N*N)

static int base[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};

int ncols, nrows;
int *L,*R,*U,*D,*C,*SZ;
int maxnodes;
long nodes;
int stackrows[400];
int solrows[400];
int nsol=0;
int found=0;

int orient[8][7][2];
int norient=0;

static void norm(int p[7][2]) {
    int mx=1000,my=1000;
    for(int i=0;i<7;i++){ if(p[i][0]<mx)mx=p[i][0]; if(p[i][1]<my)my=p[i][1]; }
    for(int i=0;i<7;i++){ p[i][0]-=mx; p[i][1]-=my; }
    // sort
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
        if(p[j][0]<p[i][0] || (p[j][0]==p[i][0] && p[j][1]<p[i][1])){
            int a=p[i][0],b=p[i][1]; p[i][0]=p[j][0]; p[i][1]=p[j][1]; p[j][0]=a; p[j][1]=b;
        }
    }
}

int same(int a[7][2], int b[7][2]){
    for(int i=0;i<7;i++) if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1]) return 0;
    return 1;
}

void genorients(){
    int cur[7][2], tmp[7][2];
    memcpy(cur, base, sizeof(cur));
    for(int r=0;r<4;r++){
        // rotate cur
        int nx[7][2];
        for(int i=0;i<7;i++){ nx[i][0]=cur[i][1]; nx[i][1]=-cur[i][0]; }
        memcpy(cur,nx,sizeof(cur));
        for(int refl=0;refl<2;refl++){
            for(int i=0;i<7;i++){ tmp[i][0]= refl? -cur[i][0]:cur[i][0]; tmp[i][1]=cur[i][1]; }
            norm(tmp);
            int dup=0;
            for(int k=0;k<norient;k++) if(same(orient[k],tmp)) dup=1;
            if(!dup){ memcpy(orient[norient],tmp,sizeof(tmp)); norient++; }
        }
    }
}

int cellid(int x,int y){ return 1 + x*N + y; }

int main(int argc,char**argv){
    int empties = argc>1? atoi(argv[1]):4;
    double tlimit = argc>2? atof(argv[2]):10.0;
    genorients();
    // build placements
    int maxpl=0;
    int pl[20000][7];
    for(int o=0;o<norient;o++){
        int mx=0,my=0;
        for(int i=0;i<7;i++){ if(orient[o][i][0]>mx)mx=orient[o][i][0]; if(orient[o][i][1]>my)my=orient[o][i][1]; }
        for(int dx=0;dx+mx<N;dx++) for(int dy=0;dy+my<N;dy++){
            for(int i=0;i<7;i++) pl[maxpl][i]=cellid(dx+orient[o][i][0], dy+orient[o][i][1]);
            maxpl++;
        }
    }
    fprintf(stderr,"orients=%d placements=%d\n",norient,maxpl);
    nrows=maxpl;
    ncols=CELLS;
    int nn = ncols + 1 + nrows*7 + 10;
    L=calloc(nn,sizeof(int)); R=calloc(nn,sizeof(int)); U=calloc(nn,sizeof(int)); D=calloc(nn,sizeof(int)); C=calloc(nn,sizeof(int)); SZ=calloc(nn,sizeof(int));
    // root=0, columns 1..ncols
    for(int j=0;j<=ncols;j++){ L[j]= j==0?ncols:j-1; R[j]= j==ncols?0:j+1; U[j]=j; D[j]=j; C[j]=j; SZ[j]=0; }
    int next = ncols+1;
    for(int r=0;r<nrows;r++){
        int first=next;
        for(int i=0;i<7;i++){
            int id=next++; int col=pl[r][i];
            C[id]=col;
            // insert into column
            U[id]=U[col]; D[id]=col; D[U[col]]=id; U[col]=id; SZ[col]++;
            // link horizontally
            if(i==0){ L[id]=id; R[id]=id; }
            else { L[id]=L[first]; R[id]=first; R[L[first]]=id; L[first]=id; }
        }
    }
    // search
    // randomization
    unsigned seed = 12345;
    int timeup=0;
    double t0=(double)clock()/CLOCKS_PER_SEC;
    int bestfound=0;

    // iterative deepening on nodes per attempt with restarts
    for(int attempt=0; attempt<100000 && !found; attempt++){
        seed = seed*1103515245u + 12345u; srand(seed);
        nodes=0; maxnodes = 200 + attempt*50;
        // dfs
        // simple recursive via explicit function
        // we implement inline with recursion using a nested function? use a global function instead.
        // placeholder
        break;
    }
    return 0;
}
