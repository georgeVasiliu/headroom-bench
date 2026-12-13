#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define CELLS (N*N)
#define NP 7

static int base[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int orient[8][7][2];
static int norient=0;

static int ncols, nrows;
static int *L,*R,*U,*D,*C,*SZ;
static long nodes, maxnodes;
static int stackrows[400];
static int solrows[400];
static int nsol=0, found=0;
static int empties_used=0;

static int pl[20000][7];

static void norm(int p[7][2]) {
    int mx=1000,my=1000;
    for(int i=0;i<7;i++){ if(p[i][0]<mx)mx=p[i][0]; if(p[i][1]<my)my=p[i][1]; }
    for(int i=0;i<7;i++){ p[i][0]-=mx; p[i][1]-=my; }
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
        if(p[j][0]<p[i][0] || (p[j][0]==p[i][0] && p[j][1]<p[i][1])){
            int a=p[i][0],b=p[i][1]; p[i][0]=p[j][0]; p[i][1]=p[j][1]; p[j][0]=a; p[j][1]=b;
        }
    }
}
static int same(int a[7][2], int b[7][2]){
    for(int i=0;i<7;i++) if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1]) return 0;
    return 1;
}
static void genorients(){
    int cur[7][2], tmp[7][2];
    memcpy(cur, base, sizeof(cur));
    for(int r=0;r<4;r++){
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
static int cellid(int x,int y){ return 1 + x*N + y; }

static int rowbuf[20000];

static void cover(int c){
    L[R[c]]=L[c]; R[L[c]]=R[c];
    for(int i=D[c]; i!=c; i=D[i])
        for(int j=R[i]; j!=i; j=R[j]){
            U[D[j]]=U[j]; D[U[j]]=D[j]; SZ[C[j]]--;
        }
}
static void uncover(int c){
    for(int i=U[c]; i!=c; i=U[i])
        for(int j=L[i]; j!=i; j=L[j]){
            SZ[C[j]]++; D[U[j]]=j; U[D[j]]=j;
        }
    L[R[c]]=c; R[L[c]]=c;
}

/* returns 1 found, 0 fail, -1 node limit */
static int search(int empties_left, int depth){
    if(++nodes > maxnodes) return -1;
    if(R[0]==0){ /* all columns removed */
        found=1; nsol=depth; memcpy(solrows, stackrows, depth*sizeof(int)); return 1;
    }
    int c=-1, mn=1<<30;
    for(int j=R[0]; j!=0; j=R[j]){
        if(SZ[j]<mn){ mn=SZ[j]; c=j; if(mn==0) break; }
    }
    if(mn==0){
        if(empties_left==0) return 0;
        cover(c);
        empties_used++;
        int r=search(empties_left-1, depth);
        empties_used--;
        uncover(c);
        return r;
    }
    /* gather rows */
    int cnt=0;
    for(int i=D[c]; i!=c; i=D[i]) rowbuf[cnt++]=i;
    /* shuffle */
    for(int i=cnt-1;i>0;i--){ int j=rand()%(i+1); int t=rowbuf[i]; rowbuf[i]=rowbuf[j]; rowbuf[j]=t; }
    cover(c);
    for(int k=0;k<cnt;k++){
        int i=rowbuf[k];
        stackrows[depth]=i;
        for(int j=R[i]; j!=i; j=R[j]) cover(C[j]);
        int r=search(empties_left, depth+1);
        for(int j=L[i]; j!=i; j=L[j]) uncover(C[j]);
        if(r!=0) { uncover(c); return r; }
    }
    uncover(c);
    return 0;
}

int main(int argc,char**argv){
    int empties = argc>1? atoi(argv[1]):4;
    double tlimit = argc>2? atof(argv[2]):10.0;
    unsigned seed = argc>3? (unsigned)atoi(argv[3]):12345u;
    genorients();
    int maxpl=0;
    for(int o=0;o<norient;o++){
        int mx=0,my=0;
        for(int i=0;i<7;i++){ if(orient[o][i][0]>mx)mx=orient[o][i][0]; if(orient[o][i][1]>my)my=orient[o][i][1]; }
        for(int dx=0;dx+mx<N;dx++) for(int dy=0;dy+my<N;dy++){
            for(int i=0;i<7;i++) pl[maxpl][i]=cellid(dx+orient[o][i][0], dy+orient[o][i][1]);
            maxpl++;
        }
    }
    fprintf(stderr,"orients=%d placements=%d\n",norient,maxpl);
    nrows=maxpl; ncols=CELLS;
    int nn = ncols + 1 + nrows*NP + 10;
    L=malloc(nn*sizeof(int)); R=malloc(nn*sizeof(int)); U=malloc(nn*sizeof(int)); D=malloc(nn*sizeof(int)); C=malloc(nn*sizeof(int)); SZ=malloc(nn*sizeof(int));
    for(int j=0;j<=ncols;j++){ L[j]= j==0?ncols:j-1; R[j]= j==ncols?0:j+1; U[j]=j; D[j]=j; C[j]=j; SZ[j]=0; }
    int next=ncols+1;
    for(int r=0;r<nrows;r++){
        int first=next;
        for(int i=0;i<NP;i++){
            int id=next++; int col=pl[r][i];
            C[id]=col;
            U[id]=U[col]; D[id]=col; D[U[col]]=id; U[col]=id; SZ[col]++;
            if(i==0){ L[id]=id; R[id]=id; }
            else { L[id]=L[first]; R[id]=first; R[L[first]]=id; L[first]=id; }
        }
    }
    double t0=(double)clock()/CLOCKS_PER_SEC;
    long totalnodes=0;
    for(int attempt=0; ; attempt++){
        double el=(double)clock()/CLOCKS_PER_SEC - t0;
        if(el>tlimit) break;
        seed = seed*1103515245u + 12345u; srand(seed);
        nodes=0; maxnodes = 500 + (long)attempt*200;
        int r = search(empties,0);
        totalnodes+=nodes;
        if(r==1){
            fprintf(stderr,"FOUND attempt=%d nodes=%ld total=%ld time=%.2f\n",attempt,nodes,totalnodes,(double)clock()/CLOCKS_PER_SEC-t0);
            // write solution
            FILE*f=fopen("sol.txt","w");
            int used=0;
            for(int k=0;k<nsol;k++){
                int i=solrows[k];
                // row index: derive from node id: node ids ncols+1 + r*7 ... find r
                int rid=(i-(ncols+1))/NP;
                for(int t=0;t<NP;t++){
                    int cid=pl[rid][t];
                    int cell=cid-1; int x=cell/N, y=cell%N;
                    fprintf(f,"%d %d ",x,y);
                }
                fprintf(f,"\n");
                used++;
            }
            fclose(f);
            fprintf(stderr,"pieces=%d\n",used);
            return 0;
        }
    }
    fprintf(stderr,"NOT FOUND total nodes=%ld time=%.2f\n",totalnodes,(double)clock()/CLOCKS_PER_SEC-t0);
    return 1;
}
