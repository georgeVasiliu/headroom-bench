#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

int W,H,NCELL,NP,NR;
int *rowcells; // NR x 7
int *rowstart;
// DLX
int *L,*R,*U,*D,*C,*S,*rowid;
int ncol,nnode;
int solrows[2000],nsol;
double deadline;

static int shapes[8][7][2];
static int nshapes;

void buildshapes(void){
    int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cur[7][2],tmp[7][2];
    for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
    int seen[8][7][2]; int ns=0;
    for(int r=0;r<4;r++){
        for(int refl=0;refl<2;refl++){
            // tmp = cur rotated r times, then maybe reflect
            int a[7][2];
            for(int i=0;i<7;i++){a[i][0]=cur[i][0];a[i][1]=cur[i][1];}
            if(refl) for(int i=0;i<7;i++) a[i][0]=-a[i][0];
            // normalize
            int mx=a[0][0],my=a[0][1];
            for(int i=1;i<7;i++){if(a[i][0]<mx)mx=a[i][0]; if(a[i][1]<my)my=a[i][1];}
            for(int i=0;i<7;i++){a[i][0]-=mx;a[i][1]-=my;}
            // sort
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
                if(a[j][0]<a[i][0]||(a[j][0]==a[i][0]&&a[j][1]<a[i][1])){int t0=a[i][0],t1=a[i][1];a[i][0]=a[j][0];a[i][1]=a[j][1];a[j][0]=t0;a[j][1]=t1;}
            }
            int dup=0;
            for(int s=0;s<ns;s++){
                int same=1;
                for(int i=0;i<7;i++) if(seen[s][i][0]!=a[i][0]||seen[s][i][1]!=a[i][1]) same=0;
                if(same){dup=1;break;}
            }
            if(!dup){ for(int i=0;i<7;i++){seen[ns][i][0]=a[i][0];seen[ns][i][1]=a[i][1];} ns++; }
        }
        // rotate cur by 90: (x,y)->(y,-x)
        for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1]; tmp[i][0]=y; tmp[i][1]=-x;}
        for(int i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
    }
    nshapes=ns;
    printf("nshapes=%d\n",ns);
    for(int s=0;s<ns;s++)for(int i=0;i<7;i++){shapes[s][i][0]=seen[s][i][0];shapes[s][i][1]=seen[s][i][1];}
}

int genplacements(void){
    int cap=W*H*8+10;
    rowcells=malloc(sizeof(int)*7*cap);
    int nr=0;
    for(int s=0;s<nshapes;s++){
        int mw=0,mh=0;
        for(int i=0;i<7;i++){if(shapes[s][i][0]>mw)mw=shapes[s][i][0]; if(shapes[s][i][1]>mh)mh=shapes[s][i][1];}
        for(int dy=0;dy+mh<H;dy++)for(int dx=0;dx+mw<W;dx++){
            int *p=rowcells+7*nr;
            for(int i=0;i<7;i++) p[i]=(shapes[s][i][1]+dy)*W+shapes[s][i][0]+dx;
            nr++;
        }
    }
    NR=nr; NCELL=W*H;
    return nr;
}

void init_dlx(void){
    int maxnodes=NCELL+NR*7+20;
    L=malloc(sizeof(int)*maxnodes);R=malloc(sizeof(int)*maxnodes);
    U=malloc(sizeof(int)*maxnodes);D=malloc(sizeof(int)*maxnodes);
    C=malloc(sizeof(int)*maxnodes);S=malloc(sizeof(int)*maxnodes);rowid=malloc(sizeof(int)*maxnodes);
    ncol=NCELL; nnode=NCELL+2;
    for(int i=0;i<=ncol;i++){L[i]=i-1;R[i]=i+1;U[i]=i;D[i]=i;C[i]=i;S[i]=0;rowid[i]=-1;}
    L[0]=ncol;R[ncol]=0;
    for(int r=0;r<NR;r++){
        int first=-1,prev=-1;
        for(int k=0;k<7;k++){
            int col=rowcells[7*r+k]+1;
            int node=nnode++;
            C[node]=col; rowid[node]=r;
            // insert at bottom of col
            D[U[col]]=node; U[node]=U[col]; D[node]=col; U[col]=node;
            S[col]++;
            if(first<0){first=node;prev=node;L[node]=node;R[node]=node;}
            else {R[prev]=node;L[node]=prev;R[node]=first;L[first]=node;prev=node;}
        }
    }
}

int best;
int maxpieces;
int nplace;
int placeidx[2000];

// search: exact cover all cells
int solve_exact(int depth){
    if(R[0]==0){nsol=depth;return 1;}
    if(clock()/CLOCKS_PER_SEC > deadline) return -1;
    // pick col with min S
    int bestc=-1,bests=1e9;
    for(int c=R[0];c!=0;c=R[c]){ if(S[c]<bests){bests=S[c];bestc=c; if(bests<=1)break;} }
    if(bests==0) return 0;
    int c=bestc;
    if(depth>NCELL){printf("BAD depth %d\n",depth);exit(1);}
    // cover col
    R[L[c]]=R[c];L[R[c]]=L[c];
    for(int rn=D[c];rn!=c;rn=D[rn]){
        solrows[depth]=rowid[rn];
        for(int j=R[rn];j!=rn;j=R[j]){
            int cc=C[j];
            U[D[j]]=U[j];D[U[j]]=D[j];S[cc]--;
            R[L[cc]]=R[cc];L[R[cc]]=L[cc];
        }
        int res=solve_exact(depth+1);
        if(res!=0) return res;
        for(int j=L[rn];j!=rn;j=L[j]){
            int cc=C[j];
            R[L[cc]]=cc;L[R[cc]]=cc;S[cc]++;
            U[D[j]]=j;D[U[j]]=j;
        }
    }
    R[L[c]]=c;L[R[c]]=c;
    return 0;
}

int main(int argc,char**argv){
    W=atoi(argv[1]);H=atoi(argv[2]);
    deadline=argc>3?atof(argv[3]):5.0;
    buildshapes();
    genplacements();
    init_dlx();
    int res=solve_exact(0);
    if(res==1) printf("%dx%d TILED with %d pieces\n",W,H,nsol);
    else if(res==-1) printf("%dx%d TIMEOUT\n",W,H);
    else printf("%dx%d NONE\n",W,H);
    return 0;
}
