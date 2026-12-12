#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* Exact cover: tile a region (W x H minus blocked cells) with copies of heptomino.
   Usage: dlx W H  then lines "x y" for blocked cells, or blocked given via mask file.
   Simpler: args: W H nblock x1 y1 ... */
#define MAXC 2500
#define MAXR 40000
#define MAXN (MAXR*8+MAXC+10)

static int W,H;
static int ncell;
static int cellid[64][64];
static int cellx[MAXC],celly[MAXC];

int shapes[8][7][2]; int nsh=0;
static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};

int L[MAXN],R[MAXN],U[MAXN],D[MAXN],C[MAXN],SZ[MAXC],COL[MAXN];
int ncols,nodes;
int rowid[MAXN];
int solrows[MAXR]; int nsol=0;
int rowcells[MAXR][7];
int nrows=0;

void genshapes(){
    int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
    for(int r=0;r<4;r++){
        for(int i=0;i<7;i++){int a=cur[i][0],b=cur[i][1];cur[i][0]=b;cur[i][1]=-a;}
        for(int refl=0;refl<2;refl++){
            int t[7][2];
            for(int i=0;i<7;i++){t[i][0]=refl?-cur[i][0]:cur[i][0];t[i][1]=cur[i][1];}
            int mx=100,my=100; for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
            int u[7][2]; for(int i=0;i<7;i++){u[i][0]=t[i][0]-mx;u[i][1]=t[i][1]-my;}
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(u[j][0]<u[i][0]||(u[j][0]==u[i][0]&&u[j][1]<u[i][1])){int a=u[i][0],b=u[i][1];u[i][0]=u[j][0];u[i][1]=u[j][1];u[j][0]=a;u[j][1]=b;}
            int dup=0;
            for(int s=0;s<nsh;s++){int eq=1;for(int i=0;i<7;i++)if(shapes[s][i][0]!=u[i][0]||shapes[s][i][1]!=u[i][1]){eq=0;break;} if(eq){dup=1;break;}}
            if(!dup){for(int i=0;i<7;i++){shapes[nsh][i][0]=u[i][0];shapes[nsh][i][1]=u[i][1];}nsh++;}
        }
    }
}

void initdlx(int ncols_){
    ncols=ncols_;
    for(int i=0;i<=ncols;i++){ L[i]=i-1;R[i]=i+1;U[i]=i;D[i]=i;SZ[i]=0;C[i]=i;}
    L[0]=ncols;R[ncols]=0;nodes=ncols+1;
}
void addrow(int cols[7]){
    int first=nodes;
    for(int i=0;i<7;i++){
        int c=cols[i]+1;
        int n=nodes++;
        COL[n]=c; rowid[n]=nrows;
        U[n]=U[c]; D[n]=c; D[U[c]]=n; U[c]=n; SZ[c]++;
        if(i==0){L[n]=n;R[n]=n;first=n;}
        else { L[n]=L[first]; R[n]=first; R[L[first]]=n; L[first]=n; }
    }
    nrows++;
}
void cover(int c){
    L[R[c]]=L[c]; R[L[c]]=R[c];
    for(int i=D[c];i!=c;i=D[i]) for(int j=R[i];j!=i;j=R[j]){
        U[D[j]]=U[j]; D[U[j]]=D[j]; SZ[COL[j]]--;
    }
}
void uncover(int c){
    for(int i=U[c];i!=c;i=U[i]) for(int j=L[i];j!=i;j=L[j]){
        U[D[j]]=j; D[U[j]]=j; SZ[COL[j]]++;
    }
    L[R[c]]=c; R[L[c]]=c;
}
long long nodes_explored=0, nodelimit=0;
int choosecol(){
    int best=-1,bestv=1<<30;
    for(int c=R[0];c!=0;c=R[c]) if(SZ[c]<bestv){bestv=SZ[c];best=c;if(bestv<=1)break;}
    return best;
}
int search(){
    nodes_explored++;
    if(nodelimit && nodes_explored>nodelimit) return 0;
    if(R[0]==0) return 1;
    int c=choosecol();
    if(c<0||SZ[c]==0) return 0;
    cover(c);
    for(int r=D[c];r!=c;r=D[r]){
        solrows[nsol++]=rowid[r];
        for(int j=R[r];j!=r;j=R[j]) cover(COL[j]);
        if(search()) return 1;
        for(int j=L[r];j!=r;j=L[j]) uncover(COL[j]);
        nsol--;
    }
    uncover(c);
    return 0;
}

int main(int argc,char**argv){
    if(argc<3){fprintf(stderr,"usage: %s W H [nblock x y ...]\n",argv[0]);return 1;}
    W=atoi(argv[1]);H=atoi(argv[2]);
    int nb=argc>3?atoi(argv[3]):0;
    int blocked[64][64]; memset(blocked,0,sizeof(blocked));
    for(int i=0;i<nb;i++){int x=atoi(argv[4+2*i]),y=atoi(argv[5+2*i]);blocked[x][y]=1;}
    if(argc>4+2*nb) nodelimit=atoll(argv[4+2*nb]);
    genshapes();
    ncell=0;
    for(int y=0;y<H;y++)for(int x=0;x<W;x++){ if(!blocked[x][y]){cellid[x][y]=ncell;cellx[ncell]=x;celly[ncell]=y;ncell++;} else cellid[x][y]=-1;}
    if(ncell%7){printf("NO area %d\n",ncell);return 0;}
    initdlx(ncell);
    for(int s=0;s<nsh;s++){
        int w=0,h=0; for(int i=0;i<7;i++){if(shapes[s][i][0]>w)w=shapes[s][i][0];if(shapes[s][i][1]>h)h=shapes[s][i][1];}
        for(int ox=0;ox+w<W;ox++)for(int oy=0;oy+h<H;oy++){
            int cols[7],ok=1;
            for(int i=0;i<7;i++){int x=ox+shapes[s][i][0],y=oy+shapes[s][i][1]; int id=cellid[x][y]; if(id<0){ok=0;break;} cols[i]=id;}
            if(ok){ for(int i=0;i<7;i++)rowcells[nrows][i]=cols[i]; addrow(cols);}
        }
    }
    clock_t t0=clock();
    int ok=search();
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(ok){
        printf("OK %d pieces %.2fs nodes=%lld\n",nsol,el,nodes_explored);
        FILE*f=fopen("/work/tile_out.txt","w");
        for(int k=0;k<nsol;k++){int r=solrows[k];for(int i=0;i<7;i++){int id=rowcells[r][i];fprintf(f,"%d %d",cellx[id],celly[id]);if(i<6)fputc(' ',f);}fputc('\n',f);}
        fclose(f);
    } else printf("NO %.2fs nodes=%lld\n",el,nodes_explored);
    return 0;
}
