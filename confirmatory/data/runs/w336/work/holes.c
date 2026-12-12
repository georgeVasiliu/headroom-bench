#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* Exact cover with up to K holes (K=4) using secondary columns. */
#define MAXN 400000
#define MAXC 3000
#define MAXR 40000

static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};
int shapes[8][7][2]; int nsh=0;

int L[MAXN],R[MAXN],U[MAXN],D[MAXN],C[MAXN],SZ[MAXC],COL[MAXN];
int ncols,nodes;
int rowid[MAXN];
int solrows[MAXR]; int nsol=0;
int rowcells[MAXR][7]; int nrows=0;

static int N=47, NC;
static int K=4;
static int nprim;

static unsigned long long rs=12345;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }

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
void initdlx(int nc){
    ncols=nc;
    for(int i=0;i<=ncols;i++){ L[i]=i-1;R[i]=i+1;U[i]=i;D[i]=i;SZ[i]=0;C[i]=i;}
    L[0]=ncols;R[ncols]=0;nodes=ncols+1;
}
void addrow(int*cols,int len){
    int first=-1;
    for(int i=0;i<len;i++){
        int c=cols[i]+1;
        int n=nodes++;
        COL[n]=c; rowid[n]=nrows;
        U[n]=U[c]; D[n]=c; D[U[c]]=n; U[c]=n; SZ[c]++;
        if(i==0){L[n]=n;R[n]=n;first=n;}
        else { L[n]=L[first]; R[n]=first; R[L[first]]=n; L[first]=n; }
    }
    nrows++;
}
int prim_uncov;
void cover(int c){
    L[R[c]]=L[c]; R[L[c]]=R[c];
    if(c<=nprim) prim_uncov--;
    for(int i=D[c];i!=c;i=D[i]) for(int j=R[i];j!=i;j=R[j]){
        U[D[j]]=U[j]; D[U[j]]=D[j]; SZ[COL[j]]--;
    }
}
void uncover(int c){
    for(int i=U[c];i!=c;i=U[i]) for(int j=L[i];j!=i;j=L[j]){
        U[D[j]]=j; D[U[j]]=j; SZ[COL[j]]++;
    }
    if(c<=nprim) prim_uncov++;
    L[R[c]]=c; R[L[c]]=c;
}
long long nodes_explored=0, nodelimit=0;
int choosecol(){
    int best=-1,bestv=1<<30;
    int cnt=0;
    for(int c=R[0];c!=0;c=R[c]) if(c<=nprim){
        if(SZ[c]<bestv){bestv=SZ[c];best=c;cnt=1;}
        else if(SZ[c]==bestv){cnt++; if(rndi(cnt)==0)best=c;}
        if(bestv==0)break;
    }
    return best;
}
int search(){
    nodes_explored++;
    if(nodelimit && nodes_explored>nodelimit) return 0;
    if(prim_uncov==0) return 1;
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
    if(argc>1) N=atoi(argv[1]);
    if(argc>2) K=atoi(argv[2]);
    if(argc>3) nodelimit=atoll(argv[3]);
    if(argc>4) rs=strtoull(argv[4],0,10)*2654435761ULL+88172645463325252ULL;
    NC=N*N; nprim=NC;
    genshapes();
    initdlx(NC+K);
    /* piece rows */
    for(int s=0;s<nsh;s++){
        int w=0,h=0; for(int i=0;i<7;i++){if(shapes[s][i][0]>w)w=shapes[s][i][0];if(shapes[s][i][1]>h)h=shapes[s][i][1];}
        for(int ox=0;ox+w<N;ox++)for(int oy=0;oy+h<N;oy++){
            int cols[7];
            for(int i=0;i<7;i++) cols[i]=(oy+shapes[s][i][1])*N+(ox+shapes[s][i][0]);
            for(int i=0;i<7;i++)rowcells[nrows][i]=cols[i];
            addrow(cols,7);
        }
    }
    int npiece=nrows;
    /* hole rows */
    for(int k=0;k<K;k++) for(int c=0;c<NC;c++){
        int cols[2]; cols[0]=c; cols[1]=NC+k;
        rowcells[nrows][0]=c; rowcells[nrows][1]=-1;
        addrow(cols,2);
    }
    prim_uncov=NC;
    clock_t t0=clock();
    int ok=search();
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(ok){
        printf("OK pieces=%d holes=%d %.2fs nodes=%lld\n",nsol-K,K,el,nodes_explored);
        FILE*f=fopen("/work/holes_out.txt","w");
        for(int k=0;k<nsol;k++){
            int r=solrows[k];
            if(r<npiece){for(int i=0;i<7;i++){int id=rowcells[r][i];fprintf(f,"%d %d",id%N,id/N);if(i<6)fputc(' ',f);}fputc('\n',f);}
        }
        fclose(f);
    } else printf("NO %.2fs nodes=%lld\n",el,nodes_explored);
    return 0;
}
