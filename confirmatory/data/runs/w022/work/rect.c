#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef unsigned long long u64;
static int W,H;
static u64 rows[64];
static long long nodes, nodeLimit;
static int found;

static int S[8][7][2];
static int nS;

static void buildShapes(void){
    int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int seen[8][7][2]; int ns=0;
    int cur[7][2]; memcpy(cur,P,sizeof(P));
    for(int t=0;t<4;t++){
        int nx[7][2];
        for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}
        memcpy(cur,nx,sizeof(nx));
        for(int refl=0;refl<2;refl++){
            int c2[7][2];
            for(int i=0;i<7;i++){c2[i][0]= refl? -cur[i][0] : cur[i][0]; c2[i][1]=cur[i][1];}
            int mx=100,my=100;
            for(int i=0;i<7;i++){if(c2[i][0]<mx)mx=c2[i][0]; if(c2[i][1]<my)my=c2[i][1];}
            int cand[7][2];
            for(int i=0;i<7;i++){cand[i][0]=c2[i][0]-mx;cand[i][1]=c2[i][1]-my;}
            /* sort */
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
                if(cand[j][0]<cand[i][0]||(cand[j][0]==cand[i][0]&&cand[j][1]<cand[i][1])){
                    int a=cand[i][0],b=cand[i][1];cand[i][0]=cand[j][0];cand[i][1]=cand[j][1];cand[j][0]=a;cand[j][1]=b;}
            }
            int dup=0;
            for(int s=0;s<ns;s++){int eq=1;for(int i=0;i<7;i++)if(seen[s][i][0]!=cand[i][0]||seen[s][i][1]!=cand[i][1]){eq=0;break;}if(eq){dup=1;break;}}
            if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=cand[i][0];seen[ns][i][1]=cand[i][1];}ns++;}
        }
    }
    nS=ns;
    for(int s=0;s<ns;s++)for(int i=0;i<7;i++){S[s][i][0]=seen[s][i][0];S[s][i][1]=seen[s][i][1];}
}

/* placements: store as list of (row, mask) x7 */
typedef struct { int r[7]; u64 m[7]; int cnt; } Pl;
static Pl *pls; static int npl;
static int *plByCell[64][64]; static int cntByCell[64][64];

static void genPl(void){
    int cap=64*64*8*16;
    pls=malloc(sizeof(Pl)*cap);
    npl=0;
    for(int s=0;s<nS;s++){
        int wmax=0,hmax=0;
        for(int i=0;i<7;i++){if(S[s][i][0]>wmax)wmax=S[s][i][0];if(S[s][i][1]>hmax)hmax=S[s][i][1];}
        for(int ox=0;ox+wmax<W;ox++)for(int oy=0;oy+hmax<H;oy++){
            Pl p; p.cnt=0;
            /* group by row */
            int rr[7]; u64 mm[7]; int nc=0;
            for(int i=0;i<7;i++){
                int r=oy+S[s][i][1]; u64 b=1ULL<<(ox+S[s][i][0]);
                int f=-1;for(int k=0;k<nc;k++)if(rr[k]==r){f=k;break;}
                if(f<0){rr[nc]=r;mm[nc]=b;nc++;}else mm[f]|=b;
            }
            /* sort by row */
            for(int i=0;i<nc;i++)for(int j=i+1;j<nc;j++)if(rr[j]<rr[i]){int a=rr[i];rr[i]=rr[j];rr[j]=a;u64 b=mm[i];mm[i]=mm[j];mm[j]=b;}
            for(int i=0;i<nc;i++){p.r[i]=rr[i];p.m[i]=mm[i];}
            p.cnt=nc;
            pls[npl++]=p;
        }
    }
    for(int x=0;x<W;x++)for(int y=0;y<H;y++) cntByCell[y][x]=0;
    for(int i=0;i<npl;i++)for(int k=0;k<pls[i].cnt;k++){
        int r=pls[i].r[k]; u64 m=pls[i].m[k];
        while(m){int b=__builtin_ctzll(m);m&=m-1;cntByCell[r][b]++;}
    }
    for(int x=0;x<W;x++)for(int y=0;y<H;y++){
        plByCell[y][x]=malloc(sizeof(int)*(cntByCell[y][x]+1));
        cntByCell[y][x]=0;
    }
    for(int i=0;i<npl;i++)for(int k=0;k<pls[i].cnt;k++){
        int r=pls[i].r[k]; u64 m=pls[i].m[k];
        while(m){int b=__builtin_ctzll(m);m&=m-1;plByCell[r][b][cntByCell[r][b]++]=i;}
    }
}

static int order[64][64][200]; /* shuffled order index per cell */

static int solve(void){
    int x=-1,y=-1;
    for(int yy=0;yy<H&&y<0;yy++)for(int xx=0;xx<W;xx++)if(!(rows[yy]>>xx&1)){y=yy;x=xx;break;}
    if(y<0) return 1;
    nodes++;
    if(nodes>nodeLimit) return -1;
    int *lst=plByCell[y][x]; int n=cntByCell[y][x];
    int *ord=order[y][x];
    for(int ii=0;ii<n;ii++){
        int i=lst[ord[ii]];
        Pl *p=&pls[i];
        int ok=1;
        for(int k=0;k<p->cnt;k++) if(rows[p->r[k]] & p->m[k]){ok=0;break;}
        if(!ok)continue;
        for(int k=0;k<p->cnt;k++) rows[p->r[k]]|=p->m[k];
        int r=solve();
        for(int k=0;k<p->cnt;k++) rows[p->r[k]]&=~p->m[k];
        if(r==1) return 1;
        if(r==-1) return -1;
    }
    return 0;
}

int main(int argc,char**argv){
    W=atoi(argv[1]);H=atoi(argv[2]);
    nodeLimit=argc>3?atoll(argv[3]):2000000;
    buildShapes(); genPl();
    srand(argc>4?atoi(argv[4]):12345);
    for(int x=0;x<W;x++)for(int y=0;y<H;y++){
        int n=cntByCell[y][x];
        for(int i=0;i<n;i++)order[y][x][i]=i;
        for(int i=n-1;i>0;i--){int j=rand()%(i+1);int t=order[y][x][i];order[y][x][i]=order[y][x][j];order[y][x][j]=t;}
    }
    memset(rows,0,sizeof(rows));
    nodes=0;
    int r=solve();
    printf("%dx%d -> %s nodes=%lld\n",W,H,r==1?"TILE":(r==0?"FAIL":"LIMIT"),nodes);
    return 0;
}
