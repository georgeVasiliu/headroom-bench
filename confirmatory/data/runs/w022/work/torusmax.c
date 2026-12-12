#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef unsigned long long u64;
static int W,H,MAXH;
static u64 rows[64];
static long long nodes, nodeLimit;
static int best;
static int curSol[512], nSol;
static int bestSol[512];
static int S[8][7][2]; static int nS;
typedef struct { int r[7]; u64 m[7]; int cnt; } Pl;
static Pl *pls; static int npl;
static int *plByCell[64][64]; static int cntByCell[64][64];
static unsigned char ordr[64][64][64];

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
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
                if(cand[j][0]<cand[i][0]||(cand[j][0]==cand[i][0]&&cand[j][1]<cand[i][1])){
                    int a=cand[i][0],b=cand[i][1];cand[i][0]=cand[j][0];cand[i][1]=cand[j][1];cand[j][0]=a;cand[j][1]=b;}
            int dup=0;
            for(int s=0;s<ns;s++){int eq=1;for(int i=0;i<7;i++)if(seen[s][i][0]!=cand[i][0]||seen[s][i][1]!=cand[i][1]){eq=0;break;}if(eq){dup=1;break;}}
            if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=cand[i][0];seen[ns][i][1]=cand[i][1];}ns++;}
        }
    }
    nS=ns;
    for(int s=0;s<ns;s++)for(int i=0;i<7;i++){S[s][i][0]=seen[s][i][0];S[s][i][1]=seen[s][i][1];}
}
static void genPl(void){
    pls=malloc(sizeof(Pl)*W*H*8*2+64);
    npl=0;
    for(int s=0;s<nS;s++){
        int wmax=0,hmax=0;
        for(int i=0;i<7;i++){if(S[s][i][0]>wmax)wmax=S[s][i][0];if(S[s][i][1]>hmax)hmax=S[s][i][1];}
        for(int ox=0;ox<W;ox++)for(int oy=0;oy<H;oy++){
            Pl p; p.cnt=0; int rr[7]; u64 mm[7]; int nc=0;
            int bad=0;
            for(int i=0;i<7;i++){
                int r=(oy+S[s][i][1])%H; u64 b=1ULL<<((ox+S[s][i][0])%W);
                int f=-1;for(int k=0;k<nc;k++)if(rr[k]==r){f=k;break;}
                if(f<0){rr[nc]=r;mm[nc]=b;nc++;}else { if(mm[f]&b){bad=1;break;} mm[f]|=b;}
            }
            if(bad)continue;
            for(int i=0;i<nc;i++)for(int j=i+1;j<nc;j++)if(rr[j]<rr[i]){int a=rr[i];rr[i]=rr[j];rr[j]=a;u64 b=mm[i];mm[i]=mm[j];mm[j]=b;}
            for(int i=0;i<nc;i++){p.r[i]=rr[i];p.m[i]=mm[i];}
            p.cnt=nc; pls[npl++]=p;
        }
    }
    for(int x=0;x<W;x++)for(int y=0;y<H;y++)cntByCell[y][x]=0;
    for(int i=0;i<npl;i++)for(int k=0;k<pls[i].cnt;k++){
        int r=pls[i].r[k]; u64 m=pls[i].m[k];
        while(m){int b=__builtin_ctzll(m);m&=m-1;cntByCell[r][b]++;}
    }
    for(int x=0;x<W;x++)for(int y=0;y<H;y++) plByCell[y][x]=malloc(sizeof(int)*(cntByCell[y][x]+1));
    for(int x=0;x<W;x++)for(int y=0;y<H;y++)cntByCell[y][x]=0;
    for(int i=0;i<npl;i++)for(int k=0;k<pls[i].cnt;k++){
        int r=pls[i].r[k]; u64 m=pls[i].m[k];
        while(m){int b=__builtin_ctzll(m);m&=m-1;plByCell[r][b][cntByCell[r][b]++]=i;}
    }
    for(int x=0;x<W;x++)for(int y=0;y<H;y++){
        int n=cntByCell[y][x];
        if(n>64)n=64;
        for(int i=0;i<n;i++)ordr[y][x][i]=i;
        for(int i=n-1;i>0;i--){int j=rand()%(i+1);unsigned char t=ordr[y][x][i];ordr[y][x][i]=ordr[y][x][j];ordr[y][x][j]=t;}
    }
}

static int empties; static int maxmode=0;
static int dfs(int holesLeft){
    if(nodes>nodeLimit) return -2;
    int x=-1,y=-1;
    for(int yy=0;yy<H&&y<0;yy++){u64 full=(W==64)?~0ULL:((1ULL<<W)-1);u64 e=~rows[yy]&full;
        if(e){y=yy;x=__builtin_ctzll(e);}}
    if(y<0){ if(nSol>best){best=nSol;memcpy(bestSol,curSol,sizeof(int)*nSol);
        if(maxmode){printf("new best %d\n",best);fflush(stdout);} } return 1;}
    nodes++;
    /* upper bound */
    int rem=0; for(int yy=0;yy<H;yy++){u64 full=(W==64)?~0ULL:((1ULL<<W)-1);rem+=__builtin_popcountll(~rows[yy]&full);}
    if(nSol + rem/7 <= best) return 0;
    int n=cntByCell[y][x]; int *lst=plByCell[y][x];
    for(int ii=0;ii<n;ii++){
        int i=lst[ordr[y][x][ii]];
        Pl *p=&pls[i];
        int ok=1;
        for(int k=0;k<p->cnt;k++) if(rows[p->r[k]] & p->m[k]){ok=0;break;}
        if(!ok)continue;
        for(int k=0;k<p->cnt;k++) rows[p->r[k]]|=p->m[k];
        curSol[nSol++]=i;
        int r=dfs(holesLeft);
        nSol--;
        for(int k=0;k<p->cnt;k++) rows[p->r[k]]&=~p->m[k];
        if(r==-2) return -2;
    }
    if(holesLeft>0){
        rows[y]|=1ULL<<x;
        int r=dfs(holesLeft-1);
        rows[y]&=~(1ULL<<x);
        if(r==-2) return -2;
    }
    return 0;
}

int main(int argc,char**argv){
    W=atoi(argv[1]);H=atoi(argv[2]);MAXH=atoi(argv[3]);
    nodeLimit=argc>4?atoll(argv[4]):5000000;
    int seed=argc>5?atoi(argv[5]):1; maxmode=argc>6?atoi(argv[6]):0;
    srand(seed);
    buildShapes(); genPl();
    memset(rows,0,sizeof(rows));
    nodes=0;best=0;nSol=0;
    int r=dfs(MAXH);
    printf("%dx%d holes<=%d -> r=%d pieces=%d nodes=%lld\n",W,H,MAXH,r,best,nodes);
    /* print solution */
    if(best>0){
        char fn[64]; sprintf(fn,"sol_%dx%d_%d.txt",W,H,seed);
        FILE*f=fopen(fn,"w");
        for(int i=0;i<best;i++){
            Pl*p=&pls[bestSol[i]];
            int first=1;
            for(int k=0;k<p->cnt;k++){u64 m=p->m[k];while(m){int b=__builtin_ctzll(m);m&=m-1;
                if(!first)fprintf(f," "); first=0; fprintf(f,"%d %d",b,p->r[k]);}}
            fprintf(f,"\n");
        }
        fclose(f);
        printf("wrote %s\n",fn);
    }
    return 0;
}
