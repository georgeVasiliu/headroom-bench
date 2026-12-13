#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXP 400
static int W=47,H=47,N=2209;
static unsigned char occ[64*64];
static int shapes[8][7][2]; static int ns;
static int pc[MAXP][7];      /* piece cells */
static int nPieces;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }

static int best[MAXP][7], nBest;

static void genshapes(void){
    int base[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int seen[8][7][2]; int nseen=0;
    for(int refl=0;refl<2;refl++)for(int rot=0;rot<4;rot++){
        int p[7][2];
        for(int i=0;i<7;i++){ int x=base[i][0],y=base[i][1]; if(refl)x=-x;
            for(int r=0;r<rot;r++){int nx=y,ny=-x;x=nx;y=ny;} p[i][0]=x;p[i][1]=y; }
        int mx=1000,my=1000;
        for(int i=0;i<7;i++){if(p[i][0]<mx)mx=p[i][0];if(p[i][1]<my)my=p[i][1];}
        for(int i=0;i<7;i++){p[i][0]-=mx;p[i][1]-=my;}
        for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
            if(p[j][0]<p[i][0]||(p[j][0]==p[i][0]&&p[j][1]<p[i][1])){
                int t=p[i][0];p[i][0]=p[j][0];p[j][0]=t;t=p[i][1];p[i][1]=p[j][1];p[j][1]=t;}
        int dup=0;
        for(int k=0;k<nseen;k++){int same=1;
            for(int i=0;i<7;i++) if(seen[k][i][0]!=p[i][0]||seen[k][i][1]!=p[i][1]){same=0;break;}
            if(same){dup=1;break;}}
        if(!dup){for(int i=0;i<7;i++){seen[nseen][i][0]=p[i][0];seen[nseen][i][1]=p[i][1];}nseen++;}
    }
    ns=nseen;
    for(int k=0;k<ns;k++)for(int i=0;i<7;i++){shapes[k][i][0]=seen[k][i][0];shapes[k][i][1]=seen[k][i][1];}
}

/* try to place any piece covering cell c; returns 1 and fills out[] if placed */
static int tryplace(int c){
    int x=c%W,y=c/W;
    /* build candidate list of (shape,anchor) that are valid */
    int cs[64],ca[64],nc=0;
    for(int s=0;s<ns;s++)for(int ai=0;ai<7;ai++){
        int ok=1;
        int ax=shapes[s][ai][0],ay=shapes[s][ai][1];
        int t[7];
        for(int j=0;j<7;j++){
            int nx=x+shapes[s][j][0]-ax, ny=y+shapes[s][j][1]-ay;
            if(nx<0||nx>=W||ny<0||ny>=H){ok=0;break;}
            t[j]=ny*W+nx;
            if(occ[t[j]]){ok=0;break;}
        }
        if(ok){ cs[nc]=s; ca[nc]=ai; nc++;
            /* remember cells */
        }
    }
    if(!nc) return -1;
    int pick=rndi(nc);
    int s=cs[pick],ai=ca[pick];
    int ax=shapes[s][ai][0],ay=shapes[s][ai][1];
    int t[7];
    for(int j=0;j<7;j++){ int nx=x+shapes[s][j][0]-ax, ny=y+shapes[s][j][1]-ay; t[j]=ny*W+nx; }
    for(int j=0;j<7;j++){ occ[t[j]]=1; pc[nPieces][j]=t[j]; }
    nPieces++;
    return nPieces-1;
}

static void place_at(int idx,int t[7]){
    for(int j=0;j<7;j++){ occ[t[j]]=1; pc[idx][j]=t[j]; }
}
static void remove_piece(int idx){
    for(int j=0;j<7;j++) occ[pc[idx][j]]=0;
}
static void copy_piece(int dst,int src){ for(int j=0;j<7;j++) pc[dst][j]=pc[src][j]; }

/* greedy fill: repeatedly pick random free cells and place */
static int freeList[64*64];
static int greedy_fill(void){
    int start=nPieces;
    int fails=0;
    while(fails<40){
        int nc=0;
        for(int i=0;i<N;i++) if(!occ[i]) freeList[nc++]=i;
        if(!nc) break;
        int c=freeList[rndi(nc)];
        if(tryplace(c)<0) fails++; else fails=0;
    }
    return nPieces-start;
}

static void save_best(void){
    if(nPieces>nBest){
        nBest=nPieces;
        memcpy(best,pc,sizeof(int)*7*nPieces);
        FILE*f=fopen("ls_best.txt","w");
        for(int i=0;i<nBest;i++){
            for(int j=0;j<7;j++) fprintf(f,"%d %d ",best[i][j]%W,best[i][j]/W);
            fprintf(f,"\n");
        }
        fclose(f);
        fprintf(stderr,"BEST %d\n",nBest);
    }
}

int main(int argc,char**argv){
    if(argc>1) rs=strtoull(argv[1],0,10);
    long long iters = argc>2?atoll(argv[2]):1000000;
    int KMIN = argc>3?atoi(argv[3]):7;
    int KMAX = argc>4?atoi(argv[4]):13;
    genshapes();
    memset(occ,0,N); nPieces=0; nBest=0;
    greedy_fill();
    save_best();
    int removed[MAXP], nrem;
    int placedNew[MAXP], nnew;
    for(long long it=0; it<iters; it++){
        int K = KMIN + rndi(KMAX-KMIN+1);
        int cx = rndi(W), cy = rndi(H);
        int x0=cx-K/2, y0=cy-K/2, x1=x0+K, y1=y0+K;
        /* collect pieces touching window */
        nrem=0;
        unsigned char mark[64*64]; memset(mark,0,N);
        for(int i=0;i<nPieces;i++){
            for(int j=0;j<7;j++){
                int c=pc[i][j], x=c%W, y=c/W;
                if(x>=x0&&x<x1&&y>=y0&&y<y1){ removed[nrem++]=i; mark[i]=1; break; }
            }
        }
        if(!nrem) continue;
        /* save copies of removed pieces */
        static int saved[MAXP][7];
        for(int i=0;i<nrem;i++) for(int j=0;j<7;j++) saved[i][j]=pc[removed[i]][j];
        /* remove them: compact list */
        int before=nrem;
        /* remove by rebuilding list */
        {
            int w=0;
            for(int i=0;i<nPieces;i++) if(!mark[i]) { if(w!=i) copy_piece(w,i); w++; }
            nPieces=w;
            for(int i=0;i<nrem;i++) for(int j=0;j<7;j++) occ[saved[i][j]]=0;
        }
        int added=greedy_fill();
        if(added>=before){ save_best(); }
        else {
            /* revert: remove pieces added after nPieces-added */
            for(int i=nPieces-1;i>=nPieces-added;i--) remove_piece(i);
            nPieces-=added;
            for(int i=0;i<nrem;i++) place_at(nPieces+i,saved[i]);
            nPieces+=nrem;
        }
    }
    fprintf(stderr,"final best=%d\n",nBest);
    return 0;
}
