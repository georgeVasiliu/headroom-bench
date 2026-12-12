#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#ifndef NVAL
#define NVAL 47
#endif
#define N NVAL
#define NC (N*N)
#define MAXP 60000

static uint64_t board[N];
static int Hmax = 4;

/* placements */
static int pn = 0;
static int pnr[MAXP];
static int poff[MAXP][4];
static uint64_t pmk[MAXP][4];

/* CSR cell -> placements */
static int cstart[NC+1];
static int *cpl = NULL;
static int cen = 0;

static int *solPl;     /* placement per depth */
static int *bestPl;
static int bestPieces = 0;
static int holes = 0;
static int placed = 0;

static unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }

static long long nodes = 0, nodeLimit = 0;
static double timeLimit = 10.0;
static struct timespec t0;
static double elapsed(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return (t.tv_sec-t0.tv_sec)+1e-9*(t.tv_nsec-t0.tv_nsec); }
static int stopped = 0;
static int full = 0;

static int firstEmpty(void){
    for(int r=0;r<N;r++){
        uint64_t b = board[r];
        if (b != (((uint64_t)1<<N)-1)){
            uint64_t inv = ~b & (((uint64_t)1<<N)-1);
            int c = __builtin_ctzll(inv);
            return r*N+c;
        }
    }
    return -1;
}

static void saveBest(void){
    bestPieces = placed;
    memcpy(bestPl, solPl, sizeof(int)*placed);
    /* write file */
    char path[64];
    snprintf(path,sizeof(path),"/work/c/best_%d_%d.txt", bestPieces,N);
    FILE *f = fopen(path,"w");
    for(int i=0;i<bestPieces;i++){
        int p = bestPl[i];
        /* reconstruct cells */
        for(int k=0;k<pnr[p];k++){
            uint64_t m = pmk[p][k];
            int r = poff[p][k];
            while(m){ int c=__builtin_ctzll(m); m&=m-1; fprintf(f,"%d %d ",c,r); }
        }
        fprintf(f,"\n");
    }
    fclose(f);
}

static void dfs(void){
    if (stopped) return;
    nodes++;
    if ((nodes & 1023)==0){
        if (nodes > nodeLimit || elapsed() > timeLimit){ stopped = 1; return; }
    }
    /* prune */
    int emp = NC - 7*placed - holes;
    if (placed + emp/7 <= bestPieces) return;
    int k = firstEmpty();
    if (k < 0){
        /* board full: pieces = placed */
        saveBest();
        if (holes==0) full=1;
        return;
    }
    int r = k/N, c = k%N;
    int s = cstart[k], e = cstart[k+1];
    /* try placements in (shuffled at start) order */
    for(int i=s;i<e;i++){
        int p = cpl[i];
        int ok=1;
        for(int j=0;j<pnr[p];j++){ if (board[r+poff[p][j]] & pmk[p][j]) { ok=0; break; } }
        if(!ok) continue;
        for(int j=0;j<pnr[p];j++) board[r+poff[p][j]] |= pmk[p][j];
        solPl[placed] = p; placed++;
        dfs();
        placed--;
        for(int j=0;j<pnr[p];j++) board[r+poff[p][j]] &= ~pmk[p][j];
        if (stopped) return;
    }
    if (holes < Hmax){
        uint64_t bit = (uint64_t)1<<c;
        board[r] |= bit; holes++;
        dfs();
        holes--;
        board[r] &= ~bit;
    }
}

static int P0[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};

static int normshape(int cells[7][2], int out[7][2]){
    int mx=1000,my=1000;
    for(int i=0;i<7;i++){ if(cells[i][0]<mx)mx=cells[i][0]; if(cells[i][1]<my)my=cells[i][1]; }
    for(int i=0;i<7;i++){ out[i][0]=cells[i][0]-mx; out[i][1]=cells[i][1]-my; }
    /* sort */
    for(int i=0;i<7;i++) for(int j=i+1;j<7;j++){
        if(out[j][0]<out[i][0] || (out[j][0]==out[i][0] && out[j][1]<out[i][1])){
            int a=out[i][0],b=out[i][1]; out[i][0]=out[j][0]; out[i][1]=out[j][1]; out[j][0]=a; out[j][1]=b;
        }
    }
    return 0;
}

int main(int argc,char**argv){
    double tl = argc>1?atof(argv[1]):10.0;
    long long nl = argc>2?atoll(argv[2]):100000000LL;
    if (argc>3) rngstate = strtoull(argv[3],0,10)|1;
    if (argc>4) Hmax = atoi(argv[4]);
    timeLimit = tl; nodeLimit = nl;
    clock_gettime(CLOCK_MONOTONIC,&t0);

    /* build orientations */
    int shapes[8][7][2]; int ns=0;
    int cur[7][2];
    for(int i=0;i<7;i++){cur[i][0]=P0[i][0];cur[i][1]=P0[i][1];}
    for(int rot=0;rot<4;rot++){
        for(int mir=0;mir<2;mir++){
            int tmp[7][2], nm[7][2];
            for(int i=0;i<7;i++){ int x=cur[i][0], y=cur[i][1]; if(mir) x=-x; tmp[i][0]=x; tmp[i][1]=y; }
            normshape(tmp,nm);
            int dup=0;
            for(int s=0;s<ns;s++){ if(memcmp(shapes[s],nm,sizeof(nm))==0){dup=1;break;} }
            if(!dup){ memcpy(shapes[ns],nm,sizeof(nm)); ns++; }
        }
        int nxt[7][2];
        for(int i=0;i<7;i++){ nxt[i][0]=cur[i][1]; nxt[i][1]=-cur[i][0]; }
        memcpy(cur,nxt,sizeof(nxt));
    }
    fprintf(stderr,"orientations: %d\n",ns);
    /* build placements */
    for(int s=0;s<ns;s++){
        int wmax=0,hmax=0;
        for(int i=0;i<7;i++){ if(shapes[s][i][0]>wmax)wmax=shapes[s][i][0]; if(shapes[s][i][1]>hmax)hmax=shapes[s][i][1]; }
        for(int dy=0;dy+hmax<N;dy++) for(int dx=0;dx+wmax<N;dx++){
            if(pn>=MAXP){fprintf(stderr,"too many placements\n");return 1;}
            int rows[4]; uint64_t ms[4]; int nr=0;
            /* group by y */
            int ys[7];
            for(int i=0;i<7;i++) ys[i]=shapes[s][i][1];
            for(int yy=0;yy<=hmax;yy++){
                uint64_t m=0; int has=0;
                for(int i=0;i<7;i++) if(shapes[s][i][1]==yy){ m|=(uint64_t)1<<(shapes[s][i][0]+dx); has=1; }
                if(has){ rows[nr]=yy+dy; ms[nr]=m; nr++; }
            }
            pnr[pn]=nr;
            for(int j=0;j<nr;j++){ poff[pn][j]=rows[j]; pmk[pn][j]=ms[j]; }
            pn++;
        }
    }
    fprintf(stderr,"placements: %d\n",pn);
    /* CSR */
    memset(cstart,0,sizeof(int)*(NC+1));
    for(int p=0;p<pn;p++) for(int j=0;j<pnr[p];j++){
        uint64_t m=pmk[p][j]; int r=poff[p][j];
        while(m){ int c=__builtin_ctzll(m); m&=m-1; cstart[r*N+c+1]++; }
    }
    for(int i=0;i<NC;i++) cstart[i+1]+=cstart[i];
    cen = cstart[NC];
    cpl = malloc(sizeof(int)*cen);
    int *fill = malloc(sizeof(int)*NC);
    memcpy(fill,cstart,sizeof(int)*NC);
    for(int p=0;p<pn;p++) for(int j=0;j<pnr[p];j++){
        uint64_t m=pmk[p][j]; int r=poff[p][j];
        while(m){ int c=__builtin_ctzll(m); m&=m-1; cpl[fill[r*N+c]++]=p; }
    }
    solPl = malloc(sizeof(int)*(NC/7+8));
    bestPl = malloc(sizeof(int)*(NC/7+8));

    /* restarts */
    int iter=0;
    while(!stopped && !full){
        /* shuffle each cell list */
        for(int i=0;i<NC;i++){
            int s=cstart[i], e=cstart[i+1];
            for(int j=e-1;j>s;j--){ int k2=s+(int)(rnd()%(unsigned long long)(j-s+1)); int t=cpl[j]; cpl[j]=cpl[k2]; cpl[k2]=t; }
        }
        memset(board,0,sizeof(board));
        placed=0; holes=0;
        dfs();
        iter++;
        if (elapsed()>timeLimit) break;
        if (iter%50==0) fprintf(stderr,"iter %d best %d nodes %lld t %.2f\n",iter,bestPieces,nodes,elapsed());
    }
    fprintf(stderr,"done: best %d nodes %lld time %.2f iters %d full %d\n",bestPieces,nodes,elapsed(),iter,full);
    return 0;
}
