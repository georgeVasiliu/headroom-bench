#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define PS 7

static int nP;            /* number of placements */
static int *pc;           /* placements cells: nP*7 */
static int **cp;          /* per cell: list of placement ids */
static int *cpn;          /* counts */

static int covered[NC];
static int cnt[NC];       /* feasible placements per cell */
static int chosen[400];
static int nchosen;
static int bestCount = -1;
static int bestSol[400][PS];
static double tlimit;
static int timedOut = 0;

static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static unsigned long rngs = 88172645463325252UL;
static unsigned long rnd(void){
    rngs ^= rngs<<13; rngs ^= rngs>>7; rngs ^= rngs<<17; return rngs;
}

static int feas(int p){
    int *c = pc + p*PS;
    for(int i=0;i<PS;i++) if(covered[c[i]]) return 0;
    return 1;
}

static void place(int p, int *undo){
    int *c = pc + p*PS;
    for(int i=0;i<PS;i++) covered[c[i]] = 1;
    for(int i=0;i<PS;i++){
        int cell = c[i];
        for(int j=0;j<cpn[cell];j++){
            int q = cp[cell][j];
            int *d = pc + q*PS;
            for(int k=0;k<PS;k++) cnt[d[k]]--;
        }
    }
}

static void unplace(int p){
    int *c = pc + p*PS;
    for(int i=0;i<PS;i++){
        int cell = c[i];
        for(int j=0;j<cpn[cell];j++){
            int q = cp[cell][j];
            int *d = pc + q*PS;
            for(int k=0;k<PS;k++) cnt[d[k]]++;
        }
    }
    for(int i=0;i<PS;i++) covered[c[i]] = 0;
}

static void save(void){
    bestCount = nchosen;
    for(int i=0;i<nchosen;i++) memcpy(bestSol[i], pc + chosen[i]*PS, PS*sizeof(int));
    FILE *f = fopen("/work/best.txt","w");
    for(int i=0;i<bestCount;i++){
        for(int k=0;k<PS;k++){
            fprintf(f, "%d %d ", bestSol[i][k]%N, bestSol[i][k]/N);
        }
        fprintf(f,"\n");
    }
    fclose(f);
    fprintf(stderr, "new best %d  (t=%.2f)\n", bestCount, now());
}

/* find uncovered cell with minimal cnt */
static int pickCell(void){
    int bc = -1, bv = 1<<30;
    for(int i=0;i<NC;i++){
        if(covered[i]) continue;
        if(cnt[i] < bv){ bv = cnt[i]; bc = i; if(bv==0) break; }
    }
    return bc;
}

static void search(int holesLeft){
    if(timedOut) return;
    if((nchosen & 15) == 0 && now() > tlimit){ timedOut = 1; return; }
    int cell = pickCell();
    if(cell < 0){
        if(nchosen > bestCount) save();
        return;
    }
    int c0 = cnt[cell];
    if(c0 == 0){
        if(holesLeft > 0){
            covered[cell] = 1;
            search(holesLeft-1);
            covered[cell] = 0;
        }
        return;
    }
    /* gather feasible placements */
    int list[64], ln = 0;
    for(int j=0;j<cpn[cell];j++){
        int q = cp[cell][j];
        if(feas(q)) list[ln++] = q;
    }
    if(ln==0) return;
    /* shuffle */
    for(int i=ln-1;i>0;i--){ int k = rnd()%(i+1); int t=list[i]; list[i]=list[k]; list[k]=t; }
    /* occasionally try holing this cell first (diversification) */
    if(holesLeft>0 && c0 <= 2 && (rnd()&3)==0){
        covered[cell]=1;
        search(holesLeft-1);
        covered[cell]=0;
        if(timedOut) return;
    }
    for(int i=0;i<ln;i++){
        int p = list[i];
        chosen[nchosen++] = p;
        place(p,0);
        search(holesLeft);
        unplace(p);
        nchosen--;
        if(timedOut) return;
    }
}

int main(int argc, char **argv){
    double lim = argc>1 ? atof(argv[1]) : 10.0;
    tlimit = lim;
    /* build orientations */
    int P0[PS][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int ori[8][PS][2]; int no=0;
    int cur[PS][2], tmp[PS][2];
    for(int i=0;i<PS;i++){ cur[i][0]=P0[i][0]; cur[i][1]=P0[i][1]; }
    for(int r=0;r<4;r++){
        /* rotate: (x,y)->(y,-x) */
        for(int i=0;i<PS;i++){ tmp[i][0]=cur[i][1]; tmp[i][1]=-cur[i][0]; }
        memcpy(cur,tmp,sizeof(cur));
        for(int m=0;m<2;m++){
            int s[PS][2];
            for(int i=0;i<PS;i++){ s[i][0] = m? -cur[i][0]:cur[i][0]; s[i][1]=cur[i][1]; }
            int mnx=99,mny=99;
            for(int i=0;i<PS;i++){ if(s[i][0]<mnx)mnx=s[i][0]; if(s[i][1]<mny)mny=s[i][1]; }
            for(int i=0;i<PS;i++){ s[i][0]-=mnx; s[i][1]-=mny; }
            /* dedupe */
            int dup=0;
            for(int o=0;o<no;o++){
                int same=1;
                for(int i=0;i<PS;i++){ int f=0; for(int j=0;j<PS;j++) if(ori[o][j][0]==s[i][0]&&ori[o][j][1]==s[i][1]){f=1;break;} if(!f){same=0;break;} }
                if(same){dup=1;break;}
            }
            if(!dup){ for(int i=0;i<PS;i++){ ori[no][i][0]=s[i][0]; ori[no][i][1]=s[i][1]; } no++; }
        }
    }
    /* enumerate placements */
    int cap = 30000;
    pc = malloc(sizeof(int)*cap*PS);
    nP=0;
    for(int o=0;o<no;o++){
        int mx=0,my=0;
        for(int i=0;i<PS;i++){ if(ori[o][i][0]>mx)mx=ori[o][i][0]; if(ori[o][i][1]>my)my=ori[o][i][1]; }
        for(int dy=0;dy+my<N;dy++) for(int dx=0;dx+mx<N;dx++){
            if(nP>=cap){ fprintf(stderr,"cap\n"); return 1; }
            for(int i=0;i<PS;i++){
                int x=ori[o][i][0]+dx, y=ori[o][i][1]+dy;
                pc[nP*PS+i] = y*N+x;
            }
            nP++;
        }
    }
    fprintf(stderr,"orientations %d placements %d\n", no, nP);
    /* cell -> placements */
    cpn = calloc(NC,sizeof(int));
    for(int p=0;p<nP;p++) for(int i=0;i<PS;i++) cpn[pc[p*PS+i]]++;
    cp = malloc(sizeof(int*)*NC);
    int *fill = calloc(NC,sizeof(int));
    for(int c=0;c<NC;c++) cp[c] = malloc(sizeof(int)*cpn[c]);
    for(int p=0;p<nP;p++) for(int i=0;i<PS;i++){ int c=pc[p*PS+i]; cp[c][fill[c]++] = p; }

    int holes = argc>2 ? atoi(argv[2]) : 4;
    long seed = argc>3 ? atol(argv[3]) : 12345;
    rngs = (unsigned long)seed*2654435761UL + 1;

    for(int c=0;c<NC;c++){ covered[c]=0; cnt[c]=cpn[c]; }
    nchosen=0;
    search(holes);
    fprintf(stderr,"done best=%d timeout=%d t=%.2f\n", bestCount, timedOut, now());
    return 0;
}
