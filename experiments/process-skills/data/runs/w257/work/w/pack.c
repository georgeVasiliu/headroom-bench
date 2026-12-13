#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 40000

static int SH[8][7][2];
static int nsh;

static int pcells[MAXP][7];
static int np;
static int plist_start[NC+1];
static int plist[MAXP*7];

static int occ[NC];
static int stackp[400];
static int nplaced;
static int best_n = -1;
static int best[400][7];
static unsigned long long rngstate = 88172645463325252ULL;
static double tstart;

static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static unsigned long long xr(void){
    rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17;
    return rngstate;
}
static int rnd(int m){ return (int)(xr() % (unsigned long long)m); }

static void build_shapes(void){
    int base[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int seen[8][7][2]; int ns=0;
    int cur[7][2];
    for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
    for(int r=0;r<4;r++){
        for(int f=0;f<2;f++){
            int t[7][2];
            for(int i=0;i<7;i++) t[i][0]= f? -cur[i][0] : cur[i][0], t[i][1]=cur[i][1];
            int mx=1000,my=1000;
            for(int i=0;i<7;i++){ if(t[i][0]<mx)mx=t[i][0]; if(t[i][1]<my)my=t[i][1]; }
            for(int i=0;i<7;i++){ t[i][0]-=mx; t[i][1]-=my; }
            /* sort cells */
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
                if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){
                    int a=t[i][0],b=t[i][1]; t[i][0]=t[j][0]; t[i][1]=t[j][1]; t[j][0]=a; t[j][1]=b;
                }
            int dup=0;
            for(int k=0;k<ns;k++){
                int same=1;
                for(int i=0;i<7;i++) if(seen[k][i][0]!=t[i][0]||seen[k][i][1]!=t[i][1]) {same=0;break;}
                if(same){dup=1;break;}
            }
            if(!dup){ for(int i=0;i<7;i++){seen[ns][i][0]=t[i][0];seen[ns][i][1]=t[i][1];} ns++; }
        }
        /* rotate: (x,y)->(y,-x) */
        int t2[7][2];
        for(int i=0;i<7;i++){ t2[i][0]=cur[i][1]; t2[i][1]=-cur[i][0]; }
        memcpy(cur,t2,sizeof(t2));
    }
    nsh=ns;
    for(int k=0;k<nsh;k++)for(int i=0;i<7;i++){SH[k][i][0]=seen[k][i][0];SH[k][i][1]=seen[k][i][1];}
}

static int build_placements(void){
    np=0;
    for(int k=0;k<nsh;k++){
        int w=0,h=0;
        for(int i=0;i<7;i++){ if(SH[k][i][0]>w)w=SH[k][i][0]; if(SH[k][i][1]>h)h=SH[k][i][1]; }
        w++; h++;
        for(int dx=0;dx+w<=N;dx++)for(int dy=0;dy+h<=N;dy++){
            if(np>=MAXP) return 0;
            for(int i=0;i<7;i++) pcells[np][i]=(dy+SH[k][i][1])*N + dx+SH[k][i][0];
            np++;
        }
    }
    /* cell -> placements lists */
    int cnt[NC]; memset(cnt,0,sizeof(cnt));
    for(int p=0;p<np;p++) for(int i=0;i<7;i++) cnt[pcells[p][i]]++;
    int s=0;
    for(int c=0;c<NC;c++){ plist_start[c]=s; s+=cnt[c]; }
    plist_start[NC]=s;
    int fill[NC]; memcpy(fill,plist_start,sizeof(fill));
    for(int p=0;p<np;p++) for(int i=0;i<7;i++) plist[fill[pcells[p][i]]++]=p;
    return 1;
}

static int feasible(int p){
    for(int i=0;i<7;i++) if(occ[pcells[p][i]]) return 0;
    return 1;
}
static void put(int p){ for(int i=0;i<7;i++) occ[pcells[p][i]]=1; }
static void take(int p){ for(int i=0;i<7;i++) occ[pcells[p][i]]=0; }

/* try to place a piece covering cell c; returns placement id or -1 */
static int choose_for_cell(int c){
    int cand[64]; int ncan=0;
    int s=plist_start[c], e=plist_start[c+1];
    for(int i=s;i<e;i++){
        int p=plist[i];
        if(feasible(p)){
            if(ncan<64) cand[ncan++]=p;
        }
    }
    if(ncan==0) return -1;
    if(ncan==1) return cand[0];
    /* heuristic: compactness + randomization */
    int bestsc=-1000000, bestp=-1, ties=0;
    for(int i=0;i<ncan;i++){
        int p=cand[i], sc=0;
        for(int j=0;j<7;j++){
            int cc=pcells[p][j];
            int x=cc%N, y=cc/N;
            if(x>0 && occ[cc-1]) sc+=2;
            if(x<N-1 && occ[cc+1]) sc+=2;
            if(y>0 && occ[cc-N]) sc+=2;
            if(y<N-1 && occ[cc+N]) sc+=2;
        }
        sc += rnd(7);
        if(sc>bestsc){bestsc=sc;bestp=p;ties=1;}
        else if(sc==bestsc){ ties++; if(rnd(ties)==0) bestp=p; }
    }
    return bestp;
}

static void save_best(void){
    FILE *f=fopen("/work/solution.txt","w");
    if(!f) return;
    for(int i=0;i<best_n;i++){
        for(int j=0;j<7;j++){
            int cc=best[i][j];
            fprintf(f,"%d %d%s", cc%N, cc/N, j==6?"\n":" ");
        }
    }
    fclose(f);
}

/* greedy over a list of cells (in order), starting from current occ */
static void greedy_cells(const int *cells, int n){
    for(int i=0;i<n;i++){
        int c=cells[i];
        if(occ[c]) continue;
        int p=choose_for_cell(c);
        if(p<0) continue;
        put(p); stackp[nplaced++]=p;
    }
}

static void consider(void){
    if(nplaced>best_n){
        best_n=nplaced;
        for(int i=0;i<nplaced;i++) memcpy(best[i],pcells[stackp[i]],sizeof(pcells[0]));
        save_best();
    }
}

int main(int argc,char**argv){
    double tl = argc>1? atof(argv[1]) : 5.0;
    tstart=now();
    build_shapes();
    if(!build_placements()){ printf("too many placements\n"); return 1; }
    int order[NC];
    for(int i=0;i<NC;i++) order[i]=i;

    /* Phase 1: randomized greedy runs in raster order */
    int cells[NC];
    for(int it=0; it<100000; it++){
        if(now()-tstart>tl*0.45) break;
        memset(occ,0,sizeof(occ)); nplaced=0;
        for(int i=0;i<NC;i++) cells[i]=order[i];
        greedy_cells(cells,NC);
        consider();
    }
    int bestcnt=best_n;
    /* Phase 2: ruin & recreate local search on best */
    int cur[400][7]; int curn=best_n;
    for(int i=0;i<best_n;i++) memcpy(cur[i],best[i],sizeof(best[0]));
    while(now()-tstart<tl){
        /* restore current into occ */
        memset(occ,0,sizeof(occ)); nplaced=0;
        for(int i=0;i<curn;i++){
            int p=-1;
            /* find placement id matching cells */
            int c0=cur[i][0];
            for(int k=plist_start[c0];k<plist_start[c0+1];k++){
                int q=plist[k]; int same=1;
                for(int j=0;j<7;j++) if(pcells[q][j]!=cur[i][j]){same=0;break;}
                if(same){p=q;break;}
            }
            if(p<0){ curn=0; break; }
            put(p); stackp[nplaced++]=p;
        }
        /* random window */
        int w=8+rnd(13), h=8+rnd(13);
        int x0=rnd(N-w+1), y0=rnd(N-h+1);
        /* remove pieces intersecting window */
        int kept[400]; int kn=0;
        for(int i=0;i<nplaced;i++){
            int p=stackp[i], hit=0;
            for(int j=0;j<7;j++){
                int cc=pcells[p][j]; int x=cc%N,y=cc/N;
                if(x>=x0&&x<x0+w&&y>=y0&&y<y0+h){hit=1;break;}
            }
            if(hit) take(p); else kept[kn++]=p;
        }
        nplaced=kn;
        for(int i=0;i<kn;i++) stackp[i]=kept[i];
        /* greedy over window cells, raster order, possibly multiple orders */
        int wc[600]; int wn=0;
        if(rnd(2)){
            for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++) wc[wn++]=y*N+x;
        } else {
            for(int x=x0;x<x0+w;x++)for(int y=y0;y<y0+h;y++) wc[wn++]=y*N+x;
        }
        greedy_cells(wc,wn);
        consider();
        if(nplaced>=curn){
            curn=nplaced;
            for(int i=0;i<nplaced;i++) memcpy(cur[i],pcells[stackp[i]],sizeof(pcells[0]));
        }
    }
    printf("best %d\n",best_n);
    save_best();
    return 0;
}
