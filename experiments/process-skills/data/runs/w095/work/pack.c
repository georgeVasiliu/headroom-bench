#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define W ((NC+63)/64)

static uint64_t plmask[40000][W];
static unsigned char plc[40000][7];
static int np=0;
static int cellcnt[NC];
static int *celllist[NC];
static uint64_t rngstate=88172645463325252ULL;
static inline uint64_t xr(){ uint64_t x=rngstate; x^=x<<13; x^=x>>7; x^=x<<17; rngstate=x; return x;}
static inline int rnd(int n){ return (int)(xr()%(uint64_t)n); }

static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};

static void addplace(int cells[7][2]){
    int cs[7][2];
    for(int i=0;i<7;i++){cs[i][0]=cells[i][0];cs[i][1]=cells[i][1];}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(cs[j][0]<cs[i][0]||(cs[j][0]==cs[i][0]&&cs[j][1]<cs[i][1])){int t=cs[i][0];cs[i][0]=cs[j][0];cs[j][0]=t;t=cs[i][1];cs[i][1]=cs[j][1];cs[j][1]=t;}
    int idx=cs[0][1]*N+cs[0][0];
    static int seen[NC][8]; static int nseen[NC];
    static int init=0;
    if(!init){ init=1; memset(nseen,0,sizeof(nseen)); }
    for(int k=0;k<nseen[idx];k++){
        int s=seen[idx][k];
        int same=1;
        for(int i=0;i<7;i++){ if(plc[s][i]!= (unsigned char)(cs[i][1]*N+cs[i][0])){same=0;break;} }
        if(same) return;
    }
    if(nseen[idx]<8) seen[idx][nseen[idx]++]=np;
    memset(plmask[np],0,sizeof(plmask[np]));
    for(int i=0;i<7;i++){
        int c=cs[i][1]*N+cs[i][0];
        plc[np][i]=(unsigned char)c;
        plmask[np][c>>6] |= 1ULL<<(c&63);
    }
    np++;
}

int main(int argc,char**argv){
    double timelimit = argc>1? atof(argv[1]) : 10.0;
    unsigned seed = argc>2? (unsigned)atoi(argv[2]) : 12345;
    rngstate = 88172645463325252ULL ^ ((uint64_t)seed*0x9E3779B97F4A7C15ULL);
    for(int i=0;i<100;i++) xr();
    // generate orientations
    int ori[8][7][2]; int no=0;
    int cur[7][2];
    for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
    for(int r=0;r<4;r++){
        int refl[7][2];
        for(int i=0;i<7;i++){ refl[i][0]=-cur[i][0]; refl[i][1]=cur[i][1]; }
        // normalize and add both
        int (*arrs[2])[2] = { cur, refl };
        for(int a=0;a<2;a++){
            int mnx=100,mny=100;
            for(int i=0;i<7;i++){ if(arrs[a][i][0]<mnx)mnx=arrs[a][i][0]; if(arrs[a][i][1]<mny)mny=arrs[a][i][1]; }
            int t[7][2];
            for(int i=0;i<7;i++){t[i][0]=arrs[a][i][0]-mnx;t[i][1]=arrs[a][i][1]-mny;}
            // dedupe orientation
            int dup=0;
            for(int o=0;o<no;o++){
                int same=1;
                for(int i=0;i<7;i++){
                    int f=0;
                    for(int j=0;j<7;j++) if(ori[o][j][0]==t[i][0]&&ori[o][j][1]==t[i][1]){f=1;break;}
                    if(!f){same=0;break;}
                }
                if(same){dup=1;break;}
            }
            if(!dup){ for(int i=0;i<7;i++){ori[no][i][0]=t[i][0];ori[no][i][1]=t[i][1];} no++; }
        }
        // rotate cur 90
        for(int i=0;i<7;i++){ int x=cur[i][0],y=cur[i][1]; cur[i][0]=y; cur[i][1]=-x; }
    }
    // generate placements
    for(int o=0;o<no;o++){
        int maxx=0,maxy=0;
        for(int i=0;i<7;i++){ if(ori[o][i][0]>maxx)maxx=ori[o][i][0]; if(ori[o][i][1]>maxy)maxy=ori[o][i][1]; }
        for(int dx=0;dx+maxx<N;dx++) for(int dy=0;dy+maxy<N;dy++){
            int cells[7][2];
            for(int i=0;i<7;i++){cells[i][0]=ori[o][i][0]+dx;cells[i][1]=ori[o][i][1]+dy;}
            addplace(cells);
        }
    }
    fprintf(stderr,"orientations=%d placements=%d\n",no,np);
    // per-cell lists
    for(int c=0;c<NC;c++) cellcnt[c]=0;
    for(int p=0;p<np;p++) for(int i=0;i<7;i++) cellcnt[plc[p][i]]++;
    for(int c=0;c<NC;c++){ celllist[c]=malloc(sizeof(int)*cellcnt[c]); cellcnt[c]=0; }
    for(int p=0;p<np;p++) for(int i=0;i<7;i++){ int c=plc[p][i]; celllist[c][cellcnt[c]++]=p; }
    int maxcnt=0; for(int c=0;c<NC;c++) if(cellcnt[c]>maxcnt)maxcnt=cellcnt[c];
    fprintf(stderr,"max placements per cell=%d\n",maxcnt);

    // main search
    static uint64_t occ[W];
    static int used[400]; static int nused=0;
    static int best[400]; static int nbest=0;
    static uint64_t bestocc[W];
    // random order buffer
    int *ord=malloc(sizeof(int)*512);

    // initial greedy: random order scan
    // build solution
    int curcount=0;
    // attempt: iterate cells row major; choose random feasible placement
    // We'll do the loop many times with destroy-repair.
    clock_t t0=clock();
    long iters=0;
    double bestscore=0;
    // initial full greedy
    memset(occ,0,sizeof(occ)); nused=0;
    for(int c=0;c<NC;c++){
        if(occ[c>>6]>>(c&63)&1ULL) continue;
        int k=cellcnt[c];
        int start = k>0? rnd(k):0;
        int placed=-1;
        for(int j=0;j<k;j++){
            int p=celllist[c][(start+j)%k];
            int ok=1;
            for(int w=0;w<W;w++) if(occ[w]&plmask[p][w]){ok=0;break;}
            if(ok){placed=p;break;}
        }
        if(placed>=0){
            for(int w=0;w<W;w++) occ[w]|=plmask[placed][w];
            used[nused++]=placed;
        }
    }
    curcount=nused;
    memcpy(bestocc,occ,sizeof(occ)); memcpy(best,used,sizeof(int)*nused); nbest=nused;
    fprintf(stderr,"initial greedy=%d\n",curcount);

    while((double)(clock()-t0)/CLOCKS_PER_SEC < timelimit){
        iters++;
        // destroy: pick random region
        int cx=rnd(N), cy=rnd(N);
        int w=rnd(9)+2, h=rnd(9)+2;
        int x0=cx-w, x1=cx+w, y0=cy-h, y1=cy+h;
        if(x0<0)x0=0; if(y0<0)y0=0; if(x1>N-1)x1=N-1; if(y1>N-1)y1=N-1;
        // remove pieces intersecting region
        int keep=0;
        for(int i=0;i<nused;i++){
            int p=used[i]; int hit=0;
            for(int j=0;j<7;j++){ int c=plc[p][j]; int x=c%N,y=c/N; if(x>=x0&&x<=x1&&y>=y0&&y<=y1){hit=1;break;} }
            if(hit){ for(int w2=0;w2<W;w2++) occ[w2]&=~plmask[p][w2]; }
            else used[keep++]=p;
        }
        nused=keep;
        // repair: scan cells in row-major, random feasible placement
        for(int c=0;c<NC;c++){
            if(occ[c>>6]>>(c&63)&1ULL) continue;
            int k=cellcnt[c];
            int start = k>0? rnd(k):0;
            int placed=-1;
            for(int j=0;j<k;j++){
                int p=celllist[c][(start+j)%k];
                int ok=1;
                for(int w2=0;w2<W;w2++) if(occ[w2]&plmask[p][w2]){ok=0;break;}
                if(ok){placed=p;break;}
            }
            if(placed>=0){
                for(int w2=0;w2<W;w2++) occ[w2]|=plmask[placed][w2];
                used[nused++]=placed;
            }
        }
        if(nused>=curcount || (rnd(1000)<5 && nused>=curcount-1)){
            curcount=nused;
        } else {
            // revert
            for(int i=0;i<nused;i++){ int p=used[i]; for(int w2=0;w2<W;w2++) occ[w2]&=~plmask[p][w2]; }
            nused=0;
            memcpy(occ,bestocc,sizeof(occ));
            for(int w2=0;w2<W;w2++) occ[w2]=bestocc[w2];
            nused=nbest; memcpy(used,best,sizeof(int)*nbest);
            curcount=nbest;
            continue;
        }
        if(nused>nbest){
            nbest=nused; memcpy(best,used,sizeof(int)*nused); memcpy(bestocc,occ,sizeof(occ));
            fprintf(stderr,"best=%d at iter %ld t=%.2f\n",nbest,iters,(double)(clock()-t0)/CLOCKS_PER_SEC);
            // save solution
            FILE*f=fopen("/work/best.txt","w");
            for(int i=0;i<nbest;i++){
                int p=best[i];
                for(int j=0;j<7;j++){ int c=plc[p][j]; fprintf(f,"%d %d ",c%N,c/N); }
                fprintf(f,"\n");
            }
            fclose(f);
        }
    }
    fprintf(stderr,"final best=%d iters=%ld\n",nbest,iters);
    return 0;
}
