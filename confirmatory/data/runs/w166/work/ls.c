#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define CELLS (N*N)
#define NP 7
static int base[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int orient[8][7][2]; static int norient=0;
static int pl[20000][7]; static int npl=0;
static int *cstart,*clist; /* CSR cell->placements */
static int occ[CELLS];   /* placement id or -1 */
static int alive[20000];
static int active[20000]; static int nactive=0; static int apos[20000];
static int unc[CELLS]; static int nunc=0; static int upos[CELLS];
static int mark[20000]; static int stamp=0;
static int best=0;
static int bestset[400], nbestset=0;

static void norm(int p[7][2]) {
    int mx=1000,my=1000;
    for(int i=0;i<7;i++){ if(p[i][0]<mx)mx=p[i][0]; if(p[i][1]<my)my=p[i][1]; }
    for(int i=0;i<7;i++){ p[i][0]-=mx; p[i][1]-=my; }
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
        if(p[j][0]<p[i][0] || (p[j][0]==p[i][0] && p[j][1]<p[i][1])){
            int a=p[i][0],b=p[i][1]; p[i][0]=p[j][0]; p[i][1]=p[j][1]; p[j][0]=a; p[j][1]=b; }
}
static int same(int a[7][2], int b[7][2]){
    for(int i=0;i<7;i++) if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1]) return 0; return 1;
}
static void genorients(){
    int cur[7][2], tmp[7][2]; memcpy(cur, base, sizeof(cur));
    for(int r=0;r<4;r++){
        int nx[7][2];
        for(int i=0;i<7;i++){ nx[i][0]=cur[i][1]; nx[i][1]=-cur[i][0]; }
        memcpy(cur,nx,sizeof(cur));
        for(int refl=0;refl<2;refl++){
            for(int i=0;i<7;i++){ tmp[i][0]= refl? -cur[i][0]:cur[i][0]; tmp[i][1]=cur[i][1]; }
            norm(tmp); int dup=0;
            for(int k=0;k<norient;k++) if(same(orient[k],tmp)) dup=1;
            if(!dup){ memcpy(orient[norient],tmp,sizeof(tmp)); norient++; }
        }
    }
}
static void add_unc(int c){ upos[c]=nunc; unc[nunc++]=c; }
static void del_unc(int c){ int p=upos[c]; int last=unc[--nunc]; unc[p]=last; upos[last]=p; }
static void add_act(int p){ apos[p]=nactive; active[nactive++]=p; alive[p]=1; }
static void del_act(int p){ int k=apos[p]; int last=active[--nactive]; active[k]=last; apos[last]=k; alive[p]=0; }

static void place(int p){
    for(int i=0;i<NP;i++){ int c=pl[p][i]; occ[c]=p; if(upos[c]>=0 && upos[c]<nunc && unc[upos[c]]==c) del_unc(c); }
    add_act(p);
}
static void unplace(int p){
    for(int i=0;i<NP;i++){ int c=pl[p][i]; occ[c]=-1; add_unc(c); }
    del_act(p);
}
static void save_best(int score){
    if(score<=best) return;
    best=score; nbestset=nactive; memcpy(bestset,active,nactive*sizeof(int));
    FILE*f=fopen("sol_ls.txt","w");
    for(int k=0;k<nactive;k++){
        int p=active[k];
        for(int i=0;i<NP;i++){ int c=pl[p][i]; fprintf(f,"%d %d ",c/N,c%N); }
        fprintf(f,"\n");
    }
    fclose(f);
    fprintf(stderr,"best=%d\n",best);
}

int main(int argc,char**argv){
    double tlimit=atof(argv[1]); unsigned seed=argc>2?(unsigned)atoi(argv[2]):1u;
    genorients();
    for(int o=0;o<norient;o++){
        int mx=0,my=0;
        for(int i=0;i<7;i++){ if(orient[o][i][0]>mx)mx=orient[o][i][0]; if(orient[o][i][1]>my)my=orient[o][i][1]; }
        for(int dx=0;dx+mx<N;dx++) for(int dy=0;dy+my<N;dy++){
            for(int i=0;i<7;i++){ int x=dx+orient[o][i][0], y=dy+orient[o][i][1]; pl[npl][i]=x*N+y; }
            npl++;
        }
    }
    /* CSR */
    int *cnt=calloc(CELLS,sizeof(int));
    for(int p=0;p<npl;p++) for(int i=0;i<NP;i++) cnt[pl[p][i]]++;
    cstart=calloc(CELLS+1,sizeof(int));
    for(int c=0;c<CELLS;c++) cstart[c+1]=cstart[c]+cnt[c];
    clist=malloc(cstart[CELLS]*sizeof(int));
    int *fill=calloc(CELLS,sizeof(int));
    for(int p=0;p<npl;p++) for(int i=0;i<NP;i++){ int c=pl[p][i]; clist[cstart[c]+fill[c]++]=p; }
    free(cnt); free(fill);
    double t0=(double)clock()/CLOCKS_PER_SEC;
    srand(seed);
    long iters=0;
    while(1){
        if(((iters&1023)==0) && (double)clock()/CLOCKS_PER_SEC-t0>tlimit) break;
        /* init empty */
        for(int c=0;c<CELLS;c++) occ[c]=-1;
        nunc=0; for(int c=0;c<CELLS;c++) add_unc(c);
        nactive=0;
        /* greedy random fill */
        while(nunc>0){
            int u=unc[rand()%nunc];
            int s=cstart[u], e=cstart[u+1];
            /* pick a random conflict-free placement */
            int cands[200], nc=0;
            for(int k=s;k<e;k++){ int p=clist[k]; int ok=1;
                for(int i=0;i<NP;i++) if(occ[pl[p][i]]>=0){ ok=0; break; }
                if(ok) cands[nc++]=p; }
            if(nc==0){ /* skip this cell */ del_unc(u); /* mark as skipped: put at end */
                 /* to avoid infinite loop, remove permanently */
                 continue; }
            place(cands[rand()%nc]);
        }
        save_best(nactive);
        /* local search */
        long step=0;
        while(1){
            step++; iters++;
            if((step&255)==0 && (double)clock()/CLOCKS_PER_SEC-t0>tlimit) break;
            if(nunc==0) { save_best(nactive); break; }
            int u=unc[rand()%nunc];
            int s=cstart[u], e=cstart[u+1];
            if(s==e) continue;
            int bestdelta=-1000, bestp=-1, ties=0;
            stamp++;
            /* evaluate */
            for(int k=s;k<e;k++){
                int p=clist[k]; int nc=0;
                for(int i=0;i<NP;i++){ int q=occ[pl[p][i]]; if(q>=0 && mark[q]!=stamp){ mark[q]=stamp; nc++; } }
                int delta=1-nc;
                if(delta>bestdelta){ bestdelta=delta; bestp=p; ties=1; }
                else if(delta==bestdelta){ ties++; if(rand()%ties==0) bestp=p; }
            }
            if(bestdelta<0 && (rand()%100)<20){
                /* random walk: choose random candidate */
                bestp=clist[s+rand()%(e-s)];
            }
            /* apply: remove conflicts */
            stamp++;
            int conf[8], ncf=0;
            for(int i=0;i<NP;i++){ int q=occ[pl[bestp][i]]; if(q>=0 && mark[q]!=stamp){ mark[q]=stamp; conf[ncf++]=q; } }
            for(int i=0;i<ncf;i++) unplace(conf[i]);
            place(bestp);
            save_best(nactive);
        }
        /* restart with perturbation from best */
        /* restore best set */
        for(int c=0;c<CELLS;c++) occ[c]=-1;
        nunc=0; for(int c=0;c<CELLS;c++) add_unc(c);
        nactive=0;
        int keep = (int)(nbestset*0.9);
        for(int k=0;k<nbestset;k++){
            if(k>=keep && (rand()%100)<50) continue;
            int p=bestset[k];
            int ok=1;
            for(int i=0;i<NP;i++) if(occ[pl[p][i]]>=0){ ok=0; break; }
            if(ok) place(p);
        }
        /* greedy fill */
        while(nunc>0){
            int u=unc[rand()%nunc];
            int s=cstart[u], e=cstart[u+1];
            int cands[200], nc=0;
            for(int k=s;k<e;k++){ int p=clist[k]; int ok=1;
                for(int i=0;i<NP;i++) if(occ[pl[p][i]]>=0){ ok=0; break; }
                if(ok) cands[nc++]=p; }
            if(nc==0){ del_unc(u); continue; }
            place(cands[rand()%nc]);
        }
        save_best(nactive);
    }
    fprintf(stderr,"final best=%d iters=%ld\n",best,iters);
    return 0;
}
