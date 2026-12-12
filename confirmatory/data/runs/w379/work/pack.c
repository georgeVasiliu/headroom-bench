#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXPL 17000
#define MAXP  320

static const int ORI[8][7][2]={
{{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}},
{{0,0},{0,1},{0,2},{0,3},{1,2},{2,2},{2,3}},
{{0,0},{0,1},{1,1},{2,0},{2,1},{2,2},{2,3}},
{{0,0},{0,2},{1,0},{1,1},{1,2},{2,0},{3,0}},
{{0,0},{0,2},{1,0},{1,1},{1,2},{2,2},{3,2}},
{{0,0},{1,0},{2,0},{2,1},{2,2},{3,0},{3,2}},
{{0,2},{0,3},{1,2},{2,0},{2,1},{2,2},{2,3}},
{{0,2},{1,2},{2,0},{2,1},{2,2},{3,0},{3,2}}
};

static int PL[MAXPL][7];
static int npl=0;
static int cellStart[NC+1];
static int *cellList=NULL;
static int occ[NC];
static int pieces[MAXP][7];
static int npieces=0;
static unsigned int rngstate=2463534242u;
static inline unsigned int rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>17; rngstate^=rngstate<<5; return rngstate;}

static double tnow(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static double T0;
static double TLIMIT=45.0;

static void save(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<npieces;i++){
        for(int k=0;k<7;k++){ int c=pieces[i][k]; fprintf(f,"%d %d%s",c%N,c/N,(k==6)?"\n":" "); }
    }
    fclose(f);
}

static void build(void){
    for(int o=0;o<8;o++){
        int mx=0,my=0;
        for(int k=0;k<7;k++){ if(ORI[o][k][0]>mx)mx=ORI[o][k][0]; if(ORI[o][k][1]>my)my=ORI[o][k][1]; }
        int w=mx+1,h=my+1;
        for(int oy=0;oy+h<=N;oy++) for(int ox=0;ox+w<=N;ox++){
            for(int k=0;k<7;k++) PL[npl][k]=(oy+ORI[o][k][1])*N+(ox+ORI[o][k][0]);
            npl++;
        }
    }
    // CSR cell -> placements
    for(int i=0;i<NC;i++) cellStart[i]=0;
    for(int p=0;p<npl;p++) for(int k=0;k<7;k++) cellStart[PL[p][k]]++;
    int s=0;
    for(int i=0;i<NC;i++){ int c=cellStart[i]; cellStart[i]=s; s+=c; }
    cellStart[NC]=s;
    cellList=malloc(sizeof(int)*s);
    int *fill=malloc(sizeof(int)*NC);
    memcpy(fill,cellStart,sizeof(int)*NC);
    for(int p=0;p<npl;p++) for(int k=0;k<7;k++) cellList[fill[PL[p][k]]++]=p;
    free(fill);
}

static void clearAll(void){ for(int i=0;i<NC;i++) occ[i]=-1; npieces=0; }
static void addPiece(int cells[7]){ for(int k=0;k<7;k++){ occ[cells[k]]=npieces; pieces[npieces][k]=cells[k]; } npieces++; }
static void removePieceAt(int c){
    int pi=occ[c];
    if(pi<0) return;
    for(int k=0;k<7;k++) occ[pieces[pi][k]]=-1;
    npieces--;
    if(pi!=npieces){
        memcpy(pieces[pi],pieces[npieces],sizeof(int)*7);
        for(int k=0;k<7;k++) occ[pieces[pi][k]]=pi;
    }
}

/* ---- window search ---- */
static uint64_t LM[900];
static int LMcell[900][7];
static int nLM;
static int lopStart[65];
static int lopIdx[4000];
static uint64_t fullmask;
static int bestw,bestn;
static uint64_t bestset[20], curset[20];
static int curn;
static long nodes,nodelimit;

static void dfs(uint64_t cov,int cur){
    if(cur>bestw){ bestw=cur; bestn=curn; memcpy(bestset,curset,8*curn); }
    int rem=__builtin_popcountll((~cov)&fullmask);
    if(cur+rem/7<=bestw) return;
    if(++nodes>nodelimit) return;
    int bi=-1,bc=1000;
    uint64_t u=(~cov)&fullmask;
    while(u){
        int i=__builtin_ctzll(u); u&=u-1;
        int c=0;
        for(int k=lopStart[i];k<lopStart[i+1];k++) if((LM[lopIdx[k]]&cov)==0){ c++; if(c>=bc) break; }
        if(c<bc){ bc=c; bi=i; if(c==0) break; }
    }
    if(bi<0) return;
    if(bc>0){
        for(int k=lopStart[bi];k<lopStart[bi+1];k++){
            uint64_t m=LM[lopIdx[k]];
            if(m&cov) continue;
            curset[curn++]=m;
            dfs(cov|m,cur+1);
            curn--;
            if(nodes>nodelimit) return;
        }
    }
    dfs(cov|(1ULL<<bi),cur); /* leave cell empty */
}

static int WX,WY,WW,WH;

static int tryWindow(int x0,int y0,int w,int h,int removed){
    WX=x0;WY=y0;WW=w;WH=h;
    fullmask = (w*h==64)? ~0ULL : ((1ULL<<(w*h))-1);
    nLM=0;
    for(int o=0;o<8;o++){
        int mx=0,my=0;
        for(int k=0;k<7;k++){ if(ORI[o][k][0]>mx)mx=ORI[o][k][0]; if(ORI[o][k][1]>my)my=ORI[o][k][1]; }
        int pw=mx+1,ph=my+1;
        if(pw>w||ph>h) continue;
        for(int oy=0;oy+ph<=h;oy++) for(int ox=0;ox+pw<=w;ox++){
            uint64_t m=0;
            for(int k=0;k<7;k++){
                int lx=ox+ORI[o][k][0], ly=oy+ORI[o][k][1];
                m|=1ULL<<(ly*w+lx);
                LMcell[nLM][k]=(y0+ly)*N+(x0+lx);
            }
            LM[nLM]=m; nLM++;
        }
    }
    /* CSR local cell -> placements */
    int cnt[64]; memset(cnt,0,sizeof(int)*w*h);
    for(int i=0;i<nLM;i++) for(int k=0;k<7;k++){ int b=__builtin_ctzll(LM[i]>>0); (void)b; break; }
    for(int i=0;i<nLM;i++){ uint64_t m=LM[i]; while(m){ int b=__builtin_ctzll(m); m&=m-1; cnt[b]++; } }
    int s=0;
    for(int i=0;i<w*h;i++){ int c=cnt[i]; lopStart[i]=s; s+=c; }
    lopStart[w*h]=s;
    int fill2[64]; memcpy(fill2,lopStart,sizeof(int)*w*h);
    for(int i=0;i<nLM;i++){ uint64_t m=LM[i]; while(m){ int b=__builtin_ctzll(m); m&=m-1; lopIdx[fill2[b]++]=i; } }
    bestw=0;bestn=0;curn=0;nodes=0;
    dfs(0,0);
    if(bestw>removed || (bestw==removed && (rnd()&1))){
        for(int i=0;i<bestn;i++){
            uint64_t m=bestset[i];
            int cells[7]; int t=0;
            /* recover global cells: find matching LM entry */
            for(int j=0;j<nLM;j++) if(LM[j]==m){ for(int k=0;k<7;k++) cells[k]=LMcell[j][k]; break; }
            (void)t;
            addPiece(cells);
        }
        return 1;
    }
    return 0;
}

int main(int argc,char**argv){
    T0=tnow();
    if(argc>1) TLIMIT=atof(argv[1]);
    if(argc>2) rngstate=(unsigned)atoi(argv[2])*2654435761u+12345u;
    build();
    /* greedy init */
    clearAll();
    int order[NC];
    for(int i=0;i<NC;i++) order[i]=i;
    for(int i=NC-1;i>0;i--){ int j=rnd()%(i+1); int t=order[i];order[i]=order[j];order[j]=t; }
    for(int oi=0;oi<NC;oi++){
        int c=order[oi];
        if(occ[c]>=0) continue;
        int s=cellStart[c],e=cellStart[c+1];
        int st=s+(int)(rnd()%(unsigned)(e-s));
        for(int k=0;k<e-s;k++){
            int p=cellList[s+((st-s+k)%(e-s))];
            int ok=1;
            for(int q=0;q<7;q++) if(occ[PL[p][q]]>=0){ ok=0; break; }
            if(ok){ addPiece(PL[p]); break; }
        }
    }
    int best=npieces;
    save("sol_best.txt");
    fprintf(stderr,"init %d\n",npieces);
    long iters=0,improves=0;
    while(1){
        if((iters&255)==0 && tnow()-T0>TLIMIT) break;
        iters++;
        /* choose window */
        int w,h;
        unsigned r=rnd()%100;
        if(r<55){ w=6+rnd()%3; h=6+rnd()%3; }
        else if(r<75){ w=3+rnd()%3; h=10+rnd()%6; if(w*h>64){int t=w;w=h;h=t;} }
        else if(r<90){ w=10+rnd()%6; h=3+rnd()%3; if(w*h>64){int t=w;w=h;h=t;} }
        else { w=2+rnd()%2; h=20+rnd()%11; if(w*h>64){int t=w;w=h;h=t;} }
        if(w>N) w=N; if(h>N) h=N;
        if(w*h>64){ w=8;h=8; }
        int x0=rnd()%(N-w+1), y0=rnd()%(N-h+1);
        /* remove pieces touching window */
        int removed=0;
        for(int y=y0;y<y0+h;y++) for(int x=x0;x<x0+w;x++){
            int c=y*N+x;
            if(occ[c]>=0){ removePieceAt(c); removed++; }
        }
        nodelimit = 2000+ (long)(rnd()%8000);
        int ok=tryWindow(x0,y0,w,h,removed);
        if(!ok){
            /* nothing applied: window is empty now, we must refill at least something */
            /* redo with unlimited-ish nodes and accept any fill */
            nodelimit=200000;
            bestw=0;bestn=0;curn=0;nodes=0;
            /* re-run dfs (masks already built) */
            dfs(0,0);
            for(int i=0;i<bestn;i++){
                uint64_t m=bestset[i]; int cells[7];
                for(int j=0;j<nLM;j++) if(LM[j]==m){ for(int k=0;k<7;k++) cells[k]=LMcell[j][k]; break; }
                addPiece(cells);
            }
        }
        if(npieces>best){ best=npieces; improves++; save("sol_best.txt"); fprintf(stderr,"it %ld best %d\n",iters,best); }
    }
    fprintf(stderr,"final %d iters %ld improves %ld\n",npieces,iters,improves);
    save("sol_best.txt");
    return 0;
}
