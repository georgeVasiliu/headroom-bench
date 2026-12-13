#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXPL 17000
#define MAXP  340
typedef unsigned __int128 u128;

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
static int OBW[8],OBH[8];
static int PL[MAXPL][7];
static int npl=0;
static int cellStart[NC+1];
static int *cellList=NULL;
static int occ[NC];
static int pieces[MAXP][7];
static int npieces=0;
static int bestpieces[MAXP][7], nbest=0;
static unsigned int rngstate=2463534242u;
static inline unsigned int rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>17; rngstate^=rngstate<<5; return rngstate;}
static double tnow(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static double T0, TLIMIT=45.0;

static inline int pc(u128 x){ return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64)); }
static inline int ctz(u128 x){ uint64_t lo=(uint64_t)x; return lo? __builtin_ctzll(lo) : 64+__builtin_ctzll((uint64_t)(x>>64)); }

static void save(const char*fn,int useBest){
    FILE*f=fopen(fn,"w");
    int np = useBest? nbest : npieces;
    for(int i=0;i<np;i++){
        int *pp = useBest? bestpieces[i] : pieces[i];
        for(int k=0;k<7;k++){ int c=pp[k]; fprintf(f,"%d %d%s",c%N,c/N,(k==6)?"\n":" "); }
    }
    fclose(f);
}
static void build(void){
    for(int o=0;o<8;o++){
        int mx=0,my=0;
        for(int k=0;k<7;k++){ if(ORI[o][k][0]>mx)mx=ORI[o][k][0]; if(ORI[o][k][1]>my)my=ORI[o][k][1]; }
        OBW[o]=mx+1; OBH[o]=my+1;
        for(int oy=0;oy+OBH[o]<=N;oy++) for(int ox=0;ox+OBW[o]<=N;ox++){
            for(int k=0;k<7;k++) PL[npl][k]=(oy+ORI[o][k][1])*N+(ox+ORI[o][k][0]);
            npl++;
        }
    }
    for(int i=0;i<NC;i++) cellStart[i]=0;
    for(int p=0;p<npl;p++) for(int k=0;k<7;k++) cellStart[PL[p][k]]++;
    int s=0; for(int i=0;i<NC;i++){ int c=cellStart[i]; cellStart[i]=s; s+=c; } cellStart[NC]=s;
    cellList=malloc(sizeof(int)*s);
    int *fill=malloc(sizeof(int)*NC); memcpy(fill,cellStart,sizeof(int)*NC);
    for(int p=0;p<npl;p++) for(int k=0;k<7;k++) cellList[fill[PL[p][k]]++]=p;
    free(fill);
}
static void clearAll(void){ for(int i=0;i<NC;i++) occ[i]=-1; npieces=0; }
static void addPiece(const int cells[7]){ for(int k=0;k<7;k++){ occ[cells[k]]=npieces; pieces[npieces][k]=cells[k]; } npieces++; }
static void removePieceAt(int c){
    int pi=occ[c]; if(pi<0) return;
    for(int k=0;k<7;k++) occ[pieces[pi][k]]=-1;
    npieces--;
    if(pi!=npieces){ memcpy(pieces[pi],pieces[npieces],sizeof(int)*7); for(int k=0;k<7;k++) occ[pieces[pi][k]]=pi; }
}

static u128 LM[1600];
static int LMcell[1600][7];
static int nLM;
static int lopStart[130];
static int lopIdx[12000];
static u128 fullmask, initcov;
static int bestw,bestn;
static u128 bestset[40], curset[40];
static int curn;
static long nodes,nodelimit;

static void dfs(u128 cov,int cur){
    if(cur>bestw){ bestw=cur; bestn=curn; memcpy(bestset,curset,sizeof(u128)*curn); }
    int rem=pc((~cov)&fullmask);
    if(cur+rem/7<=bestw) return;
    if(++nodes>nodelimit) return;
    int bi=-1,bc=1000;
    u128 u=(~cov)&fullmask;
    while(u){
        int i=ctz(u); u&=u-1;
        int c=0;
        for(int k=lopStart[i];k<lopStart[i+1];k++) if((LM[lopIdx[k]]&cov)==0){ c++; if(c>=bc) break; }
        if(c<bc){ bc=c; bi=i; if(c==0) break; }
    }
    if(bi<0) return;
    if(bc>0){
        int s=lopStart[bi], e=lopStart[bi+1], n=e-s;
        int off=(int)(rnd()%(unsigned)n);
        for(int t=0;t<n;t++){
            u128 m=LM[lopIdx[s+(off+t)%n]];
            if(m&cov) continue;
            curset[curn++]=m;
            dfs(cov|m,cur+1);
            curn--;
            if(nodes>nodelimit) return;
        }
    }
    dfs(cov|((u128)1<<bi),cur);
}

static int regstamp[NC]; static int curstamp=0;
static int solveRegion(int bx,int by,int bw,int bh,int nodelim){
    int area=bw*bh;
    if(area>128) return -1;
    fullmask = (area==128)? ~(u128)0 : (((u128)1<<area)-1);
    nLM=0;
    for(int o=0;o<8;o++){
        if(OBW[o]>bw||OBH[o]>bh) continue;
        for(int oy=0;oy+OBH[o]<=bh;oy++) for(int ox=0;ox+OBW[o]<=bw;ox++){
            u128 m=0; int ok=1;
            for(int k=0;k<7;k++){
                int lx=ox+ORI[o][k][0], ly=oy+ORI[o][k][1];
                int g=(by+ly)*N+(bx+lx);
                if(regstamp[g]!=curstamp){ ok=0; break; }
                m|=(u128)1<<(ly*bw+lx);
                LMcell[nLM][k]=g;
            }
            if(!ok) continue;
            LM[nLM]=m; nLM++;
        }
    }
    int cnt[128]; memset(cnt,0,sizeof(int)*area);
    for(int i=0;i<nLM;i++){ u128 m=LM[i]; while(m){ int b=ctz(m); m&=(m-1); cnt[b]++; } }
    int s=0; for(int i=0;i<area;i++){ int c=cnt[i]; lopStart[i]=s; s+=c; } lopStart[area]=s;
    int fl[128]; memcpy(fl,lopStart,sizeof(int)*area);
    for(int i=0;i<nLM;i++){ u128 m=LM[i]; while(m){ int b=ctz(m); m&=(m-1); lopIdx[fl[b]++]=i; } }
    initcov=0;
    for(int ly=0;ly<bh;ly++) for(int lx=0;lx<bw;lx++) if(regstamp[(by+ly)*N+(bx+lx)]!=curstamp) initcov|=(u128)1<<(ly*bw+lx);
    bestw=0;bestn=0;curn=0;nodes=0;nodelimit=nodelim;
    dfs(initcov,0);
    return bestw;
}


/* ================= torus tiling search ================= */
#define TW 14
#define TH 7
#define TC (TW*TH)
static u128 tLM[900];
static int tLo[900],tLx[900],tLy[900];
static int tnLM;
static int tlopStart[TC+1], tlopIdx[7000];
static u128 tfull;
static u128 tsol[20]; static int tnsol;
static u128 tcur[20]; static int tcn;
static long tnodes, tnodelim;

static int tdfs(u128 cov){
    if(cov==tfull){ tnsol=tcn; memcpy(tsol,tcur,sizeof(u128)*tcn); return 1; }
    if(++tnodes>tnodelim) return 0;
    int bi=-1,bc=1000;
    u128 u=(~cov)&tfull;
    while(u){
        int i=ctz(u); u&=u-1;
        int c=0;
        for(int k=tlopStart[i];k<tlopStart[i+1];k++) if((tLM[tlopIdx[k]]&cov)==0){ c++; if(c>=bc) break; }
        if(c<bc){ bc=c; bi=i; if(c==0) break; }
    }
    if(bi<0||bc==0) return 0;
    int s=tlopStart[bi],e=tlopStart[bi+1],n=e-s;
    int off=(int)(rnd()%(unsigned)n);
    for(int t=0;t<n;t++){
        int idx=tlopIdx[s+(off+t)%n];
        u128 m=tLM[idx];
        if(m&cov) continue;
        tcur[tcn++]=m;
        if(tdfs(cov|m)) return 1;
        tcn--;
        if(tnodes>tnodelim) return 0;
    }
    return 0;
}

static int findTorus(void){
    tnLM=0;
    for(int o=0;o<8;o++){
        for(int oy=0;oy<TH;oy++) for(int ox=0;ox<TW;ox++){
            u128 m=0;
            for(int k=0;k<7;k++){
                int x=((ox+ORI[o][k][0])%TW+TW)%TW;
                int y=((oy+ORI[o][k][1])%TH+TH)%TH;
                m|=(u128)1<<(y*TW+x);
            }
            if(pc(m)!=7) continue;
            tLM[tnLM]=m; tLo[tnLM]=o; tLx[tnLM]=ox; tLy[tnLM]=oy; tnLM++;
        }
    }
    int cnt[TC]; memset(cnt,0,sizeof(int)*TC);
    for(int i=0;i<tnLM;i++){ u128 m=tLM[i]; while(m){ int b=ctz(m); m&=(m-1); cnt[b]++; } }
    int s=0; for(int i=0;i<TC;i++){ int c=cnt[i]; tlopStart[i]=s; s+=c; } tlopStart[TC]=s;
    int fl[TC]; memcpy(fl,tlopStart,sizeof(int)*TC);
    for(int i=0;i<tnLM;i++){ u128 m=tLM[i]; while(m){ int b=ctz(m); m&=(m-1); tlopIdx[fl[b]++]=i; } }
    tfull = (((u128)1<<TC)-1);
    tnsol=0;tcn=0;tnodes=0;tnodelim=20000000;
    return tdfs(0);
}

/* pattern pieces in fundamental coords */
static int patN;
static int patCells[64][7][2];
static void buildPattern(int mirror){
    patN=0;
    for(int i=0;i<tnsol;i++){
        u128 m=tsol[i];
        int idx=-1;
        for(int j=0;j<tnLM;j++) if(tLM[j]==m){ idx=j; break; }
        if(idx<0) continue;
        int o=tLo[idx],ox=tLx[idx],oy=tLy[idx];
        for(int k=0;k<7;k++){
            int x=ox+ORI[o][k][0], y=oy+ORI[o][k][1];
            if(mirror) x=-x;
            patCells[patN][k][0]=x; patCells[patN][k][1]=y;
        }
        patN++;
    }
}
static int placePattern(int sx,int sy,int apply){
    int cnt=0;
    static int tmpocc[NC];
    if(apply) for(int i=0;i<NC;i++) tmpocc[i]=-1;
    for(int a=-2;a<=3;a++) for(int b=-2;b<=7;b++){
        for(int p=0;p<patN;p++){
            int cells[7]; int ok=1;
            for(int k=0;k<7;k++){
                int x=patCells[p][k][0]+TW*a+sx, y=patCells[p][k][1]+TH*b+sy;
                if(x<0||x>=N||y<0||y>=N){ ok=0; break; }
                cells[k]=y*N+x;
            }
            if(!ok) continue;
            if(apply){
                for(int k=0;k<7;k++) if(tmpocc[cells[k]]>=0||occ[cells[k]]>=0){ ok=0; break; }
                if(!ok) continue;
                for(int k=0;k<7;k++) tmpocc[cells[k]]=1;
                addPiece(cells);
            }
            cnt++;
        }
    }
    return cnt;
}

static void greedyRepair(void){
    for(int rep=0;rep<NC;rep++){
        int bestc=-1,bestopt=100000;
        int start=(int)(rnd()%NC);
        for(int t=0;t<NC;t++){
            int c=(start+t)%NC;
            if(occ[c]!=-1) continue;
            int cnt=0;
            for(int k=cellStart[c];k<cellStart[c+1];k++){
                int p=cellList[k]; int ok=1;
                for(int q=0;q<7;q++) if(occ[PL[p][q]]!=-1){ ok=0;break; }
                if(ok) cnt++;
            }
            if(cnt<bestopt){ bestopt=cnt; bestc=c; if(cnt<=1) break; }
        }
        if(bestc<0) break;
        if(bestopt==0){ occ[bestc]=-2; continue; }
        int st=cellStart[bestc],e=cellStart[bestc+1];
        int chosen=-1; int r=(int)(rnd()%(unsigned)(e-st));
        for(int k=0;k<e-st;k++){
            int p=cellList[st+((r+k)%(e-st))];
            int ok=1; for(int q=0;q<7;q++) if(occ[PL[p][q]]!=-1){ ok=0;break; }
            if(ok){ chosen=p; break; }
        }
        if(chosen<0){ occ[bestc]=-2; continue; }
        addPiece(PL[chosen]);
    }
    for(int i=0;i<NC;i++) if(occ[i]==-2) occ[i]=-1;
}

int main(int argc,char**argv){
    T0=tnow();
    if(argc>1) TLIMIT=atof(argv[1]);
    if(argc>2) rngstate=(unsigned)atoi(argv[2])*2654435761u+12345u;
    build();
    /* gather candidate phases */
    static int candT[4],candV[4],candX[4000],candY[4000],candC[4000];
    int ncand=0;
    for(int t=0;t<4;t++){
        if(!findTorus()) { fprintf(stderr,"torus fail\n"); continue; }
        for(int v=0;v<2;v++){
            buildPattern(v);
            for(int sx=0;sx<TW;sx++) for(int sy=0;sy<TH;sy++){
                clearAll();
                int c=placePattern(sx,sy,1);
                if(ncand<4000){ candT[ncand]=t;candV[ncand]=v;candX[ncand]=sx;candY[ncand]=sy;candC[ncand]=npieces; ncand++; }
            }
        }
    }
    fprintf(stderr,"cands %d\n",ncand);
    /* greedy repair the best 40 candidates */
    int used[4000]; memset(used,0,sizeof(used));
    nbest=0;
    for(int it=0;it<40;it++){
        int bi=-1,bc=-1;
        for(int i=0;i<ncand;i++) if(!used[i]&&candC[i]>bc){ bc=candC[i]; bi=i; }
        if(bi<0) break;
        used[bi]=1;
        /* rebuild tiling bi: need tiling candT[bi] -- regenerate deterministically is hard; use last tiling */
        break;
    }
    /* simpler: for each tiling/variant keep the best phase, then repair */
    for(int t=0;t<4;t++){
        if(!findTorus()) continue;
        for(int v=0;v<2;v++){
            buildPattern(v);
            int bsx=0,bsy=0,bc=-1;
            for(int sx=0;sx<TW;sx++) for(int sy=0;sy<TH;sy++){
                clearAll(); int c=placePattern(sx,sy,1);
                if(c>bc){ bc=c; bsx=sx; bsy=sy; }
            }
            clearAll(); placePattern(bsx,bsy,1); greedyRepair();
            if(npieces>nbest){ nbest=npieces; memcpy(bestpieces,pieces,sizeof(pieces)); }
            fprintf(stderr,"t%d v%d phase(%d,%d) raw %d -> %d\n",t,v,bsx,bsy,bc,npieces);
        }
    }
    /* also plain greedy restarts */
    for(int r=0;r<8;r++){ greedyRepair(); if(npieces>nbest){ nbest=npieces; memcpy(bestpieces,pieces,sizeof(pieces)); } }
    clearAll();
    for(int i=0;i<nbest;i++) addPiece(bestpieces[i]);
    save("sol_best.txt",1);
    fprintf(stderr,"init %d\n",npieces);
    long iters=0,improves=0,lastimpiter=0;
    static int saved[230][7];
    while(1){
        if((iters&63)==0 && tnow()-T0>TLIMIT) break;
        iters++;
        int kick=0;
        if(iters-lastimpiter>25000){ kick=1; lastimpiter=iters; clearAll(); for(int i=0;i<nbest;i++) addPiece(bestpieces[i]); }
        int hc=-1,nh=0;
        for(int i=0;i<NC;i++) if(occ[i]<0){ nh++; if((int)(rnd()%nh)==0) hc=i; }
        if(hc<0) break;
        int hx=hc%N, hy=hc/N;
        int w,h,x0,y0;
        if(kick){ w=4+(int)(rnd()%2); h=4+(int)(rnd()%2); x0=(int)(rnd()%(N-w+1)); y0=(int)(rnd()%(N-h+1)); }
        else {
        unsigned r=rnd()%100;
        if(r<50){ w=4+rnd()%3; h=4+rnd()%3; }
        else if(r<70){ w=3+rnd()%3; h=8+rnd()%5; }
        else if(r<88){ w=8+rnd()%5; h=3+rnd()%3; }
        else { w=6+rnd()%2; h=6+rnd()%2; }
        if(w>N)w=N; if(h>N)h=N;
        x0=hx-(int)(rnd()%w); y0=hy-(int)(rnd()%h);
        if(x0<0)x0=0; if(y0<0)y0=0;
        if(x0+w>N)x0=N-w; if(y0+h>N)y0=N-h;
        }
        int nsaved=0;
        int rx0=N,ry0=N,rx1=-1,ry1=-1;
        curstamp++;
        for(int y=y0;y<y0+h;y++) for(int x=x0;x<x0+w;x++){ int c=y*N+x; regstamp[c]=curstamp; }
        for(int y=y0;y<y0+h;y++) for(int x=x0;x<x0+w;x++){
            int c=y*N+x;
            if(occ[c]>=0){
                int pi=occ[c];
                memcpy(saved[nsaved],pieces[pi],sizeof(int)*7);
                for(int k=0;k<7;k++) regstamp[saved[nsaved][k]]=curstamp;
                nsaved++;
                removePieceAt(c);
            }
        }
        for(int y=y0;y<y0+h;y++) for(int x=x0;x<x0+w;x++){ if(x<rx0)rx0=x; if(y<ry0)ry0=y; if(x>rx1)rx1=x; if(y>ry1)ry1=y; }
        for(int i=0;i<nsaved;i++) for(int k=0;k<7;k++){ int x=saved[i][k]%N,y=saved[i][k]/N; if(x<rx0)rx0=x; if(y<ry0)ry0=y; if(x>rx1)rx1=x; if(y>ry1)ry1=y; }
        int bw=rx1-rx0+1, bh=ry1-ry0+1;
        int applied=0;
        if(bw*bh<=128){
            int nodelim= kick? 1500000 : (50000+(int)(rnd()%350000));
            int got=solveRegion(rx0,ry0,bw,bh,nodelim);
            if(got>nsaved || (got==nsaved && (rnd()&1)) || (got==nsaved-1 && (rnd()&15)==0) || (kick&&got>=1)){
                for(int i=0;i<bestn;i++){
                    u128 m=bestset[i]; int cells[7];
                    for(int j=0;j<nLM;j++) if(LM[j]==m){ for(int k=0;k<7;k++) cells[k]=LMcell[j][k]; break; }
                    addPiece(cells);
                }
                applied=1;
            }
        }
        if(!applied) for(int i=0;i<nsaved;i++) addPiece(saved[i]);
        if(npieces>nbest){ nbest=npieces; memcpy(bestpieces,pieces,sizeof(pieces)); save("sol_best.txt",1); improves++; lastimpiter=iters;
            fprintf(stderr,"it %ld best %d t=%.1f\n",iters,nbest,tnow()-T0); }
    }
    fprintf(stderr,"final best %d iters %ld improves %ld\n",nbest,iters,improves);
    save("sol_best.txt",1);
    return 0;
}
