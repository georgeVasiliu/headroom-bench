#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define W 47
#define H 47
#define NC (W*H)

static int ORI[8][7][2];
static int NORI, OW[8], OH[8];
static int16_t bd[NC];
static int16_t px[420][7], py[420][7];
static int npc=0;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }
static struct timespec T0;
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return (t.tv_sec-T0.tv_sec)+1e-9*(t.tv_nsec-T0.tv_nsec); }

static void initOri(void){
    int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cur[7][2]; memcpy(cur,P,sizeof(P)); NORI=0;
    for(int r=0;r<4;r++){
        for(int m=0;m<2;m++){
            int tmp[7][2], mx=99,my=99;
            for(int i=0;i<7;i++){ int x=cur[i][0], y=cur[i][1]; if(m)x=-x; tmp[i][0]=x; tmp[i][1]=y; if(x<mx)mx=x; if(y<my)my=y; }
            for(int i=0;i<7;i++){ tmp[i][0]-=mx; tmp[i][1]-=my; }
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(tmp[j][0]<tmp[i][0]||(tmp[j][0]==tmp[i][0]&&tmp[j][1]<tmp[i][1])){int a=tmp[i][0],b=tmp[i][1];tmp[i][0]=tmp[j][0];tmp[i][1]=tmp[j][1];tmp[j][0]=a;tmp[j][1]=b;}
            int dup=0;
            for(int s=0;s<NORI;s++) if(memcmp(ORI[s],tmp,sizeof(tmp))==0){dup=1;break;}
            if(!dup){ memcpy(ORI[NORI],tmp,sizeof(tmp)); NORI++; }
        }
        int nx[7][2];
        for(int i=0;i<7;i++){ nx[i][0]=cur[i][1]; nx[i][1]=-cur[i][0]; }
        memcpy(cur,nx,sizeof(nx));
    }
    for(int o=0;o<NORI;o++){ int wm=0,hm=0; for(int i=0;i<7;i++){ if(ORI[o][i][0]>wm)wm=ORI[o][i][0]; if(ORI[o][i][1]>hm)hm=ORI[o][i][1]; } OW[o]=wm+1; OH[o]=hm+1; }
}

/* ---------- region randomized greedy ---------- */
static uint8_t rb[NC];
static int rx0,rx1,ry0,ry1;
static uint32_t wb[64], wbmask;
static int rw,rh;
static int rfree[1200];
static int nrfree;
static int bestcnt;
static int bestSol[420][3];
static int curSol[420][3];

static inline int cellfree(int r,int c){ return (rb[(r+ry0)*W+(c+rx0)]) && !(wb[r]>>c&1); }

static int enumOpts(int r,int c,int*o_,int*x_,int*y_){
    int n=0;
    int R=r+ry0, C=c+rx0;
    for(int o=0;o<NORI;o++){
        for(int dy=0;dy<OH[o];dy++) for(int dx=0;dx<OW[o];dx++){
            int ox=C-dx, oy=R-dy;
            if(ox<rx0||oy<ry0||ox+OW[o]-1>rx1||oy+OH[o]-1>ry1) continue;
            int cov=0,ok=1;
            for(int i=0;i<7;i++) if(ox+ORI[o][i][0]==C&&oy+ORI[o][i][1]==R) cov=1;
            if(!cov) continue;
            for(int yy=0;yy<OH[o]&&ok;yy++){
                uint32_t m=0;
                for(int i=0;i<7;i++) if(ORI[o][i][1]==yy) m|=1u<<(ox+ORI[o][i][0]-rx0);
                if(wb[oy+yy-ry0]&m) ok=0;
            }
            if(!ok) continue;
            if(n<512){ o_[n]=o;x_[n]=ox;y_[n]=oy;n++; }
        }
    }
    return n;
}

static int optbuf_o[512],optbuf_x[512],optbuf_y[512];

static int greedyRegion(int nsample){
    /* reset */
    for(int r=0;r<rh;r++){ uint32_t m=0; for(int c=0;c<rw;c++) if(rb[(r+ry0)*W+(c+rx0)]) m|=1u<<c; wb[r]=(~m)&wbmask; }
    /* build free list */
    nrfree=0;
    for(int r=0;r<rh;r++) for(int c=0;c<rw;c++) if(rb[(r+ry0)*W+(c+rx0)]) rfree[nrfree++]=r*32+c;
    int placed=0;
    while(nrfree>0){
        /* choose a cell: sample nsample random free cells, pick one with fewest options */
        int bidx=-1, bcnt=1<<30, bo=-1,bx=0,by=0;
        for(int t=0;t<nsample;t++){
            int pick=rndi(nrfree);
            int r=rfree[pick]/32, c=rfree[pick]%32;
            int n=enumOpts(r,c,optbuf_o,optbuf_x,optbuf_y);
            if(n<bcnt){ bcnt=n; bidx=pick; if(n<=1) break; }
        }
        if(bcnt==0){
            /* block this cell */
            int r=rfree[bidx]/32, c=rfree[bidx]%32;
            wb[r]|=1u<<c;
            rfree[bidx]=rfree[--nrfree];
            continue;
        }
        int r=rfree[bidx]/32, c=rfree[bidx]%32;
        int n=enumOpts(r,c,optbuf_o,optbuf_x,optbuf_y);
        if(n==0){ wb[r]|=1u<<c; rfree[bidx]=rfree[--nrfree]; continue; }
        int ch=rndi(n);
        int o=optbuf_o[ch], ox=optbuf_x[ch], oy=optbuf_y[ch];
        curSol[placed][0]=o; curSol[placed][1]=ox; curSol[placed][2]=oy; placed++;
        for(int yy=0;yy<OH[o];yy++){
            uint32_t m=0;
            for(int i=0;i<7;i++) if(ORI[o][i][1]==yy) m|=1u<<(ox+ORI[o][i][0]-rx0);
            wb[oy+yy-ry0]|=m;
        }
        /* rebuild free list */
        nrfree=0;
        for(int rr=0;rr<rh;rr++) for(int cc=0;cc<rw;cc++) if(rb[(rr+ry0)*W+(cc+rx0)] && !((wb[rr]>>cc)&1)) rfree[nrfree++]=rr*32+cc;
    }
    if(placed>bestcnt){ bestcnt=placed; memcpy(bestSol,curSol,sizeof(int)*3*placed); }
    return placed;
}

static int packRegion(int tries,int maxsample){
    rw=rx1-rx0+1; rh=ry1-ry0+1;
    wbmask=(rw>=32)?0xFFFFFFFFu:((1u<<rw)-1);
    bestcnt=0;
    for(int t=0;t<tries;t++){
        int ns=1+rndi(maxsample);
        greedyRegion(ns);
    }
    return bestcnt;
}

static void saveFile(const char*path){
    FILE*f=fopen(path,"w");
    for(int i=0;i<npc;i++){ for(int j=0;j<7;j++) fprintf(f,"%d %d ",px[i][j],py[i][j]); fprintf(f,"\n"); }
    fclose(f);
}
static void loadFile(const char*path){
    FILE*f=fopen(path,"r"); if(!f) return;
    int v[14]; npc=0;
    while(1){
        int got=0;
        for(int i=0;i<14;i++) if(fscanf(f,"%d",&v[i])==1) got++; else break;
        if(got<14) break;
        for(int j=0;j<7;j++){ px[npc][j]=v[2*j]; py[npc][j]=v[2*j+1]; }
        npc++;
    }
    fclose(f);
    memset(bd,-1,sizeof(bd));
    for(int i=0;i<npc;i++) for(int j=0;j<7;j++) bd[py[i][j]*W+px[i][j]]=i;
}

int main(int argc,char**argv){
    double tlimit = argc>1?atof(argv[1]):20.0;
    if(argc>2) rs=strtoull(argv[2],0,10)|1;
    int tries = argc>3?atoi(argv[3]):12;
    int winmin = argc>4?atoi(argv[4]):7;
    int winmax = argc>5?atoi(argv[5]):12;
    const char*initf = argc>6?argv[6]:NULL;
    int maxsample = argc>7?atoi(argv[7]):6;
    clock_gettime(CLOCK_MONOTONIC,&T0);
    initOri();
    int bestNpc=0; static int16_t bpx[420][7], bpy[420][7];
    if(initf){ loadFile(initf); bestNpc=npc; }
    else { fprintf(stderr,"need init file\n"); return 1; }
    fprintf(stderr,"start %d t=%.2f\n",npc,now());
    static int16_t sx[420][7], sy[420][7];
    long long iters=0, acc=0, impr=0;
    while(now()<tlimit){
        iters++;
        int ww=winmin+rndi(winmax-winmin+1), wh=winmin+rndi(winmax-winmin+1);
        int x0=rndi(W-ww+1), y0=rndi(H-wh+1);
        int snpc=npc; memcpy(sx,px,sizeof(px)); memcpy(sy,py,sizeof(py));
        memset(rb,0,sizeof(rb));
        rx0=x0; rx1=x0+ww-1; ry0=y0; ry1=y0+wh-1;
        for(int r=y0;r<y0+wh;r++) for(int c=x0;c<x0+ww;c++) rb[r*W+c]=1;
        int any=1;
        while(any){
            any=0;
            for(int i=0;i<npc;i++){
                if(px[i][0]<0) continue;
                int hit=0;
                for(int j=0;j<7;j++){ if(rb[py[i][j]*W+px[i][j]]){hit=1;break;} }
                if(hit){
                    for(int j=0;j<7;j++){ int x=px[i][j],y=py[i][j]; rb[y*W+x]=1; if(x<rx0)rx0=x; if(x>rx1)rx1=x; if(y<ry0)ry0=y; if(y>ry1)ry1=y; }
                    px[i][0]=-1; any=1;
                }
            }
        }
        int nrem=0, newn=0;
        for(int i=0;i<npc;i++){
            if(px[i][0]<0){ nrem++; continue; }
            if(newn!=i){ memcpy(px[newn],px[i],sizeof(px[i])); memcpy(py[newn],py[i],sizeof(py[i])); }
            newn++;
        }
        npc=newn;
        if(rx1-rx0+1>32){ npc=snpc; memcpy(px,sx,sizeof(px)); memcpy(py,sy,sizeof(py)); continue; }
        int k=packRegion(tries,maxsample);
        if(k>=nrem){
            acc++; if(k>nrem) impr++;
            for(int i=0;i<k;i++){
                int o=bestSol[i][0], ox=bestSol[i][1], oy=bestSol[i][2];
                for(int j=0;j<7;j++){ px[npc][j]=ox+ORI[o][j][0]; py[npc][j]=oy+ORI[o][j][1]; }
                npc++;
            }
            if(npc>bestNpc){ bestNpc=npc; saveFile("cur4.txt"); fprintf(stderr,"best %d iter %lld t=%.2f\n",npc,iters,now()); }
        } else {
            npc=snpc; memcpy(px,sx,sizeof(px)); memcpy(py,sy,sizeof(py));
        }
    }
    fprintf(stderr,"final %d iters %lld acc %lld impr %lld t=%.2f\n",bestNpc,iters,acc,impr,now());
    npc=bestNpc; saveFile("final4.txt");
    return 0;
}
