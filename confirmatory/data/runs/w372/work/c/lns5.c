#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#ifndef BW
#define BW 47
#endif
#ifndef BH
#define BH 47
#endif
#define W BW
#define H BH
#define NC (W*H)

static int ORI[8][7][2];
static int NORI;
static int OW[8],OH[8];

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

/* region packer: region = cells with rb[i]==1, all free. bbox [rx0,rx1]x[ry0,ry1] */
static uint8_t rb[NC];
static int rx0,rx1,ry0,ry1;
static uint32_t wb[64];
static uint32_t wbmask;
static int wplaced, wholes, wbest;
static int wcur[420][3];
static int wbestSol[420][3];
static long long wnodes, wlimit;
static int wstopped;
static int wrem;

static int wfirstEmpty(void){
    for(int r=0;r<=ry1-ry0;r++){
        uint32_t b=wb[r];
        if(b!=wbmask){ uint32_t inv=(~b)&wbmask; return r*32+__builtin_ctz(inv); }
    }
    return -1;
}

static void wdfs(void){
    if(wstopped) return;
    if(++wnodes>wlimit){ wstopped=1; return; }
    if(wplaced>wbest){ wbest=wplaced; memcpy(wbestSol,wcur,sizeof(int)*3*wplaced); }
    if(wplaced + (wrem - 7*wplaced - wholes)/7 <= wbest) return;
    int k=wfirstEmpty();
    if(k<0) return;
    int r=k/32, c=k%32;
    int R=r+ry0, C=c+rx0;
    for(int o=0;o<NORI;o++){
        for(int dy=0;dy<OH[o];dy++) for(int dx=0;dx<OW[o];dx++){
            int ox=C-dx, oy=R-dy;
            if(ox<rx0||oy<ry0||ox+OW[o]-1>rx1||oy+OH[o]-1>ry1) continue;
            int cov=0,ok=1; uint32_t ms[8]; int rr[8]; int nr=0;
            for(int i=0;i<7;i++) if(ox+ORI[o][i][0]==C && oy+ORI[o][i][1]==R) cov=1;
            if(!cov) continue;
            for(int yy=0;yy<OH[o]&&ok;yy++){
                uint32_t m=0; int has=0;
                for(int i=0;i<7;i++) if(ORI[o][i][1]==yy){ m|=1u<<(ox+ORI[o][i][0]-rx0); has=1; }
                if(has){ if(wb[oy+yy-ry0]&m){ok=0;break;} rr[nr]=oy+yy-ry0; ms[nr]=m; nr++; }
            }
            if(!ok) continue;
            for(int j=0;j<nr;j++) wb[rr[j]]|=ms[j];
            wcur[wplaced][0]=o; wcur[wplaced][1]=ox; wcur[wplaced][2]=oy; wplaced++;
            wdfs();
            wplaced--;
            for(int j=0;j<nr;j++) wb[rr[j]]&=~ms[j];
            if(wstopped) return;
        }
    }
    wb[r]|=(1u<<c); wholes++;
    wdfs();
    wholes--;
    wb[r]&=~(1u<<c);
}

static int packRegion(long long nodelimit){
    wbmask=0;
    int ww=rx1-rx0+1, wh=ry1-ry0+1;
    for(int r=0;r<wh;r++){
        uint32_t m=0;
        for(int c=0;c<ww;c++){ if(rb[(r+ry0)*W+(c+rx0)]) m|=1u<<c; }
        wb[r]=~m; wbmask|=m;
    }
    wbmask = (ww>=32)?0xFFFFFFFFu:((1u<<ww)-1);
    /* careful: blocked bits must be set within mask */
    for(int r=0;r<wh;r++){ uint32_t m=0; for(int c=0;c<ww;c++) if(rb[(r+ry0)*W+(c+rx0)]) m|=1u<<c; wb[r]=(~m)&wbmask; }
    wrem=0; for(int r=ry0;r<=ry1;r++) for(int c=rx0;c<=rx1;c++) if(rb[r*W+c]) wrem++;
    wplaced=0;wholes=0;wbest=0;wnodes=0;wlimit=nodelimit;wstopped=0;
    wdfs();
    return wbest;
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
}
static void saveFile(const char*path){
    FILE*f=fopen(path,"w");
    for(int i=0;i<npc;i++){
        for(int j=0;j<7;j++) fprintf(f,"%d %d ",px[i][j],py[i][j]);
        fprintf(f,"\n");
    }
    fclose(f);
}

int main(int argc,char**argv){
    double tlimit = argc>1?atof(argv[1]):20.0;
    if(argc>2) rs=strtoull(argv[2],0,10)|1;
    long long nodewin = argc>3?atoll(argv[3]):20000;
    int winmin = argc>4?atoi(argv[4]):8;
    int winmax = argc>5?atoi(argv[5]):13;
    const char*initf = argc>6?argv[6]:NULL;
    clock_gettime(CLOCK_MONOTONIC,&T0);
    initOri();
    int bestNpc=0; static int16_t bpx[420][7], bpy[420][7];
    int tries=0;
    double gtime = initf?0.0:tlimit*0.25;
    if(initf){ loadFile(initf); bestNpc=npc; memcpy(bpx,px,sizeof(px)); memcpy(bpy,py,sizeof(py)); fprintf(stderr,"loaded %d\n",npc); }
    while(!initf){
        tries++;
        memset(bd,-1,sizeof(bd)); npc=0;
        static int cells[NC]; for(int i=0;i<NC;i++) cells[i]=i;
        for(int i=NC-1;i>0;i--){int j=rndi(i+1);int t=cells[i];cells[i]=cells[j];cells[j]=t;}
        for(int ci=0;ci<NC;ci++){
            int k=cells[ci]; int r=k/W,c=k%W;
            if(bd[k]>=0) continue;
            int ord[8]; for(int i=0;i<NORI;i++)ord[i]=i;
            for(int i=NORI-1;i>0;i--){int j=rndi(i+1);int t=ord[i];ord[i]=ord[j];ord[j]=t;}
            int done=0;
            for(int oi=0;oi<NORI&&!done;oi++){
                int o=ord[oi];
                int co[7]; for(int i=0;i<7;i++)co[i]=i;
                for(int i=6;i>0;i--){int j=rndi(i+1);int t=co[i];co[i]=co[j];co[j]=t;}
                for(int ci2=0;ci2<7&&!done;ci2++){
                    int i=co[ci2];
                    int ox=c-ORI[o][i][0], oy=r-ORI[o][i][1];
                    if(ox<0||oy<0||ox+OW[o]>W||oy+OH[o]>H) continue;
                    int ok=1;
                    for(int j=0;j<7;j++){ if(bd[(oy+ORI[o][j][1])*W+ox+ORI[o][j][0]]>=0){ok=0;break;} }
                    if(!ok) continue;
                    for(int j=0;j<7;j++){ int x=ox+ORI[o][j][0], y=oy+ORI[o][j][1]; bd[y*W+x]=npc; px[npc][j]=x; py[npc][j]=y; }
                    npc++; done=1;
                }
            }
        }
        if(npc>bestNpc){ bestNpc=npc; memcpy(bpx,px,sizeof(px)); memcpy(bpy,py,sizeof(py)); }
        if(now()>gtime||tries>5000) break;
    }
    npc=bestNpc; memcpy(px,bpx,sizeof(bpx)); memcpy(py,bpy,sizeof(bpy));
    memset(bd,-1,sizeof(bd));
    for(int i=0;i<npc;i++) for(int j=0;j<7;j++) bd[py[i][j]*W+px[i][j]]=i;
    fprintf(stderr,"greedy best %d (tries %d) t=%.2f\n",npc,tries,now());
    saveFile("cur.txt");

    static int16_t sx[420][7], sy[420][7];
    long long iters=0, acc=0;
    while(now()<tlimit){
        iters++;
        int ww=winmin+rndi(winmax-winmin+1), wh=winmin+rndi(winmax-winmin+1);
        if(ww>W)ww=W; if(wh>H)wh=H;
        int x0=rndi(W-ww+1), y0=rndi(H-wh+1);
        int snpc=npc; memcpy(sx,px,sizeof(px)); memcpy(sy,py,sizeof(py));
        /* build region */
        memset(rb,0,sizeof(rb));
        rx0=x0; rx1=x0+ww-1; ry0=y0; ry1=y0+wh-1;
        for(int r=y0;r<y0+wh;r++) for(int c=x0;c<x0+ww;c++) rb[r*W+c]=1;
        /* remove intersecting pieces, extend region to include all their cells */
        int any=1;
        while(any){
            any=0;
            for(int i=0;i<npc;i++){
                if(px[i][0]<0) continue; /* already removed marker */
                int hit=0;
                for(int j=0;j<7;j++){ if(rb[py[i][j]*W+px[i][j]]){hit=1;break;} }
                if(hit){
                    for(int j=0;j<7;j++){ int x=px[i][j],y=py[i][j]; rb[y*W+x]=1; if(x<rx0)rx0=x; if(x>rx1)rx1=x; if(y<ry0)ry0=y; if(y>ry1)ry1=y; }
                    px[i][0]=-1; any=1;
                }
            }
        }
        int nrem=0;
        int newn=0;
        for(int i=0;i<npc;i++){
            if(px[i][0]<0){ nrem++; continue; }
            if(newn!=i){ memcpy(px[newn],px[i],sizeof(px[i])); memcpy(py[newn],py[i],sizeof(py[i])); }
            newn++;
        }
        npc=newn;
        memset(bd,-1,sizeof(bd));
        for(int i=0;i<npc;i++) for(int j=0;j<7;j++) bd[py[i][j]*W+px[i][j]]=i;
        if(rx1-rx0+1>32){ /* too wide, revert */ npc=snpc; memcpy(px,sx,sizeof(px)); memcpy(py,sy,sizeof(py)); continue; }
        int k=packRegion(nodewin);
        if(k>=nrem || (k==nrem-1 && (rnd()%25)==0)){
            acc++;
            for(int i=0;i<k;i++){
                int o=wbestSol[i][0], ox=wbestSol[i][1], oy=wbestSol[i][2];
                for(int j=0;j<7;j++){ px[npc][j]=ox+ORI[o][j][0]; py[npc][j]=oy+ORI[o][j][1]; }
                npc++;
            }
            if(npc>bestNpc){ bestNpc=npc; saveFile("cur.txt"); fprintf(stderr,"best %d iter %lld t=%.2f\n",npc,iters,now()); }
        } else {
            npc=snpc; memcpy(px,sx,sizeof(px)); memcpy(py,sy,sizeof(py));
        }
        /* periodic full reindex of bd not needed */
        if(iters%20000==0) fprintf(stderr,"iter %lld npc %d acc %lld t=%.2f\n",iters,npc,acc,now());
    }
    fprintf(stderr,"final %d iters %lld acc %lld t=%.2f\n",bestNpc,iters,acc,now());
    npc=bestNpc; saveFile("final.txt");
    return 0;
}
