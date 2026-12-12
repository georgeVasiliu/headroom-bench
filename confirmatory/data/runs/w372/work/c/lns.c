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

static int8_t bd[NC];      /* piece index or -1 */
static int16_t px[400][7], py[400][7];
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
            /* sort */
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(tmp[j][0]<tmp[i][0]||(tmp[j][0]==tmp[i][0]&&tmp[j][1]<tmp[i][1])){int a=tmp[i][0],b=tmp[i][1];tmp[i][0]=tmp[j][0];tmp[i][1]=tmp[j][1];tmp[j][0]=a;tmp[j][1]=b;}
            int dup=0;
            for(int s=0;s<NORI;s++) if(memcmp(ORI[s],tmp,sizeof(tmp))==0){dup=1;break;}
            if(!dup){ memcpy(ORI[NORI],tmp,sizeof(tmp)); NORI++; }
        }
        int nx[7][2];
        for(int i=0;i<7;i++){ nx[i][0]=cur[i][1]; nx[i][1]=-cur[i][0]; }
        memcpy(cur,nx,sizeof(nx));
    }
}

/* ---------- window packer ---------- */
static int WX0,WY0,WW,WH;
static uint32_t wbmask;
static uint32_t wb[16];
static int wplaced;
static int wholes;
static int wbest;
static int wcur[400][3];   /* ori, dx, dy */
static int wbestSol[400][3];
static long long wnodes, wlimit;
static int wstopped;

static int wfirstEmpty(void){
    for(int r=0;r<WH;r++){
        uint32_t b=wb[r];
        if(b!=wbmask){ uint32_t inv=(~b)&wbmask; return r*WW+__builtin_ctz(inv); }
    }
    return -1;
}

static void wdfs(void){
    if(wstopped) return;
    if(++wnodes>wlimit){ wstopped=1; return; }
    if(wplaced>wbest){ wbest=wplaced; memcpy(wbestSol,wcur,sizeof(int)*3*wplaced); }
    int rem = WW*WH - 7*wplaced - wholes;
    if(wplaced + rem/7 <= wbest) return;
    int k=wfirstEmpty();
    if(k<0) return;
    int r=k/WW, c=k%WW;
    for(int o=0;o<NORI;o++){
        int wmax=0,hmax=0;
        for(int i=0;i<7;i++){ if(ORI[o][i][0]>wmax)wmax=ORI[o][i][0]; if(ORI[o][i][1]>hmax)hmax=ORI[o][i][1]; }
        for(int dy=0;dy<=hmax;dy++) for(int dx=0;dx<=wmax;dx++){
            int ox=c-dx, oy=r-dy;
            if(ox<0||oy<0||ox+wmax>=WW||oy+hmax>=WH) continue;
            int cov=0; uint32_t ms[8]; int rr[8]; int nr=0; int ok=1;
            for(int i=0;i<7;i++){ int x=ox+ORI[o][i][0], y=oy+ORI[o][i][1]; if(x==c&&y==r)cov=1; }
            if(!cov) continue;
            for(int yy=0;yy<=hmax && ok;yy++){
                uint32_t m=0; int has=0;
                for(int i=0;i<7;i++) if(ORI[o][i][1]==yy){ m|=1u<<(ox+ORI[o][i][0]); has=1; }
                if(has){ if(wb[oy+yy]&m){ok=0;break;} rr[nr]=oy+yy; ms[nr]=m; nr++; }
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
    /* skip branch: leave cell empty */
    wb[r]|=(1u<<c); wholes++;
    wdfs();
    wholes--;
    wb[r]&=~(1u<<c);
}

/* pack window, returns count; solution in wbestSol */
static int packWindow(int x0,int y0,int ww,int wh,long long nodelimit){
    WX0=x0;WY0=y0;WW=ww;WH=wh;
    wbmask = (ww>=32)?0xFFFFFFFFu:((1u<<ww)-1);
    memset(wb,0,sizeof(wb));
    wplaced=0;wholes=0;wbest=0;wnodes=0;wlimit=nodelimit;wstopped=0;
    wdfs();
    return wbest;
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
    long long nodewin = argc>3?atoll(argv[3]):200000;
    int winmin = argc>4?atoi(argv[4]):8;
    int winmax = argc>5?atoi(argv[5]):14;
    clock_gettime(CLOCK_MONOTONIC,&T0);
    initOri();
    if(argc>6 && argv[6][0]=='e'){
        long long lim = argc>7?atoll(argv[7]):2000000000LL;
        int k=packWindow(0,0,W,H,lim);
        fprintf(stderr,"EXACT %dx%d -> %d pieces (%d cells) nodes %lld stopped %d t=%.2f\n",W,H,k,7*k,wnodes,wstopped,now());
        npc=k;
        for(int i=0;i<k;i++){ int o=wbestSol[i][0],ox=wbestSol[i][1],oy=wbestSol[i][2];
            for(int j=0;j<7;j++){ px[i][j]=ox+ORI[o][j][0]; py[i][j]=oy+ORI[o][j][1]; } }
        saveFile("exact.txt");
        return 0;
    }
    /* greedy init */
    int bestNpc=0; int16_t bpx[400][7], bpy[400][7];
    int tries=0;
    while(1){
        tries++;
        memset(bd,-1,sizeof(bd)); npc=0;
        int cells[NC]; for(int i=0;i<NC;i++) cells[i]=i;
        for(int i=NC-1;i>0;i--){int j=rndi(i+1);int t=cells[i];cells[i]=cells[j];cells[j]=t;}
        for(int ci=0;ci<NC;ci++){
            int k=cells[ci]; int r=k/W,c=k%W;
            if(bd[k]>=0) continue;
            /* try random orientations/offsets covering (r,c) */
            int ord[8]; for(int i=0;i<NORI;i++)ord[i]=i;
            for(int i=NORI-1;i>0;i--){int j=rndi(i+1);int t=ord[i];ord[i]=ord[j];ord[j]=t;}
            for(int oi=0;oi<NORI;oi++){
                int o=ord[oi]; int wmax=0,hmax=0;
                for(int i=0;i<7;i++){ if(ORI[o][i][0]>wmax)wmax=ORI[o][i][0]; if(ORI[o][i][1]>hmax)hmax=ORI[o][i][1]; }
                /* find orientation cells positions: pick a cell of ori to land on (r,c) */
                int cellord[7]; for(int i=0;i<7;i++)cellord[i]=i;
                for(int i=6;i>0;i--){int j=rndi(i+1);int t=cellord[i];cellord[i]=cellord[j];cellord[j]=t;}
                int done=0;
                for(int ci2=0;ci2<7&&!done;ci2++){
                    int i=cellord[ci2];
                    int ox=c-ORI[o][i][0], oy=r-ORI[o][i][1];
                    if(ox<0||oy<0||ox+wmax>=W||oy+hmax>=H) continue;
                    int ok=1;
                    for(int j=0;j<7;j++){ int x=ox+ORI[o][j][0], y=oy+ORI[o][j][1]; if(bd[y*W+x]>=0){ok=0;break;} }
                    if(!ok) continue;
                    for(int j=0;j<7;j++){ int x=ox+ORI[o][j][0], y=oy+ORI[o][j][1]; bd[y*W+x]=npc; px[npc][j]=x; py[npc][j]=y; }
                    npc++; done=1;
                }
                if(done) break;
            }
        }
        if(npc>bestNpc){ bestNpc=npc; memcpy(bpx,px,sizeof(px)); memcpy(bpy,py,sizeof(py)); char pth[64]; snprintf(pth,64,"greedy_%d.txt",bestNpc); saveFile(pth); }
        if(now()>tlimit*0.3 || tries>2000) break;
    }
    /* restore best greedy */
    npc=bestNpc; memcpy(px,bpx,sizeof(bpx)); memcpy(py,bpy,sizeof(bpy));
    memset(bd,-1,sizeof(bd));
    for(int i=0;i<npc;i++) for(int j=0;j<7;j++) bd[py[i][j]*W+px[i][j]]=i;
    fprintf(stderr,"greedy best %d (tries %d) t=%.2f\n",npc,tries,now());

    /* LNS */
    int16_t sx[400][7], sy[400][7]; int snpc;
    long long iters=0;
    while(now()<tlimit){
        iters++;
        int ww = winmin + rndi(winmax-winmin+1);
        int wh = winmin + rndi(winmax-winmin+1);
        if(ww>W)ww=W; if(wh>H)wh=H;
        int x0=rndi(W-ww+1), y0=rndi(H-wh+1);
        /* snapshot */
        snpc=npc; memcpy(sx,px,sizeof(px)); memcpy(sy,py,sizeof(py));
        int8_t sbd[NC]; memcpy(sbd,bd,sizeof(bd));
        /* remove pieces intersecting window */
        int removed[400]; int nrem=0;
        for(int i=0;i<npc;i++){
            int hit=0;
            for(int j=0;j<7;j++){ int x=px[i][j],y=py[i][j]; if(x>=x0&&x<x0+ww&&y>=y0&&y<y0+wh){hit=1;break;} }
            if(hit){ removed[nrem++]=i; for(int j=0;j<7;j++) bd[py[i][j]*W+px[i][j]]=-1; }
        }
        /* compact pieces */
        int newn=0;
        for(int i=0;i<npc;i++){
            int isrem=0; for(int j=0;j<nrem;j++) if(removed[j]==i){isrem=1;break;}
            if(!isrem){ memcpy(px[newn],px[i],sizeof(px[i])); memcpy(py[newn],py[i],sizeof(py[i])); newn++; }
        }
        npc=newn;
        int k=packWindow(x0,y0,ww,wh,nodewin);
        /* add pieces */
        int okadd=1;
        for(int i=0;i<k;i++){
            int o=wbestSol[i][0], ox=wbestSol[i][1]+x0, oy=wbestSol[i][2]+y0;
            if(npc>=395){okadd=0;break;}
            for(int j=0;j<7;j++){ int x=ox+ORI[o][j][0], y=oy+ORI[o][j][1]; px[npc][j]=x; py[npc][j]=y; if(bd[y*W+x]>=0)okadd=0; }
            if(!okadd) break;
            for(int j=0;j<7;j++) bd[py[npc][j]*W+px[npc][j]]=npc;
            npc++;
        }
        if(npc>bestNpc){ bestNpc=npc; char pth[64]; snprintf(pth,64,"lns_%d.txt",bestNpc); saveFile(pth); fprintf(stderr,"new best %d iter %lld t=%.2f\n",npc,iters,now()); }
        if(npc<snpc){ /* revert */ npc=snpc; memcpy(px,sx,sizeof(px)); memcpy(py,sy,sizeof(py)); memcpy(bd,sbd,sizeof(bd)); }
        else if(npc==snpc && (rnd()%4)!=0){ npc=snpc; memcpy(px,sx,sizeof(px)); memcpy(py,sy,sizeof(py)); memcpy(bd,sbd,sizeof(bd)); }
    }
    fprintf(stderr,"final %d iters %lld t=%.2f\n",bestNpc,iters,now());
    saveFile("final.txt");
    return 0;
}
