#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
static int nb[N][6];
static inline int vid(int x,int y,int z){ return (x*8+y)*9+z; }

static unsigned long long rng_state=0xDEADBEEF12345ULL;
static inline unsigned long long rnd(){ rng_state^=rng_state<<13; rng_state^=rng_state>>7; rng_state^=rng_state<<17; return rng_state; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static double elapsed(){ return (double)clock()/CLOCKS_PER_SEC; }

static char inpath[N];
static int p[1024];       /* path at [lo,hi] */
static int lo,hi;
static int nodes, nodebudget;
static int bl[N], blen;   /* best local completion (full path) */
static int bestlen=0, bestpath[N];
static int tlimit_hit=0;

static void save_best(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<bestlen;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v/72,(v/9)%8,v%9);}
    fclose(f);
}
static void snapshot(){
    int L=hi-lo+1;
    if(L>blen){ blen=L; memcpy(bl,p+lo,L*sizeof(int)); }
    if(L>bestlen){ bestlen=L; memcpy(bestpath,p+lo,L*sizeof(int)); save_best("best.txt"); }
}

/* count free vertices that could still be used: free and not adjacent to path except ends */
static char mark[N];
static int reachbound(){
    int cnt=0;
    int queue[N]; int qh=0,qt=0;
    int a=p[lo],b=p[hi];
    /* seed: free vertices adjacent to a or b, with no other path neighbor */
    for(int side=0;side<2;side++){
        int e= side?b:a;
        for(int k=0;k<6;k++){
            int w=nb[e][k];
            if(inpath[w]||mark[w]) continue;
            int good=1;
            for(int j=0;j<6;j++){ int u=nb[w][j]; if(u==e) continue; if(inpath[u]){good=0;break;} }
            if(good){ mark[w]=1; queue[qt++]=w; cnt++; }
        }
    }
    while(qh<qt){
        int v=queue[qh++];
        for(int k=0;k<6;k++){
            int w=nb[v][k];
            if(inpath[w]||mark[w]) continue;
            /* w must not be adjacent to any path vertex */
            int good=1;
            for(int j=0;j<6;j++){ if(inpath[nb[w][j]]){good=0;break;} }
            if(good){ mark[w]=1; queue[qt++]=w; cnt++; }
        }
    }
    for(int i=0;i<qt;i++) mark[queue[i]]=0;
    return cnt;
}

static void dfs(){
    if(++nodes>nodebudget){ tlimit_hit=1; return; }
    int L=hi-lo+1;
    if(L>blen){ blen=L; memcpy(bl,p+lo,L*sizeof(int)); if(L>bestlen){bestlen=L;memcpy(bestpath,p+lo,L*sizeof(int));save_best("best.txt");} }
    if(L>=N) return;
    /* candidates both ends, ordered fail-first */
    int ca[12],sc[12],nc=0;
    for(int side=0;side<2;side++){
        if(side==1&&L==1) break;
        int e= side?p[hi]:p[lo];
        for(int k=0;k<6;k++){
            int w=nb[e][k];
            if(inpath[w]) continue;
            int good=1;
            for(int j=0;j<6;j++){ int u=nb[w][j]; if(u==e) continue; if(inpath[u]){good=0;break;} }
            if(!good) continue;
            /* score: number of free neighbors of w */
            int c=0;
            for(int j=0;j<6;j++) if(!inpath[nb[w][j]]) c++;
            ca[nc]=w; sc[nc]=((side==0)?256:0)+c*16+rndint(16); nc++;
        }
    }
    if(nc==0) return;
    /* insertion sort by score */
    for(int i=1;i<nc;i++){ int a=ca[i],s=sc[i],j=i-1; while(j>=0&&sc[j]>s){ca[j+1]=ca[j];sc[j+1]=sc[j];j--;} ca[j+1]=a;sc[j+1]=s; }
    for(int i=0;i<nc;i++){
        int w=ca[i];
        int islow = (sc[i]>>8)&1;
        if(islow){ lo--; p[lo]=w; } else { hi++; p[hi]=w; }
        inpath[w]=1;
        int lb = (hi-lo+1) + reachbound();
        if(lb>blen) dfs();
        inpath[w]=0;
        if(islow) lo++; else hi--;
        if(tlimit_hit) return;
    }
}

static int loadfile(const char*fn){
    FILE*f=fopen(fn,"r"); if(!f) return 0;
    int cnt=0,x,y,z;
    while(fscanf(f,"%d %d %d",&x,&y,&z)==3){ int v=vid(x,y,z); p[512+cnt]=v; cnt++; }
    fclose(f);
    if(cnt<1) return 0;
    memset(inpath,0,sizeof(inpath));
    lo=512; hi=511+cnt;
    for(int i=0;i<cnt;i++) inpath[p[512+i]]=1;
    blen=cnt; memcpy(bl,p+lo,cnt*sizeof(int));
    bestlen=cnt; memcpy(bestpath,bl,cnt*sizeof(int));
    return 1;
}

int main(int argc,char**argv){
    int nx=7,ny=8,nz=9;
    for(int x=0;x<nx;x++)for(int y=0;y<ny;y++)for(int z=0;z<nz;z++){
        int v=vid(x,y,z); int c=0;
        nb[v][c++]=vid((x+1)%nx,y,z);
        nb[v][c++]=vid((x+nx-1)%nx,y,z);
        nb[v][c++]=vid(x,(y+1)%ny,z);
        nb[v][c++]=vid(x,(y+ny-1)%ny,z);
        nb[v][c++]=vid(x,y,(z+1)%nz);
        nb[v][c++]=vid(x,y,(z+nz-1)%nz);
    }
    double limit=(argc>1)?atof(argv[1]):5.0;
    int budget=(argc>2)?atoi(argv[2]):3000;
    int frac=(argc>4)?atoi(argv[4]):50;
    nodebudget=budget;
    int loaded=0;
    if(argc>5) loaded=loadfile(argv[5]);
    if(argc>3) rng_state=strtoull(argv[3],0,10)*6364136223846793005ULL+1442695040888963407ULL;
    double t0=elapsed();
    if(loaded){ goto haveinit; }
    /* initial random greedy path */
    memset(inpath,0,sizeof(inpath));
    lo=512;hi=512; { int s=rndint(N); p[512]=s; inpath[s]=1; }
    /* greedy extend */
    for(;;){
        int L=hi-lo+1; int cand[12],nc=0,side[12];
        for(int sd=0;sd<2;sd++){ if(sd==1&&L==1)break; int e=sd?p[hi]:p[lo];
            for(int k=0;k<6;k++){ int w=nb[e][k]; if(inpath[w])continue;
                int good=1; for(int j=0;j<6;j++){int u=nb[w][j]; if(u==e)continue; if(inpath[u]){good=0;break;}}
                if(good){cand[nc]=w;side[nc]=sd;nc++;} } }
        if(!nc)break;
        int pick=rndint(nc);
        if(side[pick]){hi++;p[hi]=cand[pick];} else {lo--;p[lo]=cand[pick];}
        inpath[cand[pick]]=1;
    }
    blen=hi-lo+1; memcpy(bl,p+lo,blen*sizeof(int));
    bestlen=blen; memcpy(bestpath,bl,blen*sizeof(int)); save_best("best.txt");
    long long iters=0;
    haveinit:;
    int cur[N]; int curlen=blen; memcpy(cur,bl,blen*sizeof(int));
    while(elapsed()-t0<limit){
        const int *base = (rndint(10)<7)?cur:bestpath;
        int baselen = (base==cur)?curlen:bestlen;
        int kmax = (baselen*frac)/100; if(kmax<1)kmax=1;
        int keep = baselen - (1 + rndint(kmax));
        if(keep<1) keep=1;
        memset(inpath,0,sizeof(inpath));
        lo=512; hi=511+keep;
        for(int i=0;i<keep;i++){ p[512+i]=base[i]; inpath[base[i]]=1; }
        nodes=0; tlimit_hit=0; blen=keep;
        dfs();
        iters++;
        if(blen>=curlen){ curlen=blen; memcpy(cur,bl,blen*sizeof(int)); } else if(rndint(100)==0){ curlen=blen; memcpy(cur,bl,blen*sizeof(int)); }
        if(iters%2000==0){
            memset(inpath,0,sizeof(inpath));
            lo=512;hi=512; { int s=rndint(N); p[512]=s; inpath[s]=1; }
            for(;;){
                int L=hi-lo+1; int cand[12],nc=0,side[12];
                for(int sd=0;sd<2;sd++){ if(sd==1&&L==1)break; int e=sd?p[hi]:p[lo];
                    for(int k=0;k<6;k++){ int w=nb[e][k]; if(inpath[w])continue;
                        int good=1; for(int j=0;j<6;j++){int u=nb[w][j]; if(u==e)continue; if(inpath[u]){good=0;break;}}
                        if(good){cand[nc]=w;side[nc]=sd;nc++;} } }
                if(!nc)break;
                int pick=rndint(nc);
                if(side[pick]){hi++;p[hi]=cand[pick];} else {lo--;p[lo]=cand[pick];}
                inpath[cand[pick]]=1;
            }
            int L2=hi-lo+1;
            if(L2>curlen){curlen=L2;memcpy(cur,p+lo,L2*sizeof(int));}
            if(L2>bestlen){bestlen=L2;memcpy(bestpath,p+lo,L2*sizeof(int));save_best("best.txt");}
        }
    }
    printf("bestlen=%d iters=%lld\n",bestlen,iters);
    return 0;
}
