#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

static int nbr[NV][6];
static unsigned char inpath[NV];
static int deg[NV];
static int path[NV], plen;
static int best[NV], bestlen;
static int lb[NV], lblen;
static long long nodes, budget;
static double deadline;
static int stopped;

static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static unsigned long long rs;
static inline unsigned rnd(void){
    rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17;
    return (unsigned)(rs >> 33);
}

static double now(void){
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
    return ts.tv_sec + 1e-9*ts.tv_nsec;
}

static void dfs(int v){
    int list[6], nc=0, i, k;
    if(stopped) return;
    if(nodes++ > budget) return;
    if((nodes & 1023)==0 && now()>deadline){ stopped=1; return; }
    for(i=0;i<6;i++){ int w=nbr[v][i]; if(!inpath[w] && deg[w]==1) list[nc++]=w; }
    for(i=nc-1;i>0;i--){ int j=rnd()%(i+1); int t=list[i]; list[i]=list[j]; list[j]=t; }
    for(i=0;i<nc;i++){
        if(nodes>budget||stopped) return;
        int w=list[i];
        path[plen++]=w; inpath[w]=1;
        for(k=0;k<6;k++) deg[nbr[w][k]]++;
        if(plen>lblen){ lblen=plen; memcpy(lb,path,sizeof(int)*plen); }
        if(plen>bestlen){ bestlen=plen; memcpy(best,path,sizeof(int)*plen); }
        dfs(w);
        for(k=0;k<6;k++) deg[nbr[w][k]]--;
        inpath[w]=0; plen--;
    }
}

static void push(int w){
    path[plen++]=w; inpath[w]=1;
    for(int k=0;k<6;k++) deg[nbr[w][k]]++;
}
static void clearstate(void){ memset(inpath,0,sizeof(inpath)); memset(deg,0,sizeof(deg)); plen=0; }
static void load(const int*src,int n){ clearstate(); for(int i=0;i<n;i++) push(src[i]); }
static void reverse_path(void){ for(int i=0,j=plen-1;i<j;i++,j--){ int t=path[i]; path[i]=path[j]; path[j]=t; } }
static void drop_head(void){
    int w=path[0];
    inpath[w]=0;
    for(int k=0;k<6;k++) deg[nbr[w][k]]--;
    memmove(path,path+1,sizeof(int)*(plen-1));
    plen--;
}

static void savebest(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<bestlen;i++){
        int v=best[i];
        fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);
    }
    fclose(f);
}

int main(int argc,char**argv){
    int i,x,y,z;
    double tlim = argc>1 ? atof(argv[1]) : 60.0;
    long long B0 = argc>2 ? atoll(argv[2]) : 1000;
    long long Bcap = argc>3 ? atoll(argv[3]) : 200000;
    rs = argc>4 ? (unsigned long long)atoll(argv[4]) : 88172645463325252ULL;
    for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
        int v=vid(x,y,z), c=0;
        nbr[v][c++]=vid((x+1)%NX,y,z); nbr[v][c++]=vid((x+NX-1)%NX,y,z);
        nbr[v][c++]=vid(x,(y+1)%NY,z); nbr[v][c++]=vid(x,(y+NY-1)%NY,z);
        nbr[v][c++]=vid(x,y,(z+1)%NZ); nbr[v][c++]=vid(x,y,(z+NZ-1)%NZ);
    }
    double t0=now();
    deadline = t0 + tlim;
    bestlen=0;
    clearstate(); push(rnd()%NV);
    budget=50000; nodes=0; lblen=plen; memcpy(lb,path,sizeof(int)*plen);
    dfs(path[plen-1]);
    load(best,bestlen);
    long long iters=0, Bcur=B0, stall=0;
    double lastsave=now();
    while(now() < deadline){
        iters++;
        int mode = rnd()%1000;
        if(mode<6){
            clearstate(); push(rnd()%NV);
            lblen=plen; memcpy(lb,path,sizeof(int)*plen);
            nodes=0; budget=B0;
            dfs(path[plen-1]);
            load(lb,lblen);
        } else if(mode<40){
            int d=1+rnd()%(1+bestlen/4);
            int L=bestlen-d; if(L<1)L=1;
            if(rnd()&1) load(best,L); else load(best+bestlen-L,L);
            lblen=plen; memcpy(lb,path,sizeof(int)*plen);
            nodes=0; budget=Bcur;
            dfs(path[plen-1]);
            load(lb,lblen);
        } else {
            if(rnd()&1) reverse_path();
            int ndrop = 1 + (rnd()%100<20 ? rnd()%4 : 0);
            for(i=0;i<ndrop && plen>1;i++) drop_head();
            lblen=plen; memcpy(lb,path,sizeof(int)*plen);
            nodes=0; budget = Bcur/2 + (long long)(rnd()%(unsigned)(Bcur/2+1));
            dfs(path[plen-1]);
            load(lb,lblen);
        }
        int old=bestlen;
        (void)old;
        if(bestlen> (int)(best[0]>=0?0:0)){}
        /* stall / adaptive budget */
        static int prevbest=-1;
        if(bestlen>prevbest){ prevbest=bestlen; stall=0; Bcur=B0; }
        else { stall++; if(stall>20000){ stall=0; Bcur = Bcur*2; if(Bcur>Bcap) Bcur=Bcap; } }
        if(now()-lastsave>1.0){ lastsave=now(); savebest("/work/best.txt"); }
    }
    savebest("/work/best.txt");
    printf("best=%d iters=%lld\n",bestlen,iters);
    return 0;
}
