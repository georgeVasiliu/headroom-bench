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
static long long nodes, budget;
static int heur;

static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static unsigned long long rs;
static inline unsigned rnd(void){
    rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17;
    return (unsigned)(rs >> 33);
}

/* count of valid extensions from w (w must be last, in path) */
static inline int nopt(int w){
    int c=0;
    for(int i=0;i<6;i++){ int u=nbr[w][i]; if(!inpath[u] && deg[u]==1) c++; }
    return c;
}

static void dfs(int v){
    int list[6], key[6], nc=0, i, k;
    if(nodes++ > budget) return;
    for(i=0;i<6;i++){ int w=nbr[v][i]; if(!inpath[w] && deg[w]==1){ list[nc]=w; key[nc]= (heur&3)==1 ? nopt(w) : ((heur&3)==2 ? -nopt(w) : 0); nc++; } }
    /* insertion sort by key asc, random tiebreak via rnd stored */
    for(i=0;i<nc;i++){ for(int j=i+1;j<nc;j++){ if(key[j]<key[i]){ int t=key[i];key[i]=key[j];key[j]=t; t=list[i];list[i]=list[j];list[j]=t; } } }
    /* random shuffle within equal keys */
    if(nc>1){
        for(i=0;i<nc;i++){ int j=i; while(j<nc && key[j]==key[i]) j++; /* [i,j) equal */
            for(int a=j-1;a>i;a--){ int b=i+rnd()%(a-i+1); int t=list[a];list[a]=list[b];list[b]=t; } i=j-1; }
    }
    for(i=0;i<nc;i++){
        if(nodes>budget) return;
        int w=list[i];
        path[plen++]=w; inpath[w]=1;
        for(k=0;k<6;k++) deg[nbr[w][k]]++;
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
static void clearstate(void){
    memset(inpath,0,sizeof(inpath));
    memset(deg,0,sizeof(deg));
    plen=0;
}

static double now(void){
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
    return ts.tv_sec + 1e-9*ts.tv_nsec;
}

int main(int argc,char**argv){
    int i,x,y,z;
    double tlim = argc>1 ? atof(argv[1]) : 60.0;
    long long bmin = argc>2 ? atoll(argv[2]) : 2000;
    long long bmax = argc>3 ? atoll(argv[3]) : 20000;
    rs = argc>4 ? (unsigned long long)atoll(argv[4]) : 88172645463325252ULL;
    heur = argc>5 ? atoi(argv[5]) : 0;
    for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
        int v=vid(x,y,z), c=0;
        nbr[v][c++]=vid((x+1)%NX,y,z); nbr[v][c++]=vid((x+NX-1)%NX,y,z);
        nbr[v][c++]=vid(x,(y+1)%NY,z); nbr[v][c++]=vid(x,(y+NY-1)%NY,z);
        nbr[v][c++]=vid(x,y,(z+1)%NZ); nbr[v][c++]=vid(x,y,(z+NZ-1)%NZ);
    }
    double t0=now();
    bestlen=0;
    long long iters=0;
    while(now()-t0 < tlim){
        clearstate();
        iters++;
        int mode = rnd()%100;
        if(bestlen>8 && mode<70){
            int maxd = 1 + (bestlen/6);
            int d = 1 + rnd()%maxd;
            int L = bestlen - d; if(L<1) L=1;
            if(rnd()%2){ for(i=0;i<L;i++) push(best[i]); }
            else { for(i=0;i<L;i++) push(best[bestlen-1-i]); }
        } else {
            push(rnd()%NV);
        }
        budget = bmin + (long long)(rnd() % (unsigned long long)(bmax-bmin+1));
        nodes=0;
        dfs(path[plen-1]);
    }
    printf("heur=%d best=%d iters=%lld\n",heur,bestlen,iters);
    FILE*f=fopen("/work/best.txt","w");
    for(i=0;i<bestlen;i++){
        int v=best[i];
        int xx=v/(NY*NZ), yy=(v/NZ)%NY, zz=v%NZ;
        fprintf(f,"%d %d %d\n",xx,yy,zz);
    }
    fclose(f);
    return 0;
}
