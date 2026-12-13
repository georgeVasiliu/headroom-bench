#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)
#define MAXL 330
#define KK 700
#define MAXC (KK*6+16)

static int nbr[NV][6];
static int pos[NV], deg[NV];
static int path[MAXL], plen;
static int bestPath[MAXL], bestLen;

static unsigned long long rs;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>33); }

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

/* beam storage */
static int bpath[KK][MAXL];
static int bpos[KK][NV];
static int bdeg[KK][NV];
static int cpath[MAXC][MAXL];
static int cscore[MAXC];
static int cidx[MAXC];

static inline void pushv(int w){
    path[plen++]=w; pos[w]=plen-1;
    for(int k=0;k<6;k++) deg[nbr[w][k]]++;
}
static inline void popv(void){
    int w=path[--plen];
    pos[w]=-1;
    for(int k=0;k<6;k++) deg[nbr[w][k]]--;
}

static int rpolicy; /* 0 uniform random, 1 min-options */
static int maxdepth;

/* greedy rollout from current state; returns final plen; records best */
static int rollout(void){
    int added=0;
    while(added<maxdepth){
        int v=path[plen-1], list[6], nc=0;
        for(int i=0;i<6;i++){ int w=nbr[v][i]; if(pos[w]<0 && deg[w]==1) list[nc++]=w; }
        if(!nc) break;
        int pick;
        if(rpolicy==0){ pick=list[rnd()%nc]; }
        else {
            int bo=99, bi=0;
            for(int i=0;i<nc;i++){
                int w=list[i], c=0;
                for(int k=0;k<6;k++){ int u=nbr[w][k]; if(pos[u]<0 && deg[u]==1) c++; }
                if(c<bo){ bo=c; bi=i; }
            }
            pick=list[bi];
        }
        pushv(pick); added++;
        if(plen>bestLen){ bestLen=plen; memcpy(bestPath,path,sizeof(int)*plen); }
    }
    return added;
}

static int cmp(const void*a,const void*b){
    int ia=*(const int*)a, ib=*(const int*)b;
    if(cscore[ia]!=cscore[ib]) return cscore[ib]-cscore[ia];
    return 0;
}

int main(int argc,char**argv){
    int i,x,y,z;
    double tlim = argc>1 ? atof(argv[1]) : 60.0;
    int K = argc>2 ? atoi(argv[2]) : 300;
    rpolicy = argc>3 ? atoi(argv[3]) : 0;
    maxdepth = argc>4 ? atoi(argv[4]) : 400;
    int nroll = argc>5 ? atoi(argv[5]) : 1;
    rs = argc>6 ? (unsigned long long)atoll(argv[6]) : 88172645463325252ULL;
    for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
        int v=(x*NY+y)*NZ+z, c=0;
        nbr[v][c++]=(((x+1)%NX)*NY+y)*NZ+z; nbr[v][c++]=(((x+NX-1)%NX)*NY+y)*NZ+z;
        nbr[v][c++]=((x*NY+(y+1)%NY)*NZ+z); nbr[v][c++]=((x*NY+(y+NY-1)%NY)*NZ+z);
        nbr[v][c++]=(x*NY+y)*NZ+(z+1)%NZ; nbr[v][c++]=(x*NY+y)*NZ+(z+NZ-1)%NZ;
    }
    double t0=now();
    bestLen=0;
    int nb=0;
    for(i=0;i<NV;i++){
        bpath[nb][0]=i;
        memset(bpos[nb],-1,sizeof(bpos[nb])); bpos[nb][i]=0;
        memset(bdeg[nb],0,sizeof(bdeg[nb]));
        for(int k=0;k<6;k++) bdeg[nb][nbr[i][k]]++;
        nb++;
    }
    int L=1;
    long long levels=0, cands=0;
    while(now()-t0<tlim){
        levels++;
        int nc=0;
        for(int b=0;b<nb;b++){
            memcpy(pos,bpos[b],sizeof(int)*NV);
            memcpy(deg,bdeg[b],sizeof(int)*NV);
            memcpy(path,bpath[b],sizeof(int)*L);
            plen=L;
            int v=path[L-1];
            for(int j=0;j<6;j++){
                int w=nbr[v][j];
                if(pos[w]<0 && deg[w]==1){
                    pushv(w);
                    int bestsc=plen;
                    for(int r=0;r<nroll;r++){
                        int added=rollout();
                        if(plen>bestsc) bestsc=plen;
                        while(added--) popv();
                    }
                    /* candidate = path[0..L] */
                    if(nc<MAXC){
                        memcpy(cpath[nc],path,sizeof(int)*(L+1));
                        cscore[nc]=bestsc; cidx[nc]=nc; nc++;
                    }
                    popv();
                }
            }
        }
        cands+=nc;
        if(nc==0) break;
        if(nc>K){
            qsort(cidx,nc,sizeof(int),cmp);
        } else {
            for(i=0;i<nc;i++) cidx[i]=i;
        }
        int keep = nc<K?nc:K;
        for(i=0;i<keep;i++){
            int s=cidx[i];
            memcpy(bpath[i],cpath[s],sizeof(int)*(L+1));
            memset(bpos[i],-1,sizeof(int)*NV);
            memset(bdeg[i],0,sizeof(int)*NV);
            for(int t=0;t<L+1;t++){ int w=bpath[i][t]; bpos[i][w]=t; for(int k=0;k<6;k++) bdeg[i][nbr[w][k]]++; }
        }
        nb=keep;
        L++;
    }
    printf("L=%d best=%d levels=%lld cands=%lld K=%d rp=%d md=%d nr=%d\n",L,bestLen,levels,cands,K,rpolicy,maxdepth,nroll);
    FILE*f=fopen("/work/beam_best.txt","w");
    for(i=0;i<bestLen;i++){ int v=bestPath[i]; fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ); }
    fclose(f);
    return 0;
}
