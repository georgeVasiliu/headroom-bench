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
static int lb[NV], lblen;   /* local best of current iteration */
static long long nodes, budget;
static int heur;

static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static unsigned long long rs;
static inline unsigned rnd(void){
    rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17;
    return (unsigned)(rs >> 33);
}

static inline int nopt(int w){
    int c=0;
    for(int i=0;i<6;i++){ int u=nbr[w][i]; if(!inpath[u] && deg[u]==1) c++; }
    return c;
}

static void dfs(int v){
    int list[6], key[6], nc=0, i, k;
    if(nodes++ > budget) return;
    for(i=0;i<6;i++){ int w=nbr[v][i]; if(!inpath[w] && deg[w]==1){
        list[nc]=w;
        key[nc]= (heur==1) ? nopt(w) : ((heur==2) ? -nopt(w) : (int)(rnd()%7));
        nc++; } }
    for(i=1;i<nc;i++){ int kk=key[i], ll=list[i], j=i-1;
        while(j>=0 && key[j]>kk){ key[j+1]=key[j]; list[j+1]=list[j]; j--; }
        key[j+1]=kk; list[j+1]=ll; }
    for(i=0;i<nc;i++){
        if(nodes>budget) return;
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

static void load(const int*src,int n){
    clearstate();
    for(int i=0;i<n;i++) push(src[i]);
}
static void reverse_path(void){
    for(int i=0,j=plen-1;i<j;i++,j--){ int t=path[i]; path[i]=path[j]; path[j]=t; }
}
static void drop_head(void){
    int w=path[0];
    inpath[w]=0;
    for(int k=0;k<6;k++) deg[nbr[w][k]]--;
    memmove(path,path+1,sizeof(int)*(plen-1));
    plen--;
}

static double now(void){
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
    return ts.tv_sec + 1e-9*ts.tv_nsec;
}

int main(int argc,char**argv){
    int i,x,y,z;
    double tlim = argc>1 ? atof(argv[1]) : 60.0;
    long long B = argc>2 ? atoll(argv[2]) : 500;
    rs = argc>3 ? (unsigned long long)atoll(argv[3]) : 88172645463325252ULL;
    heur = argc>4 ? atoi(argv[4]) : 0;
    for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
        int v=vid(x,y,z), c=0;
        nbr[v][c++]=vid((x+1)%NX,y,z); nbr[v][c++]=vid((x+NX-1)%NX,y,z);
        nbr[v][c++]=vid(x,(y+1)%NY,z); nbr[v][c++]=vid(x,(y+NY-1)%NY,z);
        nbr[v][c++]=vid(x,y,(z+1)%NZ); nbr[v][c++]=vid(x,y,(z+NZ-1)%NZ);
    }
    double t0=now();
    bestlen=0;
    /* initial greedy path */
    clearstate(); push(rnd()%NV);
    budget=30000; nodes=0; lblen=plen; memcpy(lb,path,sizeof(int)*plen);
    dfs(path[plen-1]);
    load(best,bestlen);
    long long iters=0;
    while(now()-t0 < tlim){
        iters++;
        int mode = rnd()%100;
        if(mode<8){
            /* fresh random restart */
            clearstate(); push(rnd()%NV);
            budget=30000; nodes=0; lblen=plen; memcpy(lb,path,sizeof(int)*plen);
            dfs(path[plen-1]);
            load(lb,lblen);
        } else if(mode<14){
            /* restart from random prefix of best */
            int d=1+rnd()%(1+bestlen/3);
            int L=bestlen-d; if(L<1)L=1;
            if(rnd()&1){ load(best,L); } else { load(best+bestlen-L,L); }
            lblen=plen; memcpy(lb,path,sizeof(int)*plen);
            budget=B; nodes=0;
            dfs(path[plen-1]);
            load(lb,lblen);
        } else {
            /* slide */
            if(rnd()&1) reverse_path();
            int ndrop = 1 + (rnd()%100<25 ? rnd()%4 : 0);
            for(i=0;i<ndrop && plen>1;i++) drop_head();
            lblen=plen; memcpy(lb,path,sizeof(int)*plen);
            budget=B; nodes=0;
            dfs(path[plen-1]);
            load(lb,lblen);
        }
    }
    printf("heur=%d B=%lld best=%d iters=%lld\n",heur,B,bestlen,iters);
    FILE*f=fopen("/work/best.txt","w");
    for(i=0;i<bestlen;i++){
        int v=best[i];
        int xx=v/(NY*NZ), yy=(v/NZ)%NY, zz=v%NZ;
        fprintf(f,"%d %d %d\n",xx,yy,zz);
    }
    fclose(f);
    return 0;
}
