#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int adj[N][6];
static int used[N], cnt[N];
static int forbid[N];
static int path[N], plen;
static int bestpath[N], bestlen;
static unsigned long rngstate = 88172645463325252UL;

static inline unsigned long xr(void){
    rngstate ^= rngstate << 13;
    rngstate ^= rngstate >> 7;
    rngstate ^= rngstate << 17;
    return rngstate;
}
static inline int rnd(int n){ return (int)(xr() % (unsigned long)n); }
static inline double urand(void){ return (double)(xr()>>11) / 9007199254740992.0; }

static inline int vid(int x,int y,int z){ return (x*NY + y)*NZ + z; }

static void build(void){
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=vid(x,y,z), k=0;
        adj[v][k++]=vid((x+1)%NX,y,z);
        adj[v][k++]=vid((x+NX-1)%NX,y,z);
        adj[v][k++]=vid(x,(y+1)%NY,z);
        adj[v][k++]=vid(x,(y+NY-1)%NY,z);
        adj[v][k++]=vid(x,y,(z+1)%NZ);
        adj[v][k++]=vid(x,y,(z+NZ-1)%NZ);
    }
}

static inline void addv(int w){
    used[w]=1;
    for(int i=0;i<6;i++) cnt[adj[w][i]]++;
    path[plen++]=w;
}
static inline void deltop(void){
    int w=path[--plen];
    used[w]=0;
    for(int i=0;i<6;i++) cnt[adj[w][i]]--;
}

static void reset_from(const int *p,int n){
    memset(used,0,sizeof(used));
    memset(cnt,0,sizeof(cnt));
    plen=0;
    for(int i=0;i<n;i++) addv(p[i]);
}

static void save(const char *fn){
    FILE *f=fopen(fn,"w");
    if(!f) return;
    for(int i=0;i<bestlen;i++){
        int v=bestpath[i];
        int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY;
        fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
}

static inline int wscore(int w){
    int s=0;
    for(int i=0;i<6;i++){
        int u=adj[w][i];
        if(!used[u] && cnt[u]==0) s++;
    }
    return s;
}

/* ---------- greedy randomized extension ---------- */
static void extend(int rndpct){
    for(;;){
        int v=path[plen-1];
        int cand[6], sc[6], nc=0;
        for(int i=0;i<6;i++){
            int w=adj[v][i];
            if(!used[w] && cnt[w]==1 && !forbid[w]){ cand[nc]=w; sc[nc]=wscore(w); nc++; }
        }
        if(nc==0) return;
        int bi=0;
        for(int i=1;i<nc;i++) if(sc[i]<sc[bi]) bi=i;
        int pick;
        if((int)(xr()%100) < rndpct){ pick=rnd(nc); }
        else {
            int ties[6], nt=0;
            for(int i=0;i<nc;i++) if(sc[i]==sc[bi]) ties[nt++]=i;
            pick=ties[rnd(nt)];
        }
        addv(cand[pick]);
    }
}

/* ---------- DFS extension with node budget ---------- */
static long nodesleft;
static int loclen;
static int locpath[N];

static void dfs_rec(void){
    if(plen>loclen){ loclen=plen; memcpy(locpath,path,sizeof(int)*plen); }
    if(nodesleft<=0) return;
    int v=path[plen-1];
    int cand[6], sc[6], nc=0;
    for(int i=0;i<6;i++){
        int w=adj[v][i];
        if(!used[w] && cnt[w]==1 && !forbid[w]){ cand[nc]=w; sc[nc]=wscore(w); nc++; }
    }
    if(nc==0) return;
    /* insertion sort by score */
    for(int i=1;i<nc;i++){
        int c=cand[i], s=sc[i], j=i-1;
        while(j>=0 && sc[j]>s){ cand[j+1]=cand[j]; sc[j+1]=sc[j]; j--; }
        cand[j+1]=c; sc[j+1]=s;
    }
    for(int i=0;i<nc;i++){
        if(nodesleft<=0) return;
        nodesleft--;
        addv(cand[i]);
        dfs_rec();
        deltop();
    }
}

/* extend from current end using DFS with budget; leaves path = best found */
static void extend_dfs(long budget){
    loclen=plen;
    memcpy(locpath,path,sizeof(int)*plen);
    nodesleft=budget;
    dfs_rec();
    if(loclen>plen) reset_from(locpath,loclen);
}

static void try_best(void){
    if(plen>bestlen){
        bestlen=plen;
        memcpy(bestpath,path,sizeof(int)*plen);
        save("/work/solution.txt");
    }
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 10.0;
    if(argc>2) rngstate = (unsigned long)atoll(argv[2])*2654435761UL + 12345UL;
    if(rngstate==0) rngstate=1;
    build();
    clock_t t0=clock();
    bestlen=0;
    int rp = argc>3? atoi(argv[3]) : 40;
    long budget = argc>4? atol(argv[4]) : 300;
    double kickmean = argc>5? atof(argv[5]) : 10.0;

    /* Phase 1: multistart randomized greedy */
    for(int s=0;s<N;s++){
        memset(used,0,sizeof(used)); memset(cnt,0,sizeof(cnt)); plen=0;
        addv(s);
        extend(rp);
        for(int i=0;i<plen/2;i++){ int t=path[i]; path[i]=path[plen-1-i]; path[plen-1-i]=t; }
        extend(rp);
        try_best();
    }
    fprintf(stderr,"phase1 best=%d\n",bestlen);

    /* Phase 2: ILS with DFS regrowth */
    int curlen=bestlen;
    int curpath[N];
    memcpy(curpath,bestpath,sizeof(int)*bestlen);
    reset_from(curpath,curlen);
    long iter=0, acc=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        iter++;
        int k = 1 + (int)(-log(urand()+1e-12)*kickmean);
        if(k>curlen-2) k=curlen-2;
        if(k<1) k=1;
        if(xr()&1){
            for(int i=0;i<plen/2;i++){ int t=path[i]; path[i]=path[plen-1-i]; path[plen-1-i]=t; }
        }
        memset(forbid,0,sizeof(forbid));
        for(int i=0;i<k;i++){ forbid[path[plen-1]]=1; deltop(); }
        extend_dfs(budget);
        /* try the other end too */
        for(int i=0;i<plen/2;i++){ int t=path[i]; path[i]=path[plen-1-i]; path[plen-1-i]=t; }
        extend_dfs(budget);
        memset(forbid,0,sizeof(forbid));
        if(plen>=curlen){
            acc++;
            curlen=plen;
            memcpy(curpath,path,sizeof(int)*plen);
            try_best();
        } else {
            reset_from(curpath,curlen);
        }
    }
    fprintf(stderr,"iterations=%ld acc=%ld\n",iter,acc);
    try_best();
    fprintf(stderr,"best=%d\n",bestlen);
    return 0;
}
