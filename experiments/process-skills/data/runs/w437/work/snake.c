#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int adj[N][6];
static int used[N], cnt[N];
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
    used[w]=1; cnt[w]++; /* self count irrelevant */
    for(int i=0;i<6;i++) cnt[adj[w][i]]++;
    path[plen++]=w;
}
static inline void deltop(void){
    int w=path[--plen];
    used[w]=0;
    for(int i=0;i<6;i++) cnt[adj[w][i]]--;
    cnt[w]--;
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

/* count of free neighbours of w that would become extendable after adding w */
static inline int wscore(int w){
    int s=0;
    for(int i=0;i<6;i++){
        int u=adj[w][i];
        if(!used[u] && cnt[u]==0) s++;
    }
    return s;
}

/* extend greedily from the current end; mode 0 = pure Warnsdorff, 1 = randomized */
static void extend(int rndpct){
    for(;;){
        int v=path[plen-1];
        int cand[6], sc[6], nc=0;
        for(int i=0;i<6;i++){
            int w=adj[v][i];
            if(!used[w] && cnt[w]==1){
                cand[nc]=w; sc[nc]=wscore(w); nc++;
            }
        }
        if(nc==0) return;
        /* find min */
        int bi=0;
        for(int i=1;i<nc;i++) if(sc[i]<sc[bi]) bi=i;
        int pick;
        if((int)(xr()%100) < rndpct){
            /* pick random among all */
            pick=rnd(nc);
        } else {
            /* pick among those with min score */
            int ties[6], nt=0;
            for(int i=0;i<nc;i++) if(sc[i]==sc[bi]) ties[nt++]=i;
            pick=ties[rnd(nt)];
        }
        addv(cand[pick]);
    }
}

/* try to grow from either end until both stuck */
static void grow_both(int rndpct){
    for(;;){
        int before=plen;
        extend(rndpct);
        if(plen==before) return;
        /* reverse path and try other end */
        for(int i=0;i<plen/2;i++){ int t=path[i]; path[i]=path[plen-1-i]; path[plen-1-i]=t; }
    }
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

    /* Phase 1: multistart greedy */
    int rp = argc>3? atoi(argv[3]) : 40;
    for(int s=0;s<N;s++){
        memset(used,0,sizeof(used)); memset(cnt,0,sizeof(cnt)); plen=0;
        addv(s);
        grow_both(rp);
        try_best();
        if((double)(clock()-t0)/CLOCKS_PER_SEC > tlimit*0.15) break;
    }
    fprintf(stderr,"phase1 best=%d\n",bestlen);

    /* Phase 2: iterated local search */
    int curlen=bestlen;
    int curpath[N];
    memcpy(curpath,bestpath,sizeof(int)*bestlen);
    reset_from(curpath,curlen);
    long iter=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        iter++;
        /* kick: remove a random tail of the current path */
        int k = 1 + rnd(1 + curlen/3);
        if(k>curlen-2) k=curlen-2;
        if(k<1) k=1;
        /* sometimes reverse so we operate on either end */
        if(xr()&1){
            for(int i=0;i<plen/2;i++){ int t=path[i]; path[i]=path[plen-1-i]; path[plen-1-i]=t; }
        }
        for(int i=0;i<k;i++) deltop();
        grow_both(rp);
        if(plen>=curlen){
            curlen=plen;
            memcpy(curpath,path,sizeof(int)*plen);
            try_best();
        } else {
            reset_from(curpath,curlen);
        }
    }
    fprintf(stderr,"iterations=%ld\n",iter);
    try_best();
    fprintf(stderr,"best=%d\n",bestlen);
    return 0;
}
