#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define DEG 6

static int adj[N][DEG];
static int used[N], cnt[N], forbid[N];
static int path[N], plen;
static int bestpath[N], bestlen;
static int curpath[N], curlen;
static int locpath[N], loclen;
static int origpath[N];
static int solpath[N];
static unsigned long rngstate = 88172645463325252UL;

static inline unsigned long xr(void){
    rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17;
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
    for(int i=0;i<DEG;i++) cnt[adj[w][i]]++;
    path[plen++]=w;
}
static inline void deltop(void){
    int w=path[--plen];
    used[w]=0;
    for(int i=0;i<DEG;i++) cnt[adj[w][i]]--;
}
static inline void unuse(int w){
    used[w]=0;
    for(int i=0;i<DEG;i++) cnt[adj[w][i]]--;
}
static void reset_from(const int *p,int n){
    memset(used,0,sizeof(used)); memset(cnt,0,sizeof(cnt));
    plen=0;
    for(int i=0;i<n;i++) addv(p[i]);
}
static void save(const char *fn){
    FILE *f=fopen(fn,"w"); if(!f) return;
    for(int i=0;i<bestlen;i++){
        int v=bestpath[i];
        int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY;
        fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
}
static inline int wscore(int w){
    int s=0;
    for(int i=0;i<DEG;i++){ int u=adj[w][i]; if(!used[u] && cnt[u]==0) s++; }
    return s;
}
static void extend(int rndpct){
    for(;;){
        int v=path[plen-1];
        int cand[6], sc[6], nc=0;
        for(int i=0;i<DEG;i++){
            int w=adj[v][i];
            if(!used[w] && cnt[w]==1 && !forbid[w]){ cand[nc]=w; sc[nc]=wscore(w); nc++; }
        }
        if(nc==0) return;
        int bi=0; for(int i=1;i<nc;i++) if(sc[i]<sc[bi]) bi=i;
        int pick;
        if((int)(xr()%100)<rndpct) pick=rnd(nc);
        else { int ties[6],nt=0; for(int i=0;i<nc;i++) if(sc[i]==sc[bi]) ties[nt++]=i; pick=ties[rnd(nt)]; }
        addv(cand[pick]);
    }
}
static void reverse_path(void){
    for(int i=0;i<plen/2;i++){ int t=path[i]; path[i]=path[plen-1-i]; path[plen-1-i]=t; }
}
static void try_best(void){
    if(plen>bestlen){ bestlen=plen; memcpy(bestpath,path,sizeof(int)*plen); }
}

/* ---------- LNS: replace middle segment v_{i+1}..v_j by a longer detour ---------- */
static int seg_target, seg_L, bestk, sollen;
static long lnsnodes;

static void lns_dfs(int k){
    int y=path[plen-1];
    for(int t=0;t<DEG;t++){
        int w=adj[y][t];
        if(w==seg_target){
            if(k>seg_L && k>bestk){ bestk=k; sollen=plen; memcpy(solpath,path,sizeof(int)*plen); }
            continue;
        }
        if(lnsnodes<=0) return;
        if(!used[w] && cnt[w]==1){
            lnsnodes--;
            addv(w);
            lns_dfs(k+1);
            deltop();
        }
    }
}

/* returns 1 if improved path installed */
static int lns_move(int Lmax, long budget){
    int m=plen;
    memcpy(origpath,path,sizeof(int)*m);
    int L=1+rnd(Lmax);
    if(m < L+3) return 0;
    int i=1+rnd(m-L-2);      /* 0-based: segment = origpath[i..i+L-1] */
    int j=i+L;               /* target = origpath[j] */
    for(int t=j-1;t>=i;t--) unuse(origpath[t]);
    plen=i;
    seg_target=origpath[j];
    seg_L=L;
    bestk=0;
    lnsnodes=budget;
    lns_dfs(0);
    if(bestk>seg_L){
        int nl = sollen;
        memcpy(path,solpath,sizeof(int)*nl);
        memcpy(path+nl,origpath+j,sizeof(int)*(m-j));
        plen = nl + (m-j);
        reset_from(path,plen);
        return 1;
    }
    /* restore */
    reset_from(origpath,m);
    return 0;
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 10.0;
    if(argc>2) rngstate = (unsigned long)atoll(argv[2])*2654435761UL + 12345UL;
    if(rngstate==0) rngstate=1;
    int rp = argc>3? atoi(argv[3]) : 40;
    long budget = argc>4? atol(argv[4]) : 2000;
    int Lmax = argc>5? atoi(argv[5]) : 6;
    const char *outf = argc>6? argv[6] : "/work/solution.txt";
    build();
    if(argc>7){
        FILE *f=fopen(argv[7],"r"); int x,y,z; bestlen=0;
        while(f&&fscanf(f,"%d %d %d",&x,&y,&z)==3){ bestpath[bestlen++]=vid(x,y,z); }
        if(f) fclose(f);
    } else {
        bestlen=0;
        for(int s=0;s<N;s++){
            memset(used,0,sizeof(used)); memset(cnt,0,sizeof(cnt)); plen=0;
            addv(s); extend(rp); reverse_path(); extend(rp);
            try_best();
        }
    }
    fprintf(stderr,"start best=%d\n",bestlen);
    curlen=bestlen; memcpy(curpath,bestpath,sizeof(int)*bestlen);
    reset_from(curpath,curlen);
    long iter=0,succ=0,impr=0;
    clock_t t0=clock();
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        iter++;
        if(xr()&1) reverse_path();
        int r=lns_move(Lmax,budget);
        if(r) succ++;
        if(plen>=curlen){
            if(plen>curlen) impr++;
            curlen=plen; memcpy(curpath,path,sizeof(int)*plen);
            try_best();
        } else {
            reset_from(curpath,curlen);
        }
        if(iter%4000==0 && iter>0){
            /* occasionally diversify: random restart from greedy */
            int s=rnd(N);
            memset(used,0,sizeof(used)); memset(cnt,0,sizeof(cnt)); plen=0;
            addv(s); extend(rp); reverse_path(); extend(rp);
            if(plen>curlen){ curlen=plen; memcpy(curpath,path,sizeof(int)*plen); try_best(); }
            else reset_from(curpath,curlen);
        }
    }
    save(outf);
    fprintf(stderr,"iter=%ld succ=%ld impr=%ld best=%d\n",iter,succ,impr,bestlen);
    return 0;
}
