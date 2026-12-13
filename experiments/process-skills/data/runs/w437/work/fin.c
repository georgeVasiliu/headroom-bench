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
static long nodesleft;
static void dfs_rec(void){
    if(plen>loclen){ loclen=plen; memcpy(locpath,path,sizeof(int)*plen); }
    if(nodesleft<=0) return;
    int v=path[plen-1];
    int cand[6], sc[6], nc=0;
    for(int i=0;i<DEG;i++){
        int w=adj[v][i];
        if(!used[w] && cnt[w]==1 && !forbid[w]){ cand[nc]=w; sc[nc]=wscore(w); nc++; }
    }
    if(nc==0) return;
    for(int i=1;i<nc;i++){
        int c=cand[i],s=sc[i],j=i-1;
        while(j>=0&&sc[j]>s){ cand[j+1]=cand[j]; sc[j+1]=sc[j]; j--; }
        cand[j+1]=c; sc[j+1]=s;
    }
    for(int i=0;i<nc;i++){
        if(nodesleft<=0) return;
        nodesleft--;
        addv(cand[i]); dfs_rec(); deltop();
    }
}
static void extend_dfs(long budget){
    loclen=plen; memcpy(locpath,path,sizeof(int)*plen);
    nodesleft=budget;
    dfs_rec();
    if(loclen>plen) reset_from(locpath,loclen);
}
static inline void reverse_path(void){
    for(int i=0;i<plen/2;i++){ int t=path[i]; path[i]=path[plen-1-i]; path[plen-1-i]=t; }
}
static inline int has_cand(void){
    int v=path[plen-1];
    for(int i=0;i<DEG;i++){ int w=adj[v][i]; if(!used[w] && cnt[w]==1 && !forbid[w]) return 1; }
    return 0;
}
static void kick(int k,int forbpct){
    memset(forbid,0,sizeof(forbid));
    if(xr()&1) reverse_path();
    for(int i=0;i<k;i++){
        if(plen<=2) break;
        int v=path[plen-1];
        if((int)(xr()%100)<forbpct) forbid[v]=1;
        deltop();
    }
    int extra=0;
    while(plen>2 && !has_cand() && extra<60){
        deltop(); extra++;
    }
}
static void try_best(void){
    if(plen>bestlen){ bestlen=plen; memcpy(bestpath,path,sizeof(int)*plen); }
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 10.0;
    if(argc>2) rngstate = (unsigned long)atoll(argv[2])*2654435761UL + 12345UL;
    if(rngstate==0) rngstate=1;
    int rp = argc>3? atoi(argv[3]) : 40;
    long budget = argc>4? atol(argv[4]) : 300;
    double kickmean = argc>5? atof(argv[5]) : 8.0;
    int forbpct = argc>6? atoi(argv[6]) : 60;
    int thresh = argc>7? atoi(argv[7]) : 2;
    const char *outf = argc>8? argv[8] : "/work/solution.txt";
    double polfrac = argc>9? atof(argv[9]) : 0.25;
    build();
    if(argc>10){
        FILE *f=fopen(argv[10],"r"); int x,y,z; bestlen=0;
        while(f&&fscanf(f,"%d %d %d",&x,&y,&z)==3){ bestpath[bestlen++]=vid(x,y,z); }
        if(f) fclose(f);
    }
    clock_t t0=clock();
    /* phase 1 */
    for(int s=0;s<N && bestlen<10 && argc>10;s++){ if(argc<=10) break; } for(int s=0;s<N;s++){
        memset(used,0,sizeof(used)); memset(cnt,0,sizeof(cnt)); plen=0;
        addv(s); extend(rp); reverse_path(); extend(rp);
        try_best();
    }
    fprintf(stderr,"phase1 best=%d\n",bestlen);
    double t1 = tlimit*(1.0-polfrac);
    curlen=bestlen; memcpy(curpath,bestpath,sizeof(int)*bestlen);
    reset_from(curpath,curlen);
    long iter=0,acc=0,stagn=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < t1){
        iter++;
        int k = 1 + (int)(-log(urand()+1e-12)*kickmean);
        if(k>curlen-2) k=curlen-2; if(k<1) k=1;
        kick(k,forbpct);
        extend_dfs(budget);
        reverse_path();
        extend_dfs(budget);
        memset(forbid,0,sizeof(forbid));
        if(plen >= curlen - thresh){
            acc++;
            if(plen>=curlen){ curlen=plen; memcpy(curpath,path,sizeof(int)*plen); }
            else { curlen=plen; memcpy(curpath,path,sizeof(int)*plen); }
            if(plen>bestlen){ stagn=0; } 
        } else {
            reset_from(curpath,curlen);
        }
        stagn++;
        if(stagn>30000){
            /* basin hop: fresh randomized greedy */
            int s=rnd(N);
            memset(used,0,sizeof(used)); memset(cnt,0,sizeof(cnt)); plen=0;
            addv(s); extend(rp); reverse_path(); extend(rp);
            if(plen>bestlen){ bestlen=plen; memcpy(bestpath,path,sizeof(int)*plen); }
            curlen=plen; memcpy(curpath,path,sizeof(int)*plen);
            stagn=0;
        }
    }
    /* polish: big DFS kicks from best */
    curlen=bestlen; memcpy(curpath,bestpath,sizeof(int)*bestlen);
    reset_from(curpath,curlen);
    long piter=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        piter++;
        int k = 1 + rnd(12);
        if(k>curlen-2) k=curlen-2; if(k<1) k=1;
        kick(k,40);
        extend_dfs(20000);
        memset(forbid,0,sizeof(forbid));
        if(plen>curlen){ curlen=plen; memcpy(curpath,path,sizeof(int)*plen);
            if(plen>bestlen){ bestlen=plen; memcpy(bestpath,path,sizeof(int)*plen); save(outf); fprintf(stderr,"new best %d\n",bestlen);} }
        else reset_from(curpath,curlen);
    }
    try_best();
    save(outf);
    fprintf(stderr,"iterations=%ld acc=%ld polish=%ld best=%d\n",iter,acc,piter,bestlen);
    return 0;
}
