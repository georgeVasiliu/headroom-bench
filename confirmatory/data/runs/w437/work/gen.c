#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

static int D[3], N, DEG;
static int *adj;
#define ADJ(v,i) adj[(v)*DEG+(i)]
static int *used,*cnt,*forbid,*path,*bestpath,*curpath,*locpath;
static int plen,bestlen,loclen;
static unsigned long rngstate = 88172645463325252UL;

static inline unsigned long xr(void){
    rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17;
    return rngstate;
}
static inline int rnd(int n){ return (int)(xr() % (unsigned long)n); }
static inline double urand(void){ return (double)(xr()>>11) / 9007199254740992.0; }

static inline int vid(int x,int y,int z){
    if(D[2]==1) return x*D[1]+y;
    return (x*D[1]+y)*D[2]+z;
}

static void build(void){
    N=D[0]*D[1]*D[2];
    DEG = (D[0]>2?2:1)+(D[1]>2?2:1)+(D[2]>2?2:0);
    adj=malloc(sizeof(int)*N*DEG);
    for(int x=0;x<D[0];x++)for(int y=0;y<D[1];y++)for(int z=0;z<D[2];z++){
        int v=vid(x,y,z),k=0;
        if(D[0]>2){ ADJ(v,k++)=vid((x+1)%D[0],y,z); ADJ(v,k++)=vid((x+D[0]-1)%D[0],y,z); }
        if(D[1]>2){ ADJ(v,k++)=vid(x,(y+1)%D[1],z); ADJ(v,k++)=vid(x,(y+D[1]-1)%D[1],z); }
        if(D[2]>2){ ADJ(v,k++)=vid(x,y,(z+1)%D[2]); ADJ(v,k++)=vid(x,y,(z+D[2]-1)%D[2]); }
        if(k!=DEG){ fprintf(stderr,"bad deg\n"); exit(1); }
    }
}

static inline void addv(int w){
    used[w]=1;
    for(int i=0;i<DEG;i++) cnt[ADJ(w,i)]++;
    path[plen++]=w;
}
static inline void deltop(void){
    int w=path[--plen];
    used[w]=0;
    for(int i=0;i<DEG;i++) cnt[ADJ(w,i)]--;
}
static void reset_from(const int *p,int n){
    memset(used,0,sizeof(int)*N); memset(cnt,0,sizeof(int)*N);
    plen=0;
    for(int i=0;i<n;i++) addv(p[i]);
}
static void save(const char *fn){
    FILE *f=fopen(fn,"w"); if(!f) return;
    for(int i=0;i<bestlen;i++){
        int v=bestpath[i];
        if(D[2]==1){ int y=v%D[1]; int x=v/D[1]; fprintf(f,"%d %d\n",x,y); }
        else { int z=v%D[2]; int t=v/D[2]; int y=t%D[1]; int x=t/D[1]; fprintf(f,"%d %d %d\n",x,y,z); }
    }
    fclose(f);
}
static inline int wscore(int w){
    int s=0;
    for(int i=0;i<DEG;i++){ int u=ADJ(w,i); if(!used[u] && cnt[u]==0) s++; }
    return s;
}
static void extend(int rndpct){
    for(;;){
        int v=path[plen-1];
        int cand[8], sc[8], nc=0;
        for(int i=0;i<DEG;i++){
            int w=ADJ(v,i);
            if(!used[w] && cnt[w]==1 && !forbid[w]){ cand[nc]=w; sc[nc]=wscore(w); nc++; }
        }
        if(nc==0) return;
        int bi=0; for(int i=1;i<nc;i++) if(sc[i]<sc[bi]) bi=i;
        int pick;
        if((int)(xr()%100)<rndpct) pick=rnd(nc);
        else { int ties[8],nt=0; for(int i=0;i<nc;i++) if(sc[i]==sc[bi]) ties[nt++]=i; pick=ties[rnd(nt)]; }
        addv(cand[pick]);
    }
}
static long nodesleft;
static void dfs_rec(void){
    if(plen>loclen){ loclen=plen; memcpy(locpath,path,sizeof(int)*plen); }
    if(nodesleft<=0) return;
    int v=path[plen-1];
    int cand[8], sc[8], nc=0;
    for(int i=0;i<DEG;i++){
        int w=ADJ(v,i);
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
static void try_best(void){
    if(plen>bestlen){ bestlen=plen; memcpy(bestpath,path,sizeof(int)*plen); }
}

int main(int argc,char**argv){
    D[0]=argc>1?atoi(argv[1]):7; D[1]=argc>2?atoi(argv[2]):8; D[2]=argc>3?atoi(argv[3]):9;
    double tlimit = argc>4? atof(argv[4]) : 10.0;
    if(argc>5) rngstate = (unsigned long)atoll(argv[5])*2654435761UL + 12345UL;
    if(rngstate==0) rngstate=1;
    int rp = argc>6? atoi(argv[6]) : 40;
    long budget = argc>7? atol(argv[7]) : 400;
    double kickmean = argc>8? atof(argv[8]) : 10.0;
    int forbpct = argc>9? atoi(argv[9]) : 50;
    int thresh = argc>10? atoi(argv[10]) : 2;
    const char *outf = argc>11? argv[11] : "/work/solution.txt";
    build();
    used=calloc(N,sizeof(int)); cnt=calloc(N,sizeof(int)); forbid=calloc(N,sizeof(int));
    path=malloc(sizeof(int)*N); bestpath=malloc(sizeof(int)*N); curpath=malloc(sizeof(int)*N); locpath=malloc(sizeof(int)*N);
    clock_t t0=clock();
    bestlen=0;
    for(int s=0;s<N;s++){
        memset(used,0,sizeof(int)*N); memset(cnt,0,sizeof(int)*N); plen=0;
        addv(s); extend(rp);
        for(int i=0;i<plen/2;i++){ int t=path[i]; path[i]=path[plen-1-i]; path[plen-1-i]=t; }
        extend(rp);
        try_best();
    }
    fprintf(stderr,"phase1 best=%d\n",bestlen);
    int curlen=bestlen; memcpy(curpath,bestpath,sizeof(int)*bestlen);
    reset_from(curpath,curlen);
    long iter=0,acc=0,since=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        iter++;
        int k = 1 + (int)(-log(urand()+1e-12)*kickmean);
        if(k>curlen-2) k=curlen-2; if(k<1) k=1;
        if(xr()&1) for(int i=0;i<plen/2;i++){ int t=path[i]; path[i]=path[plen-1-i]; path[plen-1-i]=t; }
        memset(forbid,0,sizeof(int)*N);
        int useF = (int)(xr()%100) < forbpct;
        for(int i=0;i<k;i++){ if(useF) forbid[path[plen-1]]=1; deltop(); }
        extend_dfs(budget);
        for(int i=0;i<plen/2;i++){ int t=path[i]; path[i]=path[plen-1-i]; path[plen-1-i]=t; }
        extend_dfs(budget);
        memset(forbid,0,sizeof(int)*N);
        if(plen >= curlen - thresh){
            acc++; curlen=plen; memcpy(curpath,path,sizeof(int)*plen);
            if(plen>bestlen){ since=0; }
        } else {
            reset_from(curpath,curlen);
        }
        since++;
        if(since > 20000 && bestlen>0){ /* restart from best */
            curlen=bestlen; memcpy(curpath,bestpath,sizeof(int)*bestlen);
            reset_from(curpath,curlen); since=0;
        }
    }
    try_best();
    save(outf);
    fprintf(stderr,"iterations=%ld acc=%ld best=%d\n",iter,acc,bestlen);
    return 0;
}
