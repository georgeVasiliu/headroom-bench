#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define X 7
#define Y 8
#define Z 9
#define N (X*Y*Z)

static int adj[N][6];
static int inpath[N], blk[N], path[600], plen;
static int cnt0;
static int bestlen, bestpath[600];
static long nodes, nodebudget;
static double tlimit;
static struct timespec t0;
static unsigned long long rngstate = 88172645463325252ULL;
static const char *outfile = "/work/best.txt";

static inline unsigned long long rnd64(void){
    rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17;
    return rngstate;
}
static inline int rnd(int n){ return (int)(rnd64() % (unsigned long long)n); }
static double now(void){
    struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
    return (t.tv_sec-t0.tv_sec)+1e-9*(t.tv_nsec-t0.tv_nsec);
}

static void save(void){
    FILE *f=fopen(outfile,"w");
    if(!f) return;
    for(int i=0;i<bestlen;i++){
        int v=bestpath[i];
        fprintf(f,"%d %d %d\n", v/(Y*Z), (v/Z)%Y, v%Z);
    }
    fclose(f);
}

static inline void addv(int v){
    inpath[v]=1;
    for(int i=0;i<6;i++){
        int w=adj[v][i];
        if(!inpath[w]){ if(blk[w]==0) cnt0--; blk[w]++; }
    }
    path[plen++]=v;
}
static inline void remv(int v){
    plen--;
    for(int i=0;i<6;i++){
        int w=adj[v][i];
        if(!inpath[w]){ blk[w]--; if(blk[w]==0) cnt0++; }
    }
    inpath[v]=0;
}

static int cando = 1;

static void dfs(int head){
    if(!cando) return;
    if(++nodes > nodebudget) { cando=0; return; }
    if((nodes & 1023)==0 && now()>tlimit) { cando=0; return; }
    if(plen + cnt0 <= bestlen) return;
    int cand[6], sc[6], nc=0;
    for(int i=0;i<6;i++){
        int v=adj[head][i];
        if(!inpath[v] && blk[v]==1) cand[nc++]=v;
    }
    if(nc==0){
        if(plen>bestlen){ bestlen=plen; memcpy(bestpath,path,sizeof(int)*plen); save(); }
        return;
    }
    for(int k=0;k<nc;k++){
        int v=cand[k], c=0;
        for(int i=0;i<6;i++){ int w=adj[v][i]; if(!inpath[w] && blk[w]==0) c++; }
        sc[k]=c;
    }
    // insertion sort by sc ascending, random jitter
    for(int k=1;k<nc;k++){
        int v=cand[k], s=sc[k], j=k-1;
        while(j>=0 && sc[j]>s){ cand[j+1]=cand[j]; sc[j+1]=sc[j]; j--; }
        cand[j+1]=v; sc[j+1]=s;
    }
    // random tie shuffling: shuffle within equal-sc groups
    for(int k=0;k<nc;k++){
        int m=k; while(m+1<nc && sc[m+1]==sc[k]) m++;
        for(int a=m;a>k;a--){ int b=k+rnd(a-k+1); int t=cand[a]; cand[a]=cand[b]; cand[b]=t; }
    }
    for(int k=0;k<nc;k++){
        int v=cand[k];
        addv(v);
        dfs(v);
        remv(v);
        if(!cando) return;
    }
}

int main(int argc,char**argv){
    double tl = argc>1? atof(argv[1]) : 10.0;
    nodebudget = argc>2? atol(argv[2]) : 20000;
    if(argc>3) rngstate = strtoull(argv[3],0,10)*2654435761ULL + 12345;
    clock_gettime(CLOCK_MONOTONIC,&t0);
    tlimit = tl;
    // build graph
    for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){
        int v=(x*Y+y)*Z+z, k=0;
        int xs[3]={x,y,z}; int dim[3]={X,Y,Z};
        for(int d=0;d<3;d++){
            int w[3]={x,y,z};
            w[d]=(w[d]+1)%dim[d]; adj[v][k++]=(w[0]*Y+w[1])*Z+w[2];
            w[d]=(xs[d]-1+dim[d])%dim[d]; adj[v][k++]=(w[0]*Y+w[1])*Z+w[2];
        }
    }
    bestlen=0;
    // load nothing; start fresh
    while(now()<tlimit){
        int s=rnd(N);
        memset(inpath,0,sizeof(inpath));
        memset(blk,0,sizeof(blk));
        cnt0=N; plen=0; nodes=0; cando=1;
        addv(s);
        dfs(s);
        if(bestlen>=N) break;
    }
    save();
    fprintf(stderr,"best=%d\n",bestlen);
    printf("%d\n",bestlen);
    return 0;
}
