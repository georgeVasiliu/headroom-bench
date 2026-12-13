#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 77
static uint64_t adj[N][2];
static int eu[4000],ev[4000],m;

static uint64_t rngstate=12345678901234567ULL;
static inline uint64_t xr(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rnd(int n){ return (int)(xr()%(uint64_t)n); }
static inline double rndd(void){ return (double)(xr()>>11)/9007199254740992.0; }
static inline int hasb(int u,int v){ return (adj[u][v>>6]>>(v&63))&1; }
static void addE(int u,int v){ adj[u][v>>6]|=1ULL<<(v&63); adj[v][u>>6]|=1ULL<<(u&63); eu[m]=u; ev[m]=v; m++; }
static void delI(int i){ int u=eu[i],v=ev[i]; adj[u][v>>6]&=~(1ULL<<(v&63)); adj[v][u>>6]&=~(1ULL<<(u&63)); m--; eu[i]=eu[m]; ev[i]=ev[m]; }

static int valid(int u,int v){
    uint64_t au0=adj[u][0], au1=adj[u][1];
    for(int w=0;w<2;w++){
        uint64_t aw=w?au1:au0;
        while(aw){
            int x=w*64+__builtin_ctzll(aw); aw&=aw-1;
            uint64_t t0=adj[x][0]&adj[v][0], t1=adj[x][1]&adj[v][1];
            if(x<64) t0&=~(1ULL<<x); else t1&=~(1ULL<<(x-64));
            if(t0||t1) return 0;
            uint64_t bx0=adj[x][0],bx1=adj[x][1];
            for(int w2=0;w2<2;w2++){
                uint64_t bx=w2?bx1:bx0;
                while(bx){
                    int y=w2*64+__builtin_ctzll(bx); bx&=bx-1;
                    if(y==u||y==v) continue;
                    uint64_t s0=adj[y][0]&adj[v][0], s1=adj[y][1]&adj[v][1];
                    if(u<64) s0&=~(1ULL<<u); else s1&=~(1ULL<<(u-64));
                    if(x<64) s0&=~(1ULL<<x); else s1&=~(1ULL<<(x-64));
                    if(y<64) s0&=~(1ULL<<y); else s1&=~(1ULL<<(y-64));
                    if(s0||s1) return 0;
                }
            }
        }
    }
    return 1;
}
static int bestm=0;
static const char*outfile;
static uint64_t badj[N][2]; static int beu[4000],bev[4000],bm;
static void savebest(void){
    if(m<=bestm) return; bestm=m;
    memcpy(badj,adj,sizeof(adj)); memcpy(beu,eu,sizeof(int)*m); memcpy(bev,ev,sizeof(int)*m); bm=m;
    FILE*f=fopen(outfile,"w");
    for(int i=0;i<m;i++) fprintf(f,"%d %d\n",eu[i]<ev[i]?eu[i]:ev[i], eu[i]<ev[i]?ev[i]:eu[i]);
    fclose(f);
}
static int ord[N*N][2],nord;
static void greedy_fill(void){
    for(int p=0;p<10;p++){
        int added=0;
        for(int i=nord-1;i>0;i--){ int j=rnd(i+1); int a=ord[i][0],b=ord[i][1]; ord[i][0]=ord[j][0]; ord[i][1]=ord[j][1]; ord[j][0]=a; ord[j][1]=b; }
        for(int t=0;t<nord;t++){ int u=ord[t][0], v=ord[t][1]; if(hasb(u,v)) continue; if(valid(u,v)){ addE(u,v); added++; } }
        savebest(); if(!added) break;
    }
}
static uint64_t sadj[N][2]; static int seu[4000],sev[4000],sm;
static void save_state(void){ memcpy(sadj,adj,sizeof(adj)); memcpy(seu,eu,sizeof(int)*m); memcpy(sev,ev,sizeof(int)*m); sm=m; }
static void restore_state(void){ memcpy(adj,sadj,sizeof(adj)); memcpy(eu,seu,sizeof(int)*sm); memcpy(ev,sev,sizeof(int)*sm); m=sm; }
static void restore_best(void){ memcpy(adj,badj,sizeof(adj)); memcpy(eu,beu,sizeof(int)*bm); memcpy(ev,bev,sizeof(int)*bm); m=bm; }

int main(int argc,char**argv){
    double tlim=argc>1?atof(argv[1]):10.0;
    const char*infile=argc>2?argv[2]:0;
    outfile=argc>3?argv[3]:"gbest.txt";
    if(argc>4) rngstate=strtoull(argv[4],0,10)|1;
    nord=0; for(int u=0;u<N;u++) for(int v=u+1;v<N;v++){ ord[nord][0]=u; ord[nord][1]=v; nord++; }
    memset(adj,0,sizeof(adj)); m=0;
    if(infile){ FILE*f=fopen(infile,"r"); int a,b; while(f&&fscanf(f,"%d %d",&a,&b)==2) addE(a,b); if(f)fclose(f); }
    bestm=0; savebest();
    clock_t t0=clock(); long iters=0; int maxt=3000;
    /* polish: try adding any valid edge */
    greedy_fill();
    int curm=m, stall=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
        iters++;
        save_state();
        int k=1+rnd(6); if(k>m)k=m;
        for(int t=0;t<k;t++) delI(rnd(m));
        greedy_fill();
        if(m>curm){ curm=m; stall=0; }
        else if(m==curm){ stall++; if(rndd()<0.5) restore_state(); }
        else { if(rndd()<0.01) curm=m; else restore_state(); stall++; }
        if(stall>maxt){ restore_best(); curm=m; stall=0; maxt=3000+rnd(3000); }
    }
    fprintf(stderr,"GEN BEST %d iters %ld\n",bestm,iters);
    return 0;
}
