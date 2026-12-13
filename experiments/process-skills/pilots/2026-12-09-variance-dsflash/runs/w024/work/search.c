#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 77
static uint64_t adj[N][2];
static int eu[4000], ev[4000];
static int m;

static uint64_t rngstate = 88172645463325252ULL;
static inline uint64_t xr(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rnd(int n){ return (int)(xr()%(uint64_t)n); }

static inline void setb(int u,int v){ adj[u][v>>6] |= 1ULL<<(v&63); }
static inline void clrb(int u,int v){ adj[u][v>>6] &= ~(1ULL<<(v&63)); }
static inline int hasb(int u,int v){ return (adj[u][v>>6]>>(v&63))&1; }

static void addE(int u,int v){ setb(u,v); setb(v,u); eu[m]=u; ev[m]=v; m++; }
static void delI(int i){ int u=eu[i],v=ev[i]; clrb(u,v); clrb(v,u); m--; eu[i]=eu[m]; ev[i]=ev[m]; }

/* adding edge uv: C4 iff path len3 u..v exists; C5 iff path len4 exists */
static int valid(int u,int v){
    uint64_t au0=adj[u][0], au1=adj[u][1];
    for(int w=0;w<2;w++){
        uint64_t aw = w?au1:au0;
        while(aw){
            int x = w*64 + __builtin_ctzll(aw); aw &= aw-1;
            /* C4: x in N(u), need z in N(x) cap N(v), z!=x (z!=u automatic since u not in N(v)) */
            uint64_t t0=adj[x][0]&adj[v][0], t1=adj[x][1]&adj[v][1];
            if(x<64) t0 &= ~(1ULL<<x); else t1 &= ~(1ULL<<(x-64));
            if(t0||t1) return 0;
            /* C5: u-x-y-z-v */
            uint64_t bx0=adj[x][0], bx1=adj[x][1];
            for(int w2=0;w2<2;w2++){
                uint64_t bx = w2?bx1:bx0;
                while(bx){
                    int y = w2*64 + __builtin_ctzll(bx); bx &= bx-1;
                    if(y==u||y==v) continue;
                    uint64_t s0=adj[y][0]&adj[v][0], s1=adj[y][1]&adj[v][1];
                    if(u<64) s0 &= ~(1ULL<<u); else s1 &= ~(1ULL<<(u-64));
                    if(x<64) s0 &= ~(1ULL<<x); else s1 &= ~(1ULL<<(x-64));
                    if(y<64) s0 &= ~(1ULL<<y); else s1 &= ~(1ULL<<(y-64));
                    if(s0||s1) return 0;
                }
            }
        }
    }
    return 1;
}

static int bestm=0;
static uint64_t bestadj[N][2];
static const char *outfile;

static void savebest(void){
    if(m<=bestm) return;
    bestm=m;
    memcpy(bestadj,adj,sizeof(adj));
    FILE *f=fopen(outfile,"w");
    for(int i=0;i<m;i++) if(eu[i]<ev[i]) fprintf(f,"%d %d\n",eu[i],ev[i]); else fprintf(f,"%d %d\n",ev[i],eu[i]);
    fclose(f);
}

static int order[N*N][2];
static int nord;

static void greedy_fill(int passes){
    for(int p=0;p<passes;p++){
        int added=0;
        /* shuffle pairs */
        for(int i=nord-1;i>0;i--){ int j=rnd(i+1); int a=order[i][0],b=order[i][1]; order[i][0]=order[j][0]; order[i][1]=order[j][1]; order[j][0]=a; order[j][1]=b; }
        for(int i=0;i<nord;i++){
            int u=order[i][0], v=order[i][1];
            if(hasb(u,v)) continue;
            if(valid(u,v)){ addE(u,v); added++; }
        }
        savebest();
        if(!added) break;
    }
}

int main(int argc,char**argv){
    outfile = argc>2?argv[2]:"best.txt";
    double tlim = argc>1?atof(argv[1]):10.0;
    if(argc>3) rngstate = strtoull(argv[3],0,10)|1;
    nord=0;
    for(int u=0;u<N;u++) for(int v=u+1;v<N;v++){ order[nord][0]=u; order[nord][1]=v; nord++; }
    clock_t t0=clock();
    long iter=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
        /* fresh greedy */
        memset(adj,0,sizeof(adj)); m=0;
        greedy_fill(6);
        /* ILS */
        while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
            iter++;
            int k=1+rnd(4);
            if(k>m) k=m;
            for(int i=0;i<k;i++) delI(rnd(m));
            greedy_fill(4);
            /* accept only if >= previous best-ish: restart if worse than bestm by a lot */
            if(m < bestm-6){ break; }
        }
    }
    fprintf(stderr,"best %d iters %ld\n",bestm,iter);
    return 0;
}
