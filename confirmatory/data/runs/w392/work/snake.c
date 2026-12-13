#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)
#define DEG 6

static int adj[NV][DEG];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

static uint64_t rngstate = 88172645463325252ULL;
static inline uint64_t rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rndint(int n){ return (int)(rnd()%(uint64_t)n); }

static int cnt[NV];        /* number of used neighbors */
static int used[NV];
static int path[NV];
static int best[NV];
static int bestLen=0;

/* valid extension of endpoint e: neighbor v with cnt[v]==1 (only e) */
static int candidates(int e,int *out){
    int k=0;
    for(int i=0;i<DEG;i++){
        int v=adj[e][i];
        if(!used[v] && cnt[v]==1) out[k++]=v;
    }
    return k;
}

static void addv(int v,int *len,int *p){
    used[v]=1; p[(*len)++]=v;
    for(int i=0;i<DEG;i++) cnt[adj[v][i]]++;
}
static void remv(int v,int *len,int *p){
    /* only remove last */
    (*len)--; used[v]=0;
    for(int i=0;i<DEG;i++) cnt[adj[v][i]]--;
}

/* grow greedily from both ends; mode controls choice heuristic.
   path[0..len-1] is the current induced path. Returns final length. */
static int grow(int *len,int *p,int mode){
    int cand[6];
    for(;;){
        int kc=candidates(p[*len-1],cand);
        int kt=candidates(p[0],cand+3);
        int tot=kc+kt;
        if(tot==0) break;
        int side; /* 0 head, 1 tail */
        int c;
        if(kc==0) side=1;
        else if(kt==0) side=0;
        else side=(int)(rnd()&1);
        int *arr = side? (cand+3):cand;
        int k = side? kt:kc;
        if(mode==0){ c=arr[rndint(k)]; }
        else {
            /* warnsdorff-like: choose candidate with fewest onward options */
            int bestv=-1,bestk=99;
            for(int i=0;i<k;i++){
                int v=arr[i];
                /* temporarily pretend v used to count onward */
                used[v]=1;
                for(int j=0;j<DEG;j++) cnt[adj[v][j]]++;
                int nxt[6]; int kk=candidates(v,nxt);
                used[v]=0;
                for(int j=0;j<DEG;j++) cnt[adj[v][j]]--;
                if(kk<bestk || (kk==bestk && (rnd()&1))){ bestk=kk; bestv=v; }
            }
            c=bestv;
        }
        if(side==0) addv(c,len,p);
        else {
            /* add at front: shift */
            addv(c,len,p);
            /* rotate: move last element to front */
            int t=p[*len-1];
            for(int i=*len-1;i>0;i--) p[i]=p[i-1];
            p[0]=t;
        }
    }
    return *len;
}

static void rebuild(int len,int *p){
    memset(cnt,0,sizeof(cnt)); memset(used,0,sizeof(used));
    for(int i=0;i<len;i++){ int v=p[i]; used[v]=1; }
    for(int i=0;i<len;i++){ int v=p[i]; for(int j=0;j<DEG;j++) cnt[adj[v][j]]++; }
}

static void savebest(int len,int *p){
    if(len>bestLen){ bestLen=len; memcpy(best,p,len*sizeof(int)); }
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 10.0;
    int mode = argc>2? atoi(argv[2]) : 0;
    rngstate ^= (uint64_t)time(NULL)*2654435761u + (uint64_t)(argc>3?atoi(argv[3]):1);

    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=vid(x,y,z), k=0;
        adj[v][k++]=vid((x+1)%NX,y,z); adj[v][k++]=vid((x+NX-1)%NX,y,z);
        adj[v][k++]=vid(x,(y+1)%NY,z); adj[v][k++]=vid(x,(y+NY-1)%NY,z);
        adj[v][k++]=vid(x,y,(z+1)%NZ); adj[v][k++]=vid(x,y,(z+NZ-1)%NZ);
    }
    /* sanity: degree */
    clock_t t0=clock();
    long long iters=0;
    int len, p[NV];
    int cur[NV], curLen=0;

    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        /* start fresh with random vertex */
        rebuild(0,p);
        len=0;
        addv(rndint(NV),&len,p);
        len=grow(&len,p,mode);
        iters++;
        if(len>bestLen){
            savebest(len,p);
            fprintf(stderr,"iter %lld len %d\n",iters,len);
        }
    }
    printf("%d\n",bestLen);
    for(int i=0;i<bestLen;i++){
        int v=best[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
        printf("%d %d %d\n",x,y,z);
    }
    return 0;
}
