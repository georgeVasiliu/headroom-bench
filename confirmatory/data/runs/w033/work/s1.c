#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
static int nb[N][6];

static inline int vid(int x,int y,int z){ return (x*8+y)*9+z; }

static unsigned long long rng_state = 88172645463325252ULL;
static inline unsigned long long rnd(){ rng_state^=rng_state<<13; rng_state^=rng_state>>7; rng_state^=rng_state<<17; return rng_state; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }

static char inpath[N];
static int path[1024];
static int best[N];
static int bestlen=0;
static int curlen;

static double t_start;
static double elapsed(){ return (double)clock()/CLOCKS_PER_SEC; }

static void save_best(const char* fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<bestlen;i++){
        int v=best[i]; int z=v%9; int y=(v/9)%8; int x=v/72;
        fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
}

/* candidate test: v unused, adjacent to attach, no other in-path neighbor, not adjacent to other end */
static int ok(int v,int attach,int otherend){
    if(inpath[v]) return 0;
    for(int k=0;k<6;k++){
        int w=nb[v][k];
        if(w==attach) continue;
        if(inpath[w]) return 0;
    }
    return 1;
}

/* build path greedily from start; fail-first from both ends; randomness param */
static void greedy(int start,int noise){
    memset(inpath,0,sizeof(inpath));
    path[0]=start; inpath[start]=1;
    int lo=0, hi=0;
    int len=1;
    while(len<N){
        int candA[6],nA=0,candB[6],nB=0;
        int a=path[lo], b=path[hi];
        for(int k=0;k<6;k++){
            int w=nb[a][k];
            if(ok(w,a,b)) candA[nA++]=w;
        }
        for(int k=0;k<6;k++){
            int w=nb[b][k];
            if(ok(w,b,a)) candB[nB++]=w;
        }
        if(nA==0&&nB==0) break;
        int *cand; int nc; int atlow;
        if(nA==0){ cand=candB; nc=nB; atlow=0; }
        else if(nB==0){ cand=candA; nc=nA; atlow=1; }
        else if(nA<nB){ cand=candA; nc=nA; atlow=1; }
        else if(nB<nA){ cand=candB; nc=nB; atlow=0; }
        else { if(rnd()&1){cand=candA;nc=nA;atlow=1;} else {cand=candB;nc=nB;atlow=0;} }
        /* pick candidate: random among those; with noise, prefer candidates with fewest free neighbors */
        int pick;
        if(noise==0){ pick=cand[rndint(nc)]; }
        else {
            int bestscore=9999; int choices[6]; int nch=0;
            for(int i=0;i<nc;i++){
                int w=cand[i];
                int cnt=0;
                for(int k=0;k<6;k++){ if(!inpath[nb[w][k]]) cnt++; }
                /* score: fewer free neighbors preferred; random tie */
                int sc=cnt*4 + rndint(4);
                if(sc<bestscore){bestscore=sc;nch=0;choices[nch++]=w;}
                else if(sc==bestscore){choices[nch++]=w;}
            }
            pick=choices[rndint(nch)];
        }
        if(atlow){ lo--; path[lo]=pick; } else { hi++; path[hi]=pick; }
        inpath[pick]=1; len++;
    }
    curlen=len;
    if(len>bestlen){
        bestlen=len;
        memcpy(best,path+lo,len*sizeof(int));
        save_best("best.txt");
    }
}

int main(int argc,char**argv){
    int nx=7,ny=8,nz=9;
    for(int x=0;x<nx;x++)for(int y=0;y<ny;y++)for(int z=0;z<nz;z++){
        int v=vid(x,y,z); int c=0;
        nb[v][c++]=vid((x+1)%nx,y,z);
        nb[v][c++]=vid((x+nx-1)%nx,y,z);
        nb[v][c++]=vid(x,(y+1)%ny,z);
        nb[v][c++]=vid(x,(y+ny-1)%ny,z);
        nb[v][c++]=vid(x,y,(z+1)%nz);
        nb[v][c++]=vid(x,y,(z+nz-1)%nz);
    }
    double limit = (argc>1)?atof(argv[1]):5.0;
    t_start=elapsed();
    long long it=0;
    while(elapsed()-t_start < limit){
        int start=rndint(N);
        greedy(start, it&1);
        it++;
    }
    printf("bestlen=%d iterations=%lld\n",bestlen,it);
    return 0;
}
