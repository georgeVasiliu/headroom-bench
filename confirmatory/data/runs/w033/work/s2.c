#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
static int nb[N][6];
static inline int vid(int x,int y,int z){ return (x*8+y)*9+z; }

static unsigned long long rng_state = 0x1234567ULL;
static inline unsigned long long rnd(){ rng_state^=rng_state<<13; rng_state^=rng_state>>7; rng_state^=rng_state<<17; return rng_state; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static double rndd(){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static char inpath[N];
static int cur[N], curlen;
static int best[N], bestlen=0;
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

static inline int okc(int v,int attach){
    if(inpath[v]) return 0;
    for(int k=0;k<6;k++){
        int w=nb[v][k];
        if(w==attach) continue;
        if(inpath[w]) return 0;
    }
    return 1;
}

/* grow from end of cur (cur[curlen-1]) with fail-first + noise; returns new length */
static int grow(int noise){
    while(curlen<N){
        int b=cur[curlen-1];
        int cand[6],nc=0;
        for(int k=0;k<6;k++){ int w=nb[b][k]; if(okc(w,b)) cand[nc++]=w; }
        if(nc==0) break;
        int pick;
        if(nc==1) pick=cand[0];
        else {
            /* score by free-neighbor count, add noise */
            int bsc=1<<28, ch[6], nch=0;
            for(int i=0;i<nc;i++){
                int w=cand[i], cnt=0;
                for(int k=0;k<6;k++) if(!inpath[nb[w][k]]) cnt++;
                int sc=cnt*100 + rndint(100+noise*40);
                if(sc<bsc){bsc=sc;nch=0;ch[nch++]=w;}
                else if(sc==bsc){ch[nch++]=w;}
            }
            pick=ch[rndint(nch)];
        }
        cur[curlen++]=pick; inpath[pick]=1;
    }
    return curlen;
}

static void setpath(const int*p,int m){
    memcpy(cur,p,m*sizeof(int)); curlen=m;
    memset(inpath,0,sizeof(inpath));
    for(int i=0;i<m;i++) inpath[p[i]]=1;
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
    double limit=(argc>1)?atof(argv[1]):5.0;
    if(argc>2) rng_state = strtoull(argv[2],0,10)*2654435761ULL+12345;
    t_start=elapsed();
    long long it=0;
    int bestsince=0;
    while(elapsed()-t_start<limit){
        if(curlen==0 || bestsince>3000){
            /* random restart */
            int s=rndint(N);
            cur[0]=s; curlen=1;
            memset(inpath,0,sizeof(inpath)); inpath[s]=1;
            grow(rndint(3));
            if(curlen>bestlen){bestlen=curlen;memcpy(best,cur,curlen*sizeof(int));save_best("best.txt");bestsince=0;}
            bestsince++;
            it++;
            continue;
        }
        /* kick: truncate to random shorter prefix */
        int m=curlen;
        int k = 1 + rndint( m<40? m/2 : 25 );
        int nl = m-k; if(nl<2) nl=2;
        setpath(best,nl); /* start from best prefix */
        if(rnd()&1){
            /* also try growing from the other end occasionally: reverse then grow */
        }
        grow(rndint(4));
        if(curlen>bestlen){bestlen=curlen;memcpy(best,cur,curlen*sizeof(int));save_best("best.txt");bestsince=0;}
        else {
            bestsince++;
            /* accept equal to diversify: keep cur as is */
        }
        it++;
    }
    printf("bestlen=%d it=%lld\n",bestlen,it);
    return 0;
}
