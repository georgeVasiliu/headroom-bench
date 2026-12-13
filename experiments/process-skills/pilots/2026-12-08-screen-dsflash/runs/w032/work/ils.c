#define main greedy_main
#include "greedy.c"
#undef main
#include <time.h>
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
int sol[400]; int nsol;
static int fill(void){ // raster greedy fill on current rows, appends to cur
    for(int y=0;y<N;y++)for(int x=0;x<N;x++){
        int c=y*N+x; if((rows[y]>>x)&1) continue;
        int s=candStart[c],e=candStart[c+1],nv=0;
        for(int i=s;i<e;i++){int q=candList[i]; if(isValid(q))buf[nv++]=q;}
        if(!nv)continue;
        int pick=buf[xrand()%nv];
        placeP(pick); cur[ncur++]=pick;
    }
    return ncur;
}
static void save(const char*path,int*a,int n){FILE*f=fopen(path,"w");for(int i=0;i<n;i++){int p=a[i];for(int j=0;j<7;j++){int c=pcells[p][j];fprintf(f,"%d %d",c%N,c/N);if(j<6)fprintf(f," ");}fprintf(f,"\n");}fclose(f);}
int main(int argc,char**argv){
    double tlim=argc>1?atof(argv[1]):20.0; unsigned long long seed=argc>2?strtoull(argv[2],0,10):1;
    rng=seed*2654435761ULL+12345; FULL=(1ULL<<N)-1; genShapes(); genPlacements(); buildCand();
    nsol=0; double t0=now();
    int passes=0;
    while(now()-t0<tlim*0.35){  // phase1: random restarts
        memset(rows,0,sizeof(rows)); ncur=0; fill(); passes++;
        if(ncur>nsol){nsol=ncur; memcpy(sol,cur,sizeof(int)*ncur);}
    }
    // phase2: iterated local search from best
    int T[400]; int nt;
    while(now()-t0<tlim){
        // rebuild from best sol
        memset(rows,0,sizeof(rows)); ncur=0;
        memcpy(cur,sol,sizeof(int)*nsol); ncur=nsol;
        for(int i=0;i<ncur;i++) placeP(cur[i]);
        // remove k random pieces
        int k=1+xrand()%40;
        for(int r=0;r<k&&ncur>0;r++){
            int idx=xrand()%ncur; int p=cur[idx];
            int r0=prow[p]; rows[r0]^=pmask[p][0]; rows[r0+1]^=pmask[p][1]; rows[r0+2]^=pmask[p][2]; rows[r0+3]^=pmask[p][3];
            cur[idx]=cur[ncur-1]; ncur--;
        }
        fill(); passes++;
        if(ncur>nsol){nsol=ncur; memcpy(sol,cur,sizeof(int)*ncur); save("solution.txt",sol,nsol); fprintf(stderr,"best %d\n",nsol);}
    }
    save("solution.txt",sol,nsol);
    printf("BEST %d passes %d\n",nsol,passes);
    return 0;
}
