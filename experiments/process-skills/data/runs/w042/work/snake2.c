#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

static int nb[NV][6];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline unsigned rndn(unsigned n){ return (unsigned)(rnd()%(unsigned long long)n); }

static unsigned char vis[NV];
static int path[NV];
static int bestPath[NV];
static int bestLen=0;

static void saveBest(int len){
    for(int i=0;i<len;i++) bestPath[i]=path[i];
    bestLen=len;
    FILE*f=fopen("best_tmp.txt","w");
    for(int i=0;i<len;i++){ int v=bestPath[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NY*NZ); fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f);
}

/* DFS with random candidate order, backtrack budget */
static long long backtracks;
static long long budget;
static int depth;

static int collect(int cur,int *cand){
    int n=0;
    for(int k=0;k<6;k++){
        int w=nb[cur][k];
        if(vis[w]) continue;
        int ok=1;
        for(int j=0;j<6;j++){ int u=nb[w][j]; if(u!=cur && vis[u]){ok=0;break;} }
        if(ok) cand[n++]=w;
    }
    /* shuffle */
    for(int i=n-1;i>0;i--){ int j=rndn(i+1); int t=cand[i];cand[i]=cand[j];cand[j]=t;}
    return n;
}

static int cands[NV][6];
static int ncand[NV];
static int curi[NV];

static void dfs_run(int start){
    memset(vis,0,NV);
    path[0]=start; vis[start]=1; depth=1;
    ncand[0]=collect(start,cands[0]); curi[0]=0;
    while(depth>0){
        if(depth>bestLen) saveBest(depth);
        int d=depth-1;
        if(curi[d]<ncand[d]){
            int w=cands[d][curi[d]++];
            /* w still unvisited? it was unvisited when collected and cannot have become visited */
            path[depth]=w; vis[w]=1; depth++;
            ncand[depth-1]=collect(w,cands[depth-1]); curi[depth-1]=0;
        } else {
            /* backtrack */
            depth--;
            vis[path[depth]]=0;
            backtracks++;
            if(backtracks>budget) return;
        }
    }
}

int main(int argc,char**argv){
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=vid(x,y,z);
        nb[v][0]=vid((x+1)%NX,y,z);
        nb[v][1]=vid((x+NX-1)%NX,y,z);
        nb[v][2]=vid(x,(y+1)%NY,z);
        nb[v][3]=vid(x,(y+NY-1)%NY,z);
        nb[v][4]=vid(x,y,(z+1)%NZ);
        nb[v][5]=vid(x,y,(z+NZ-1)%NZ);
    }
    if(argc>1) rs = strtoull(argv[1],0,10)*2654435761ULL+12345;
    budget = (argc>2)? atoll(argv[2]) : 100000;
    int runs = (argc>3)? atoi(argv[3]) : 20;
    for(int r=0;r<runs;r++){
        backtracks=0;
        dfs_run(rndn(NV));
        fprintf(stderr,"run %d best %d\n",r,bestLen);
    }
    printf("best=%d\n",bestLen);
    return 0;
}
