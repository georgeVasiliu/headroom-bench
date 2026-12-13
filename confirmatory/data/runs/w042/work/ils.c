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
static int buf[2*NV];
static int bestPath[NV]; static int bestLen=0;

static int cands[NV][6]; static int ncand[NV]; static int curi[NV];
static int path[NV]; /* current dfs path, path[0..depth-1] */
static int dfsBest; static int dfsBestPath[NV];
static long long budget, bt;

static void saveBest(void){
    FILE*f=fopen("ils_best.txt","w");
    for(int i=0;i<bestLen;i++){ int v=bestPath[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NY*NZ); fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f);
}

static int collect(int cur){
    int n=0,c[6];
    for(int k=0;k<6;k++){
        int w=nb[cur][k];
        if(vis[w]) continue;
        int ok=1;
        for(int j=0;j<6;j++){ int u=nb[w][j]; if(u!=cur && vis[u]){ok=0;break;} }
        if(ok) c[n++]=w;
    }
    for(int i=n-1;i>0;i--){ int j=rndn(i+1); int t=c[i];c[i]=c[j];c[j]=t; }
    for(int i=0;i<n;i++) cands[cur][i]=c[i];
    return n;
}

/* DFS extending path[0..base-1]; vis must be set for path[0..base-1] */
static void dfs(int base){
    bt=0; dfsBest=base; memcpy(dfsBestPath,path,sizeof(int)*base);
    int depth=base;
    { int cur=path[base-1]; ncand[cur]=collect(cur); curi[cur]=0; }
    while(depth>=base){
        if(depth>dfsBest){ dfsBest=depth; memcpy(dfsBestPath,path,sizeof(int)*depth); }
        int d=depth-1, cur=path[d];
        if(curi[cur]<ncand[cur]){
            int w=cands[cur][curi[cur]++];
            path[depth]=w; vis[w]=1; depth++;
            ncand[w]=collect(w); curi[w]=0;
        } else {
            depth--;
            if(depth>=base) vis[path[depth]]=0;
            if(++bt>budget) break;
        }
    }
}

int main(int argc,char**argv){
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=vid(x,y,z);
        nb[v][0]=vid((x+1)%NX,y,z); nb[v][1]=vid((x+NX-1)%NX,y,z);
        nb[v][2]=vid(x,(y+1)%NY,z); nb[v][3]=vid(x,(y+NY-1)%NY,z);
        nb[v][4]=vid(x,y,(z+1)%NZ); nb[v][5]=vid(x,y,(z+NZ-1)%NZ);
    }
    rs = ((argc>1)?strtoull(argv[1],0,10):1)*2654435761ULL+12345;
    long long iters = (argc>2)? atoll(argv[2]):1000000;
    budget = (argc>3)? atoll(argv[3]):2000;
    int maxcut = (argc>4)? atoi(argv[4]):40;
    /* init: greedy from random start */
    for(int trial=0;trial<200;trial++){
        memset(vis,0,NV);
        int s=rndn(NV); path[0]=s; vis[s]=1;
        bt=0; budget=100000; dfs(1); budget = (argc>3)? atoll(argv[3]):2000;
        if(dfsBest>bestLen){ bestLen=dfsBest; memcpy(bestPath,dfsBestPath,sizeof(int)*bestLen); saveBest(); }
    }
    fprintf(stderr,"init best %d\n",bestLen);
    for(long long it=0; it<iters; it++){
        /* choose cut */
        int rev = rndn(2);
        int keep = 1 + rndn(bestLen>1?bestLen-1:1);
        if(bestLen-keep > maxcut) keep = bestLen - 1 - rndn(maxcut);
        /* build retained part */
        memset(vis,0,NV);
        for(int i=0;i<keep;i++){
            int v = rev? bestPath[bestLen-1-i] : bestPath[i];
            path[i]=v; vis[v]=1;
        }
        dfs(keep);
        if(dfsBest>bestLen){
            bestLen=dfsBest;
            memcpy(bestPath,dfsBestPath,sizeof(int)*bestLen);
            saveBest();
            fprintf(stderr,"it %lld best %d\n",it,bestLen);
        }
    }
    printf("BEST %d\n",bestLen);
    return 0;
}
