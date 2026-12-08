#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

static int nbr[NV][6], nbc[NV];
static int inpath[NV], cnt[NV];
static int buf[2*NV]; static int S, L;
static int best[2*NV]; static int bestL = 0;
static long nodes, budget;
static unsigned long long rngs;

static inline unsigned rnd(void){ rngs ^= rngs<<13; rngs ^= rngs>>7; rngs ^= rngs<<17; return (unsigned)rngs; }
static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void savebest(void){
    FILE *f = fopen("best.txt","w");
    for(int i=0;i<L;i++){
        int v = buf[S+i];
        int z = v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
        fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
    bestL = L;
    memcpy(best, buf+S, L*sizeof(int));
}

static void addfront(int w){ S--; buf[S]=w; inpath[w]=1; L++; for(int k=0;k<nbc[w];k++) cnt[nbr[w][k]]++; }
static void addback(int w){ buf[S+L]=w; inpath[w]=1; L++; for(int k=0;k<nbc[w];k++) cnt[nbr[w][k]]++; }
static void undo_front(void){ int w=buf[S]; for(int k=0;k<nbc[w];k++) cnt[nbr[w][k]]--; inpath[w]=0; S++; L--; }
static void undo_back(void){ int w=buf[S+L-1]; for(int k=0;k<nbc[w];k++) cnt[nbr[w][k]]--; inpath[w]=0; L--; }

static int opts(int w){ /* free neighbors of w that would be extendable, i.e. count of neighbors u not in path with cnt[u]<=1 */
    int c=0;
    for(int k=0;k<nbc[w];k++){ int u=nbr[w][k]; if(!inpath[u] && cnt[u]<=1) c++; }
    return c;
}

static int dfs(void){
    nodes++;
    if(L > bestL){ bestL=L; savebest(); }
    if(nodes > budget) return 1;
    /* gather candidates for both ends */
    int cf[6], cb[6], nf=0, nb=0;
    int f = buf[S], b = buf[S+L-1];
    for(int k=0;k<nbc[f];k++){ int u=nbr[f][k]; if(!inpath[u] && cnt[u]==1) cf[nf++]=u; }
    for(int k=0;k<nbc[b];k++){ int u=nbr[b][k]; if(!inpath[u] && cnt[u]==1) cb[nb++]=u; }
    if(nf==0 && nb==0) return 0;
    /* score and sort: prefer candidate with fewer onward options */
    int sf[6], sb[6];
    for(int i=0;i<nf;i++) sf[i]=opts(cf[i]);
    for(int i=0;i<nb;i++) sb[i]=opts(cb[i]);
    /* insertion sort by score */
    for(int i=1;i<nf;i++){ int a=cf[i],s=sf[i],j=i-1; while(j>=0&&sf[j]>s){cf[j+1]=cf[j];sf[j+1]=sf[j];j--;} cf[j+1]=a;sf[j+1]=s; }
    for(int i=1;i<nb;i++){ int a=cb[i],s=sb[i],j=i-1; while(j>=0&&sb[j]>s){cb[j+1]=cb[j];sb[j+1]=sb[j];j--;} cb[j+1]=a;sb[j+1]=s; }
    /* randomize: with prob ~15% pick a random index among all */
    if(nf>1 && (rnd()%100) < 15){ int i=rnd()%nf; int t=cf[0]; cf[0]=cf[i]; cf[i]=t; }
    if(nb>1 && (rnd()%100) < 15){ int i=rnd()%nb; int t=cb[0]; cb[0]=cb[i]; cb[i]=t; }
    /* try front candidates */
    for(int i=0;i<nf;i++){
        addfront(cf[i]);
        if(dfs()) { undo_front(); return 1; }
        undo_front();
        if(nodes>budget) return 1;
        if(i>=1 && (rnd()%100)<40) break; /* limit branching */
    }
    for(int i=0;i<nb;i++){
        addback(cb[i]);
        if(dfs()) { undo_back(); return 1; }
        undo_back();
        if(nodes>budget) return 1;
        if(i>=1 && (rnd()%100)<40) break;
    }
    return 0;
}

int main(int argc,char**argv){
    double secs = argc>1?atof(argv[1]):10.0;
    rngs = argc>2?strtoull(argv[2],0,10):12345ULL;
    /* build graph */
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=vid(x,y,z), c=0;
        int xs[2]={(x+1)%NX,(x+NX-1)%NX};
        int ys[2]={(y+1)%NY,(y+NY-1)%NY};
        int zs[2]={(z+1)%NZ,(z+NZ-1)%NZ};
        for(int i=0;i<2;i++) nbr[v][c++]=vid(xs[i],y,z);
        for(int i=0;i<2;i++) nbr[v][c++]=vid(x,ys[i],z);
        for(int i=0;i<2;i++) nbr[v][c++]=vid(x,y,zs[i]);
        nbc[v]=c;
    }
    clock_t t0=clock();
    /* start with a simple greedy path along z */
    memset(inpath,0,sizeof inpath); memset(cnt,0,sizeof cnt);
    S=NV; L=0;
    budget = 2000000;
    long restarts=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < secs){
        /* random restart */
        memset(inpath,0,sizeof inpath); memset(cnt,0,sizeof cnt);
        S=NV; L=0;
        int st = rnd()%NV;
        addback(st);
        nodes=0;
        budget = 3000 + (restarts%20)*500;
        dfs();
        restarts++;
    }
    printf("best %d restarts %ld\n",bestL,restarts);
    return 0;
}
