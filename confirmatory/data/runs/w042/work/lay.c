#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* 2D torus 7x8 layers, chain construction for 3D torus 7x8x9 */
#define NX 7
#define NY 8
#define NZ 9
#define NP (NX*NY)     /* positions per layer */
#define NV (NP*NZ)

static int nb2[NP][4];
static inline int pid(int x,int y){return x*NY+y;}

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline unsigned rndn(unsigned n){ return (unsigned)(rnd()%(unsigned long long)n); }

static unsigned char forb[NP];   /* positions unavailable (previous layer set) */
static unsigned char vis[NP];    /* visited in current layer */
static int path[NP];
static int bestp[NP]; static int bestlen;
static int cands[NP][4]; static int ncand[NP]; static int curi[NP];
static long long budget, bt;

static int collect(int cur){
    int n=0, c[4];
    for(int k=0;k<4;k++){
        int w=nb2[cur][k];
        if(forb[w]||vis[w]) continue;
        int ok=1;
        for(int j=0;j<4;j++){ int u=nb2[w][j]; if(u!=cur && vis[u]){ok=0;break;} }
        if(ok) c[n++]=w;
    }
    for(int i=n-1;i>0;i--){ int j=rndn(i+1); int t=c[i];c[i]=c[j];c[j]=t; }
    for(int i=0;i<n;i++) cands[cur][i]=c[i];
    return n;
}

/* DFS from start (start already marked in forb) */
static void dfs(int start){
    bt=0;
    int depth=1; path[0]=start; vis[start]=1;
    ncand[start]=collect(start); curi[start]=0;
    bestlen=1; bestp[0]=start;
    while(depth>0){
        if(depth>bestlen){ bestlen=depth; memcpy(bestp,path,sizeof(int)*depth); }
        if(bestlen>=NP) break;
        int d=depth-1, cur=path[d];
        if(curi[cur]<ncand[cur]){
            int w=cands[cur][curi[cur]++];
            path[depth]=w; vis[w]=1; depth++;
            ncand[w]=collect(w); curi[w]=0;
        } else {
            depth--;
            if(depth>0) vis[path[depth]]=0;
            if(++bt>budget) break;
        }
    }
}

static int layerPath[NZ][NP]; static int layerLen[NZ];
static int bestTotal=0; static int bestLayer[NZ][NP]; static int bestLayerLen[NZ];

int main(int argc,char**argv){
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++){
        int v=pid(x,y);
        nb2[v][0]=pid((x+1)%NX,y);
        nb2[v][1]=pid((x+NX-1)%NX,y);
        nb2[v][2]=pid(x,(y+1)%NY);
        nb2[v][3]=pid(x,(y+NY-1)%NY);
    }
    unsigned long long seed = (argc>1)? strtoull(argv[1],0,10):1;
    rs = seed*2654435761ULL+12345;
    budget = (argc>2)? atoll(argv[2]) : 3000;
    int attempts = (argc>3)? atoi(argv[3]) : 200;
    for(int a=0;a<attempts;a++){
        memset(forb,0,NP);
        int s = rndn(NP);
        int total=0;
        int prevStart = s;
        for(int z=0;z<NZ;z++){
            /* forbidden: all of previous layer except entry port already set in forb */
            forb[prevStart]=0; /* entry port allowed */
            memset(vis,0,NP);
            dfs(prevStart);
            layerLen[z]=bestlen;
            memcpy(layerPath[z],bestp,sizeof(int)*bestlen);
            /* set forb = layer set */
            for(int i=0;i<bestlen;i++) forb[bestp[i]]=1;
            /* exit port = last vertex of bestp */
            prevStart = bestp[bestlen-1];
            total += bestlen;
            if(z==NZ-2){ /* next is last layer: forbid layer 0 entirely */
                for(int i=0;i<layerLen[0];i++) forb[layerPath[0][i]]=1;
            }
        }
        if(total>bestTotal){
            bestTotal=total;
            for(int z=0;z<NZ;z++){ bestLayerLen[z]=layerLen[z]; memcpy(bestLayer[z],layerPath[z],sizeof(int)*layerLen[z]); }
            /* write solution */
            FILE*f=fopen("lay_best.txt","w");
            for(int z=0;z<NZ;z++) for(int i=0;i<bestLayerLen[z];i++){
                int v=bestLayer[z][i]; int x=v/NY, y=v%NY;
                fprintf(f,"%d %d %d\n",x,y,z);
            }
            fclose(f);
            fprintf(stderr,"attempt %d total %d lens:",a,total);
            for(int z=0;z<NZ;z++) fprintf(stderr," %d",bestLayerLen[z]);
            fprintf(stderr,"\n");
        }
    }
    printf("BEST %d\n",bestTotal);
    return 0;
}
