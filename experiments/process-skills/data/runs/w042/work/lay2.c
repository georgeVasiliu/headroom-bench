#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NX 7
#define NY 8
#define NP (NX*NY)

static int nb2[NP][4];
static inline int pid(int x,int y){return x*NY+y;}

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline unsigned rndn(unsigned n){ return (unsigned)(rnd()%(unsigned long long)n); }

static unsigned char blocked[NP]; /* unavailable */
static unsigned char vis[NP];
static int path[NP];
static int bestp[NP]; static int bestlen;
static int cands[NP][4]; static int ncand[NP]; static int curi[NP];
static long long budget, bt;

static int collect(int cur){
    int n=0, c[4];
    for(int k=0;k<4;k++){
        int w=nb2[cur][k];
        if(blocked[w]||vis[w]) continue;
        int ok=1;
        for(int j=0;j<4;j++){ int u=nb2[w][j]; if(u!=cur && vis[u]){ok=0;break;} }
        if(ok) c[n++]=w;
    }
    for(int i=n-1;i>0;i--){ int j=rndn(i+1); int t=c[i];c[i]=c[j];c[j]=t; }
    for(int i=0;i<n;i++) cands[cur][i]=c[i];
    return n;
}

/* DFS from start (start must be allowed, not blocked) */
static void dfs(int start){
    bt=0;
    memset(vis,0,NP);
    int depth=1; path[0]=start; vis[start]=1;
    ncand[start]=collect(start); curi[start]=0;
    bestlen=1; bestp[0]=start;
    while(depth>0){
        if(depth>bestlen){ bestlen=depth; memcpy(bestp,path,sizeof(int)*depth); }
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

int main(int argc,char**argv){
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++){
        int v=pid(x,y);
        nb2[v][0]=pid((x+1)%NX,y);
        nb2[v][1]=pid((x+NX-1)%NX,y);
        nb2[v][2]=pid(x,(y+1)%NY);
        nb2[v][3]=pid(x,(y+NY-1)%NY);
    }
    rs = ((argc>1)?strtoull(argv[1],0,10):1)*2654435761ULL+12345;
    budget = (argc>2)? atoll(argv[2]) : 20000;
    int reps = (argc>3)? atoi(argv[3]) : 5;
    /* Step 1: find good free paths (no blocking) */
    int A[NP], alen=0;
    memset(blocked,0,NP);
    int best=0;
    for(int r=0;r<reps;r++){
        dfs(rndn(NP));
        if(bestlen>best){ best=bestlen; memcpy(A,bestp,sizeof(int)*bestlen); alen=bestlen; }
    }
    printf("free 2D max found: %d\n",alen);
    /* print A */
    for(int i=0;i<alen;i++) printf("(%d,%d) ",A[i]/NY,A[i]%NY);
    printf("\n");
    /* Step 2: for each p in A, blocked = A \ {p}, find best path from p */
    int bestb=0, bestport=-1;
    for(int t=0;t<alen;t++){
        int p=A[t];
        memset(blocked,0,NP);
        for(int i=0;i<alen;i++) blocked[A[i]]=1;
        blocked[p]=0;
        dfs(p);
        if(bestlen>bestb){ bestb=bestlen; bestport=p; }
    }
    printf("best complement path from port: %d (port (%d,%d))  sum=%d\n",bestb,bestport/NY,bestport%NY,bestb+alen);
    return 0;
}
