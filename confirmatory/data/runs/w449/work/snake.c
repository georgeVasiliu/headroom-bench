#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
#define NX 7
#define NY 8
#define NZ 9

static int adj[N][6];
static int cnt[N];
static char inP[N];
static int P[N];
static int bestpath[N];
static int bestdepth;

static unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long rnd(){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return rngstate; }
static inline int rndint(int n){ return (int)(rnd() % (unsigned long long)n); }

static int budget;
static int globbest;
static int globpath[N];
static double tlimit;
static clock_t t0;

void save(void){
    FILE*f=fopen("solution.txt","w");
    for(int i=0;i<globbest;i++){
        int v=globpath[i];
        int z=v%NZ, t=v/NZ, y=t%NY, x=t/NY;
        fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
}

void dfs(int depth){
    if(depth > bestdepth){ bestdepth = depth; memcpy(bestpath, P, depth*sizeof(int)); }
    if(budget <= 0) return;
    int e = P[depth-1];
    int cand[6], nc=0;
    for(int i=0;i<6;i++){ int u=adj[e][i]; if(!inP[u] && cnt[u]==1) cand[nc++]=u; }
    for(int i=nc-1;i>0;i--){ int j=rndint(i+1); int t=cand[i];cand[i]=cand[j];cand[j]=t; }
    for(int i=0;i<nc;i++){
        int u=cand[i];
        if(budget<=0) return;
        budget--;
        P[depth]=u; inP[u]=1;
        for(int j=0;j<6;j++){ int w=adj[u][j]; if(!inP[w]) cnt[w]++; }
        dfs(depth+1);
        for(int j=0;j<6;j++){ int w=adj[u][j]; if(!inP[w]) cnt[w]--; }
        inP[u]=0;
        int c=0; for(int j=0;j<6;j++) if(inP[adj[u][j]]) c++;
        cnt[u]=c;
    }
}

static int m;
static void append(int u){
    P[m]=u; inP[u]=1;
    for(int j=0;j<6;j++){ int w=adj[u][j]; if(!inP[w]) cnt[w]++; }
    m++;
}
static void remove_last(void){
    m--;
    int u=P[m];
    inP[u]=0;
    for(int j=0;j<6;j++){ int w=adj[u][j]; if(!inP[w]) cnt[w]--; }
    int c=0; for(int j=0;j<6;j++) if(inP[adj[u][j]]) c++;
    cnt[u]=c;
}

int main(int argc,char**argv){
    // build adjacency
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=(x*NY+y)*NZ+z; int k=0;
        int xs[2]={(x+1)%NX,(x+NX-1)%NX};
        int ys[2]={(y+1)%NY,(y+NY-1)%NY};
        int zs[2]={(z+1)%NZ,(z+NZ-1)%NZ};
        for(int d=0;d<2;d++){ adj[v][k++]= (xs[d]*NY+y)*NZ+z; }
        for(int d=0;d<2;d++){ adj[v][k++]= (x*NY+ys[d])*NZ+z; }
        for(int d=0;d<2;d++){ adj[v][k++]= (x*NY+y)*NZ+zs[d]; }
    }
    tlimit = (argc>1)? atof(argv[1]) : 60.0;
    if(argc>2) rngstate ^= (unsigned long long)atoll(argv[2])*1000003ULL;
    t0 = clock();
    globbest = 0;

    // initial solution via randomized DFS
    memset(inP,0,sizeof inP); memset(cnt,0,sizeof cnt);
    m=0;
    int start = rndint(N);
    P[0]=start; inP[start]=1;
    for(int j=0;j<6;j++){ int w=adj[start][j]; cnt[w]++; }
    m=1;
    budget = 200000;
    bestdepth = 1; memcpy(bestpath,P,sizeof(int));
    dfs(1);
    m = bestdepth; memcpy(P,bestpath,bestdepth*sizeof(int));
    // rebuild state
    memset(inP,0,sizeof inP); memset(cnt,0,sizeof cnt);
    int mm=m; m=0;
    for(int i=0;i<mm;i++) append(P[i]);
    globbest=m; memcpy(globpath,P,m*sizeof(int)); save();
    fprintf(stderr,"init %d\n",m);

    int saved[N];
    long long iters=0;
    while(1){
        double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el > tlimit) break;
        iters++;
        if((iters & 1023)==0){ if(m>globbest){globbest=m;memcpy(globpath,P,m*sizeof(int));save();fprintf(stderr,"it %lld m=%d\n",iters,m);} }
        if(rnd()&1){ // reverse
            for(int i=0;i<m/2;i++){int t=P[i];P[i]=P[m-1-i];P[m-1-i]=t;}
        }
        int startm = m;
        memcpy(saved,P,sizeof(int));
        int kmax = m-2; if(kmax>60) kmax=60; if(kmax<1) { continue; }
        int k=1;
        while(k<kmax && (rnd()%3)==0) k++;
        for(int i=0;i<k;i++) remove_last();
        bestdepth = 0;
        budget = 3000;
        dfs(m);
        if(bestdepth >= startm){
            for(int i=m;i<bestdepth;i++) append(bestpath[i]);
        } else {
            for(int i=m;i<startm;i++) append(saved[i]);
        }
    }
    if(m>globbest){globbest=m;memcpy(globpath,P,m*sizeof(int));save();}
    fprintf(stderr,"final %d iters %lld\n",globbest,iters);
    return 0;
}
