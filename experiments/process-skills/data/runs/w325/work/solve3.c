#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define DX 7
#define DY 8
#define DZ 9
#define N (DX*DY*DZ)
#define DEG 6
#define ELITE 48

static int nbr[N][DEG];
static int path[N], plen;
static int inpath[N];
static int adjc[N];
static int bestpath[N], bestlen = 0;
static int runpath[N], runbest = 0;
static int tmpbuf[N];
static unsigned long long rs = 88172645463325252ULL;
static const char *outfn = "best.txt";
static int acceptK = 0, prof = 0;
static clock_t T0;

typedef struct { int len; int p[N]; } Sol;
static Sol el[ELITE];
static int eln = 0;

static inline unsigned int rnd(void){
    rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17;
    return (unsigned int)(rs >> 32);
}
static inline int rndint(int n){ return (int)(rnd() % (unsigned int)n); }
static inline int vid(int x,int y,int z){ return (x*DY+y)*DZ+z; }

static void build_nbrs(void){
    for(int x=0;x<DX;x++)for(int y=0;y<DY;y++)for(int z=0;z<DZ;z++){
        int v=vid(x,y,z),k=0;
        nbr[v][k++]=vid((x+1)%DX,y,z);
        nbr[v][k++]=vid((x+DX-1)%DX,y,z);
        nbr[v][k++]=vid(x,(y+1)%DY,z);
        nbr[v][k++]=vid(x,(y+DY-1)%DY,z);
        nbr[v][k++]=vid(x,y,(z+1)%DZ);
        nbr[v][k++]=vid(x,y,(z+DZ-1)%DZ);
    }
}
static void clear_state(void){
    plen=0; memset(inpath,-1,sizeof(int)*N); memset(adjc,0,sizeof(int)*N);
}
static inline void add_vertex(int v){
    path[plen]=v; inpath[v]=plen; plen++;
    for(int i=0;i<DEG;i++) adjc[nbr[v][i]]++;
}
static inline void pop_vertex(void){
    int v=path[plen-1]; plen--;
    for(int i=0;i<DEG;i++) adjc[nbr[v][i]]--;
    inpath[v]=-1;
}
static void truncate(int len){ while(plen>len) pop_vertex(); }
static int collect(int *cand){
    int c=0; if(plen==0) return 0;
    int v=path[plen-1];
    for(int i=0;i<DEG;i++){
        int w=nbr[v][i];
        if(inpath[w]<0 && adjc[w]==1) cand[c++]=w;
    }
    return c;
}
static inline int freedeg(int w){
    int d=0;
    for(int j=0;j<DEG;j++){
        int u=nbr[w][j];
        if(inpath[u]<0 && adjc[u]==0) d++;
    }
    return d;
}
static void reverse_path(void){
    for(int i=0;i<plen;i++) tmpbuf[i]=path[plen-1-i];
    for(int i=0;i<plen;i++){ path[i]=tmpbuf[i]; inpath[path[i]]=i; }
}
static void save_best(void){
    FILE *f=fopen(outfn,"w");
    if(!f) return;
    for(int i=0;i<bestlen;i++){
        int v=bestpath[i];
        int z=v%DZ, y=(v/DZ)%DY, x=v/(DZ*DY);
        fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
}
static void restore(int *p,int n){
    clear_state();
    for(int i=0;i<n;i++) add_vertex(p[i]);
}

static void elite_insert(int *p,int n){
    int margin = 5;
    if(n < bestlen-margin) return;
    /* prune */
    int w=0;
    for(int i=0;i<eln;i++){
        if(el[i].len>=bestlen-margin) { if(w!=i) el[w]=el[i]; w++; }
    }
    eln=w;
    if(eln<ELITE){ el[eln].len=n; memcpy(el[eln].p,p,sizeof(int)*n); eln++; return; }
    /* replace shortest random-ish */
    int mi=0; for(int i=1;i<ELITE;i++) if(el[i].len<el[mi].len) mi=i;
    if(n>=el[mi].len){ el[mi].len=n; memcpy(el[mi].p,p,sizeof(int)*n); }
}

static void note_solution(void){
    if(runbest>bestlen){
        bestlen=runbest; memcpy(bestpath,runpath,sizeof(int)*bestlen);
        save_best();
        fprintf(stderr,"-> %d  t=%.2f\n",bestlen,(double)(clock()-T0)/CLOCKS_PER_SEC);
    }
}

/* ---- DFS with node budget ---- */
static long long nodes_left;
static int target;
static void dfs(void){
    if(nodes_left<=0) return;
    nodes_left--;
    if(plen>runbest){
        runbest=plen; memcpy(runpath,path,sizeof(int)*plen);
        if(runbest>=target){ nodes_left=0; return; }
    }
    int cand[DEG];
    int c=collect(cand);
    if(c==0) return;
    int key[DEG];
    for(int i=0;i<c;i++) key[i]=freedeg(cand[i])*8 + (int)(rnd()%8);
    for(int i=1;i<c;i++){
        int k=key[i],v=cand[i],j=i-1;
        while(j>=0 && key[j]>k){ key[j+1]=key[j]; cand[j+1]=cand[j]; key[j+1]=key[j]; j--; }
        key[j+1]=k; cand[j+1]=v;
    }
    for(int i=0;i<c;i++){
        add_vertex(cand[i]);
        dfs();
        pop_vertex();
        if(nodes_left<=0) return;
    }
}
static void greedy_extend(int noise){
    int cand[DEG];
    for(;;){
        int c=collect(cand);
        if(c==0) return;
        int pick;
        if(c==1) pick=cand[0];
        else{
            int bestd=99,nc=0,ties[DEG];
            for(int i=0;i<c;i++){
                int d=freedeg(cand[i]);
                if(d<bestd){bestd=d;nc=0;ties[nc++]=cand[i];}
                else if(d==bestd) ties[nc++]=cand[i];
            }
            if((int)(rnd()%100)<noise) pick=cand[rndint(c)];
            else pick=ties[rndint(nc)];
        }
        add_vertex(pick);
    }
}

int main(int argc,char**argv){
    if(argc>1) outfn=argv[1];
    double tl = argc>2?atof(argv[2]):60.0;
    if(argc>3) rs = (unsigned long long)strtoull(argv[3],0,10)*2654435761ULL+88172645463325252ULL;
    if(argc>4) acceptK=atoi(argv[4]);
    if(argc>5) prof=atoi(argv[5]);
    build_nbrs();
    clock_t t0=clock(); T0=t0;
    clear_state(); add_vertex(rndint(N));
    for(int r=0;r<3;r++){ greedy_extend(10); reverse_path(); }
    greedy_extend(10);
    runbest=plen; memcpy(runpath,path,sizeof(int)*plen); note_solution();
    elite_insert(bestpath,bestlen);
    fprintf(stderr,"init %d\n",bestlen);

    long long iters=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
        iters++;
        int srclen; int *src;
        int q=rndint(100);
        if(q<20 || eln==0){ src=bestpath; srclen=bestlen; }
        else { int e=rndint(eln); src=el[e].p; srclen=el[e].len; }
        restore(src,srclen);
        int r=rndint(100), L;
        if(r<50) L = srclen - 1 - rndint(1 + srclen/8);
        else if(r<85) L = srclen/2 + rndint(srclen - srclen/2);
        else L = 1 + rndint(srclen-1);
        if(L<1)L=1; if(L>srclen)L=srclen;
        truncate(L);
        if(rnd()%3==0) reverse_path();
        runbest=plen; memcpy(runpath,path,sizeof(int)*plen);
        target=bestlen+1;
        int b=rndint(100);
        if(prof==0) nodes_left = (b<70)? 300 : (b<95? 2000 : 20000);
        else if(prof==1) nodes_left = (b<20)? 1000 : (b<70? 10000 : 100000);
        else nodes_left = (b<85)? 1500 : 30000;
        dfs();
        int K = acceptK + rndint(3);
        if(runbest>=bestlen-K) elite_insert(runpath,runbest);
        note_solution();
    }
    fprintf(stderr,"iters=%lld best=%d eln=%d\n",iters,bestlen,eln);
    return 0;
}
