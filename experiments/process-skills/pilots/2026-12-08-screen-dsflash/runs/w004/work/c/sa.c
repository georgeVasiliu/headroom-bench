#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define MAXN 23
int N;
int id(int x,int y){return x*N+y;}
/* hyperedges */
int *heA,*heB,*heC; int nhe, caphe;
int *vhe; /* CSR: for each vertex, list of hyperedge ids */
int *vstart, *vlist;
void addhe(int a,int b,int c){ if(nhe==caphe){caphe=caphe?caphe*2:1024; heA=realloc(heA,caphe*4);heB=realloc(heB,caphe*4);heC=realloc(heC,caphe*4);} heA[nhe]=a;heB[nhe]=b;heC[nhe]=c;nhe++; }
int state[MAXN*MAXN];
int violcnt[MAXN*MAXN]; /* not used */
int heviol; 
int inHE(int h){ return state[heA[h]]&&state[heB[h]]&&state[heC[h]]; }
unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
int degv[MAXN*MAXN];
int bestsize; int bestset[MAXN*MAXN];
void record(){
    int s=0; for(int v=0;v<N*N;v++) s+=state[v];
    if(heviol==0 && s>bestsize){ bestsize=s; memcpy(bestset,state,sizeof(int)*N*N); }
}
int main(int argc,char**argv){
    N=atoi(argv[1]);
    int restarts = argc>2?atoi(argv[2]):20;
    long iters = argc>3?atol(argv[3]):2000000;
    double lam = argc>4?atof(argv[4]):1.2;
    nhe=0;caphe=0;heA=heB=heC=NULL;
    for(int x=0;x<N;x++)for(int y=0;y<N;y++){
        for(int dx=-2*N;dx<=2*N;dx++)for(int dy=-2*N;dy<=2*N;dy++){
            if(dx==0&&dy==0) continue;
            int ax=x+dx, ay=y+dy, bx=x-2*dx, by=y-2*dy;
            if(ax<0||ax>=N||ay<0||ay>=N) continue;
            if(bx<0||bx>=N||by<0||by>=N) continue;
            addhe(id(x,y),id(ax,ay),id(bx,by));
        }
    }
    /* build CSR */
    memset(degv,0,sizeof degv);
    for(int h=0;h<nhe;h++){ degv[heA[h]]++;degv[heB[h]]++;degv[heC[h]]++; }
    vstart=malloc(sizeof(int)*(N*N+1)); vstart[0]=0;
    for(int v=0;v<N*N;v++) vstart[v+1]=vstart[v]+degv[v];
    vlist=malloc(sizeof(int)*vstart[N*N]);
    int *fill=calloc(N*N,sizeof(int));
    for(int h=0;h<nhe;h++){ vlist[vstart[heA[h]]+fill[heA[h]]++]=h; vlist[vstart[heB[h]]+fill[heB[h]]++]=h; vlist[vstart[heC[h]]+fill[heC[h]]++]=h; }
    fprintf(stderr,"N=%d hyperedges=%d\n",N,nhe);
    bestsize=-1;
    int V=N*N;
    for(int rs=0;rs<restarts;rs++){
        /* random initial */
        for(int v=0;v<V;v++) state[v]=(int)(rnd()%2);
        heviol=0; for(int h=0;h<nhe;h++) if(inHE(h)) heviol++;
        double T=1.0;
        for(long it=0; it<iters; it++){
            /* pick random vertex */
            int v=(int)(rnd()%V);
            /* compute delta */
            int before=0,after=0;
            for(int k=vstart[v];k<vstart[v+1];k++){ int h=vlist[k]; if(inHE(h)) before++; }
            state[v]^=1;
            for(int k=vstart[v];k<vstart[v+1];k++){ int h=vlist[k]; if(inHE(h)) after++; }
            int dS = state[v]?1:-1;
            double delta = lam*(after-before) - dS;
            if(delta<=0 || exp(-delta/T) > (double)(rnd()%100000)/100000.0){ heviol += after-before; }
            else { state[v]^=1; }
            if((it&1023)==0){ record(); }
            T *= 0.999995;
            if(T<0.02) T=0.02;
        }
        record();
        fprintf(stderr,"restart %d best=%d heviol=%d\n",rs,bestsize,heviol);
    }
    printf("BEST %d\n",bestsize);
    for(int y=0;y<N;y++){ for(int x=0;x<N;x++) if(bestset[id(x,y)]) printf("%d %d\n",x,y); }
    return 0;
}
