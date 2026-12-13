#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int W=47,H=47,NC;
typedef unsigned long long u64;
int shapes[8][7][2] = {
{{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}},
{{0,0},{0,1},{0,2},{0,3},{1,2},{2,2},{2,3}},
{{0,0},{0,1},{1,1},{2,0},{2,1},{2,2},{2,3}},
{{0,0},{0,2},{1,0},{1,1},{1,2},{2,0},{3,0}},
{{0,0},{0,2},{1,0},{1,1},{1,2},{2,2},{3,2}},
{{0,0},{1,0},{2,0},{2,1},{2,2},{3,0},{3,2}},
{{0,2},{0,3},{1,2},{2,0},{2,1},{2,2},{2,3}},
{{0,2},{1,2},{2,0},{2,1},{2,2},{3,0},{3,2}}
};
typedef struct { int n; int dy[5]; u64 m[5]; int cells[7]; } Pl;
Pl **pls; int *npl; int *cap;
u64 *rows; u64 FULL;
int (*solcells)[7]; int nsol=0;
int maxholes=4, curholes=0, nholes=0;
long long nodes=0; double tlimit; int timeout=0;
int (*bestsol)[7]; int bestn=-1;
unsigned int rngstate=12345;
static unsigned int rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>17; rngstate^=rngstate<<5; return rngstate; }

void build(){
    pls=calloc(NC,sizeof(Pl*)); npl=calloc(NC,sizeof(int)); cap=calloc(NC,sizeof(int));
    for(int s=0;s<8;s++) for(int dx=-3;dx<W;dx++) for(int dy=-3;dy<H;dy++){
        int ok=1; int cs[7];
        for(int k=0;k<7;k++){ int x=shapes[s][k][0]+dx, y=shapes[s][k][1]+dy;
            if(x<0||x>=W||y<0||y>=H){ok=0;break;} cs[k]=y*W+x; }
        if(!ok) continue;
        Pl p; memset(&p,0,sizeof(Pl));
        for(int k=0;k<7;k++){ int y=cs[k]/W,x=cs[k]%W;
            int found=-1; for(int j=0;j<p.n;j++) if(p.dy[j]==y) found=j;
            if(found<0){ found=p.n++; p.dy[found]=y; }
            p.m[found]|=1ULL<<x; }
        for(int k=0;k<7;k++) p.cells[k]=cs[k];
        for(int k=0;k<7;k++){ int c=cs[k];
            if(npl[c]==cap[c]){ cap[c]=cap[c]?cap[c]*2:64; pls[c]=realloc(pls[c],sizeof(Pl)*cap[c]); }
            pls[c][npl[c]++]=p; }
    }
}
int fits(Pl*p){ for(int j=0;j<p->n;j++) if(rows[p->dy[j]] & p->m[j]) return 0; return 1; }
void put(Pl*p){ for(int j=0;j<p->n;j++) rows[p->dy[j]] |= p->m[j]; }
void unput(Pl*p){ for(int j=0;j<p->n;j++) rows[p->dy[j]] &= ~p->m[j]; }
int firstempty(){ for(int y=0;y<H;y++) if(rows[y]!=FULL){ u64 v=~rows[y]&FULL; return y*W+__builtin_ctzll(v); } return -1; }
int remcount(){ int r=0; for(int y=0;y<H;y++) r+=__builtin_popcountll(~rows[y]&FULL); return r; }

int rec(){
    nodes++;
    if((nodes&4095)==0){ if((double)clock()/CLOCKS_PER_SEC>tlimit){timeout=1; return 0;} }
    int i=firstempty();
    if(i<0){ if(nsol>bestn){ bestn=nsol; memcpy(bestsol,solcells,sizeof(int)*7*nsol);} return 1; }
    int rem=remcount();
    if((rem-(maxholes-curholes))%7!=0) return 0;
    if((rem-(maxholes-curholes))/7 + nsol < bestn) return 0;
    int n=npl[i];
    int *order=malloc(sizeof(int)*n); for(int k=0;k<n;k++) order[k]=k;
    for(int k=n-1;k>0;k--){int j=rnd()%(k+1); int t=order[k];order[k]=order[j];order[j]=t;}
    for(int k=0;k<n;k++){
        Pl*p=&pls[i][order[k]];
        if(fits(p)){
            put(p); memcpy(solcells[nsol],p->cells,sizeof(int)*7); nsol++;
            int r=rec(); if(r){free(order);return 1;}
            nsol--; unput(p);
            if(timeout){free(order);return 0;}
        }
    }
    free(order);
    if(curholes<maxholes){
        rows[i/W] |= 1ULL<<(i%W); curholes++;
        int r=rec(); if(r) return 1;
        curholes--; rows[i/W] &= ~(1ULL<<(i%W));
        if(timeout) return 0;
    }
    return 0;
}
int main(int argc,char**argv){
    W=atoi(argv[1]); H=atoi(argv[2]);
    tlimit=argc>3?atof(argv[3]):10.0;
    rngstate=argc>4?(unsigned)atoi(argv[4]):12345;
    if(argc>5) maxholes=atoi(argv[5]);
    NC=W*H; FULL=(W>=64)?~0ULL:((1ULL<<W)-1);
    rows=calloc(H,sizeof(u64));
    solcells=malloc(sizeof(int)*7*400); bestsol=malloc(sizeof(int)*7*400);
    build();
    int r=rec();
    printf("W=%d H=%d result=%d bestn=%d nodes=%lld timeout=%d\n",W,H,r,bestn,nodes,timeout);
    if(bestn>0){
        char fn[64]; sprintf(fn,"sol_%dx%d.txt",W,H);
        FILE*f=fopen(fn,"w");
        for(int k=0;k<bestn;k++){ for(int j=0;j<7;j++) fprintf(f,"%d %d ",bestsol[k][j]%W,bestsol[k][j]/W); fprintf(f,"\n"); }
        fclose(f);
    }
    return 0;
}
