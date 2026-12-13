#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define W 47
#define H 47
#define NC (W*H)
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

typedef struct { int n; int dy[4]; u64 m[4]; int cells[7]; } Pl;
Pl *pls[NC]; int npl[NC];

u64 rows[H];
u64 FULL = (1ULL<<W)-1;
int solcells[400][7]; int nsol=0;
int holes[8]; int nholes=0;
int best = 0;
int maxholes = 4;
int curholes=0;
long long nodes=0;
double t0, tlimit;
int timeout=0;
int bestsol[400][7]; int bestn=0;

int cmpcells(const void*a,const void*b){
    const Pl*x=a,*y=b; return 0;
}
unsigned int rngstate=12345;
unsigned int rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>17; rngstate^=rngstate<<5; return rngstate; }

void build(){
    for(int i=0;i<NC;i++){ pls[i]=NULL; npl[i]=0; }
    static Pl buf[NC*40]; int nb=0;
    for(int s=0;s<8;s++) for(int dx=-(W-1);dx<W;dx++) for(int dy=-(H-1);dy<H;dy++){
        int ok=1; int cs[7];
        for(int k=0;k<7;k++){ int x=shapes[s][k][0]+dx, y=shapes[s][k][1]+dy;
            if(x<0||x>=W||y<0||y>=H){ok=0;break;} cs[k]=y*W+x; }
        if(!ok) continue;
        Pl*p=&buf[nb++]; memset(p,0,sizeof(Pl));
        for(int k=0;k<7;k++){ int y=cs[k]/W,x=cs[k]%W;
            int found=-1; for(int j=0;j<p->n;j++) if(p->dy[j]==y) found=j;
            if(found<0){ found=p->n++; p->dy[found]=y; }
            p->m[found]|=1ULL<<x; }
        p->cells[0]=cs[0];
        // store cells in p->cells
        for(int k=0;k<7;k++) p->cells[k]=cs[k];
        // append to each cell
        for(int k=0;k<7;k++){ int c=cs[k];
            if(pls[c]==NULL){ pls[c]=malloc(sizeof(Pl)*64); }
            if(npl[c]%64==63){ /*not expected*/ }
            pls[c][npl[c]++]=*p; }
    }
}

int fits(Pl*p){
    for(int j=0;j<p->n;j++) if(rows[p->dy[j]] & p->m[j]) return 0;
    return 1;
}
void put(Pl*p){ for(int j=0;j<p->n;j++) rows[p->dy[j]] |= p->m[j]; }
void unput(Pl*p){ for(int j=0;j<p->n;j++) rows[p->dy[j]] &= ~p->m[j]; }

int firstempty(){
    for(int y=0;y<H;y++) if(rows[y]!=FULL){ u64 v=~rows[y]&FULL; int x=__builtin_ctzll(v); return y*W+x; }
    return -1;
}

int rec(){
    nodes++;
    if((nodes&1023)==0){ if((double)clock()/CLOCKS_PER_SEC>tlimit){timeout=1; return 0;} }
    int i=firstempty();
    if(i<0){ if(nsol>bestn){ bestn=nsol; memcpy(bestsol,solcells,sizeof(int)*7*nsol);} return 1; }
    // prune: remaining cells
    int rem=0; for(int y=0;y<H;y++) rem+=__builtin_popcountll(~rows[y]&FULL);
    if((rem-(maxholes-curholes))%7!=0) return 0;
    // try placements
    int n=npl[i];
    int order[128]; for(int k=0;k<n;k++) order[k]=k;
    for(int k=n-1;k>0;k--){int j=rnd()%(k+1); int t=order[k];order[k]=order[j];order[j]=t;}
    for(int k=0;k<n;k++){
        Pl*p=&pls[i][order[k]];
        if(fits(p)){
            put(p); memcpy(solcells[nsol],p->cells,sizeof(int)*7); nsol++;
            if(rec()) return 1;
            nsol--; unput(p);
            if(timeout) return 0;
        }
    }
    // hole option
    if(curholes<maxholes){
        rows[i/W] |= 1ULL<<(i%W); holes[curholes++]=i;
        if(rec()) return 1;
        curholes--; rows[i/W] &= ~(1ULL<<(i%W));
        if(timeout) return 0;
    }
    return 0;
}

int main(int argc,char**argv){
    double lim = argc>1?atof(argv[1]):10.0;
    rngstate = argc>2?(unsigned)atoi(argv[2]):12345;
    if(argc>3) maxholes=atoi(argv[3]);
    build();
    t0=(double)clock()/CLOCKS_PER_SEC; tlimit=lim;
    for(int y=0;y<H;y++) rows[y]=0;
    nsol=0; curholes=0;
    int r=rec();
    printf("result=%d bestn=%d nodes=%lld holes=%d\n",r,bestn,nodes,curholes);
    if(bestn>0){
        FILE*f=fopen("sol_c.txt","w");
        for(int k=0;k<bestn;k++){ for(int j=0;j<7;j++) fprintf(f,"%d %d ",bestsol[k][j]%W,bestsol[k][j]/W); fprintf(f,"\n"); }
        fclose(f);
    }
    return 0;
}
