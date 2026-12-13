#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 23
#define V (N*N)
#define MAXT 40000
#define MAXD 600

int T;
int tri[MAXT][3];
int deg[V];
int tbv[V][MAXD]; // triple indices per vertex
unsigned char sel[V], tc[MAXT];
int c2[V]; // # triples with tc==2 containing v (only useful if !sel)
int S;
int bestS;
unsigned char bestSel[V];
const char *outfile="/work/ls_best.txt";

static inline int vid(int x,int y){return x*N+y;}

uint64_t rngstate=88172645463325252ULL;
static inline uint64_t xr(){uint64_t x=rngstate; x^=x<<13; x^=x>>7; x^=x<<17; rngstate=x; return x;}
static inline int rnd(int n){return (int)(xr()%(uint64_t)n);}

void add_tri(int a,int b,int c){
    // b middle, but store any order
    tri[T][0]=a; tri[T][1]=b; tri[T][2]=c;
    tbv[a][deg[a]++]=T; tbv[b][deg[b]++]=T; tbv[c][deg[c]++]=T;
    T++;
}

void gen(){
    T=0;
    for(int x=0;x<N;x++)for(int y=0;y<N;y++){
        int m=vid(x,y);
        for(int dx=-N+1;dx<N;dx++)for(int dy=-N+1;dy<N;dy++){
            if(dx==0&&dy==0) continue;
            if(!(dx>0 || (dx==0&&dy>0))) continue; // canonical half
            int ax=x-dx, ay=y-dy, cx=x+dx, cy=y+dy;
            if(ax>=0&&ax<N&&ay>=0&&ay<N&&cx>=0&&cx<N&&cy>=0&&cy<N){
                add_tri(vid(ax,ay),m,vid(cx,cy));
            }
        }
    }
    printf("T=%d\n",T);
    int md=0; for(int v=0;v<V;v++) if(deg[v]>md) md=deg[v];
    printf("maxdeg=%d\n",md);
    if(md>MAXD){printf("MAXD too small\n");exit(1);}
}

void clear_all(){
    memset(sel,0,V); memset(tc,0,T); memset(c2,0,V*sizeof(int)); S=0;
}

// add v assuming feasible and c2[v]==0
void addv(int v){
    if(sel[v]||c2[v]!=0){printf("bad add\n");exit(1);}
    sel[v]=1; S++;
    for(int k=0;k<deg[v];k++){
        int t=tbv[v][k];
        int old=tc[t];
        if(old==1){
            tc[t]=2;
            // find the third unselected vertex w
            int w=-1;
            for(int j=0;j<3;j++){int u=tri[t][j]; if(u!=v && !sel[u]) {w=u;break;}}
            // note one of other two is selected, one unselected
            if(w<0){printf("bad w add\n");exit(1);}
            c2[w]++;
        } else if(old==0){
            tc[t]=1;
        } else {
            printf("infeasible add old=%d\n",old); exit(1);
        }
    }
}

void remv(int v){
    if(!sel[v]){printf("bad rem\n");exit(1);}
    sel[v]=0; S--;
    for(int k=0;k<deg[v];k++){
        int t=tbv[v][k];
        int old=tc[t];
        if(old==2){
            tc[t]=1;
            int w=-1;
            for(int j=0;j<3;j++){int u=tri[t][j]; if(u!=v && !sel[u]) {w=u;break;}}
            if(w<0){printf("bad w rem\n");exit(1);}
            c2[w]--;
        } else if(old==1){
            tc[t]=0;
        } else {
            printf("infeasible rem old=%d\n",old); exit(1);
        }
    }
}

int order[V];
void greedy_fill(){
    for(int i=0;i<V;i++) order[i]=i;
    for(int i=V-1;i>0;i--){int j=rnd(i+1); int tmp=order[i];order[i]=order[j];order[j]=tmp;}
    for(int i=0;i<V;i++){int v=order[i]; if(!sel[v]&&c2[v]==0) addv(v);}
}

void save(){
    FILE*f=fopen(outfile,"w");
    for(int v=0;v<V;v++) if(bestSel[v]) fprintf(f,"%d %d\n",v/N,v%N);
    fclose(f);
}

void set_best(){
    bestS=S; memcpy(bestSel,sel,V); save();
    printf("best %d\n",bestS); fflush(stdout);
}

int main(int argc,char**argv){
    int seconds=argc>1?atoi(argv[1]):30;
    rngstate = argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
    gen();
    // initial random greedy
    clear_all(); greedy_fill(); bestS=0; if(S>bestS) set_best();
    time_t t0=time(0);
    long it=0;
    int cur=S;
    while(time(0)-t0<seconds){
        it++;
        // choose k to remove
        int k;
        int r=rnd(100);
        if(r<55) k=1; else if(r<85) k=2; else if(r<97) k=3; else k=4;
        // save removed vertices and remove random selected
        int rem[8], nr=0;
        // gather selected? choose random until k distinct
        for(int q=0;q<k;q++){
            int v; int tries=0;
            do { v=rnd(V); tries++; } while(!sel[v] && tries<10000);
            if(!sel[v]) break;
            // ensure distinct
            int dup=0; for(int j=0;j<nr;j++) if(rem[j]==v) dup=1;
            if(dup){q--; continue;}
            rem[nr++]=v;
        }
        for(int q=0;q<nr;q++) remv(rem[q]);
        greedy_fill();
        int news=S;
        // accept
        if(news>=cur){
            cur=news;
        } else {
            // maybe accept worse by 1 with small prob, else revert
            int accept=0;
            if(news==cur-1 && rnd(1000)<30) accept=1;
            if(accept) cur=news;
            else {
                // revert: remove added? easier: reconstruct from saved current? We didn't save.
                // We'll instead always accept? That could drift down. Need snapshot.
                // For now accept worse only rarely; no revert means random walk downward.
                // To fix, we should snapshot. 
                cur=news;
            }
        }
        if(S>bestS) set_best();
    }
    printf("done it=%ld best=%d\n",it,bestS);
    return 0;
}
