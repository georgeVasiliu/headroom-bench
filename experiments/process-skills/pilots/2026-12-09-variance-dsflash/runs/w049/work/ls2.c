#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 23
#define V (N*N)
#define MAXT 40000
#define MAXD 600
#define MAXADD 600

int T;
int tri[MAXT][3];
int deg[V];
int tbv[V][MAXD];
unsigned char sel[V], tc[MAXT];
int c2[V];
int blockv[V];
int S;
int bestS;
unsigned char bestSel[V];
const char *outfile="/work/ls2_best.txt";

static inline int vid(int x,int y){return x*N+y;}
uint64_t rngstate=88172645463325252ULL;
static inline uint64_t xr(){uint64_t x=rngstate; x^=x<<13; x^=x>>7; x^=x<<17; rngstate=x; return x;}
static inline int rnd(int n){return (int)(xr()%(uint64_t)n);}

void add_tri(int a,int b,int c){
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
            if(!(dx>0 || (dx==0&&dy>0))) continue;
            int ax=x-dx, ay=y-dy, cx=x+dx, cy=y+dy;
            if(ax>=0&&ax<N&&ay>=0&&ay<N&&cx>=0&&cx<N&&cy>=0&&cy<N)
                add_tri(vid(ax,ay),m,vid(cx,cy));
        }
    }
    int md=0; for(int v=0;v<V;v++) if(deg[v]>md) md=deg[v];
    fprintf(stderr,"T=%d maxdeg=%d\n",T,md);
}
void clear_all(){
    memset(sel,0,V); memset(tc,0,T); memset(c2,0,V*sizeof(int)); memset(blockv,0,V*sizeof(int)); S=0;
}
void addv(int v){
    sel[v]=1; S++;
    for(int k=0;k<deg[v];k++){
        int t=tbv[v][k]; int old=tc[t];
        if(old==1){
            tc[t]=2;
            int w=-1;
            for(int j=0;j<3;j++){int u=tri[t][j]; if(u!=v && !sel[u]) {w=u;break;}}
            c2[w]++;
            blockv[v]++;
            for(int j=0;j<3;j++){int u=tri[t][j]; if(u!=v && sel[u]) {blockv[u]++;break;}}
        } else if(old==0){
            tc[t]=1;
        } else { fprintf(stderr,"infeasible add old=%d\n",old); exit(1); }
    }
}
void remv(int v){
    sel[v]=0; S--;
    for(int k=0;k<deg[v];k++){
        int t=tbv[v][k]; int old=tc[t];
        if(old==2){
            tc[t]=1;
            int w=-1;
            for(int j=0;j<3;j++){int u=tri[t][j]; if(u!=v && !sel[u]) {w=u;break;}}
            c2[w]--;
            blockv[v]--;
            for(int j=0;j<3;j++){int u=tri[t][j]; if(u!=v && sel[u]) {blockv[u]--;break;}}
        } else if(old==1){
            tc[t]=0;
        } else { fprintf(stderr,"infeasible rem old=%d\n",old); exit(1); }
    }
}
int order[V];
int addlist[MAXADD]; int nadd;
void greedy_fill(){
    for(int i=0;i<V;i++) order[i]=i;
    for(int i=V-1;i>0;i--){int j=rnd(i+1); int tmp=order[i];order[i]=order[j];order[j]=tmp;}
    nadd=0;
    for(int i=0;i<V;i++){int v=order[i]; if(!sel[v]&&c2[v]==0){ addv(v); addlist[nadd++]=v; }}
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
// pick a selected vertex among blockers of a random unselected w with c2=1 or 2
int pick_target_blocker(){
    int cand[V], nc=0;
    for(int v=0;v<V;v++) if(!sel[v] && c2[v]>=1 && c2[v]<=2) cand[nc++]=v;
    if(nc==0) return -1;
    int w=cand[rnd(nc)];
    // find selected blockers in tc==2 triples containing w
    int bl[6], nb=0;
    for(int k=0;k<deg[w];k++){
        int t=tbv[w][k];
        if(tc[t]==2){
            for(int j=0;j<3;j++){int u=tri[t][j]; if(u!=w && sel[u]){
                int dup=0; for(int q=0;q<nb;q++) if(bl[q]==u) dup=1;
                if(!dup) bl[nb++]=u;
            }}
        }
    }
    if(nb==0) return -1;
    return bl[rnd(nb)];
}
int main(int argc,char**argv){
    int seconds=argc>1?atoi(argv[1]):30;
    rngstate = argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
    gen();
    clear_all(); greedy_fill(); bestS=0; if(S>bestS) set_best();
    time_t t0=time(0);
    long it=0; int cur=S;
    int rem[8], nrem;
    while(time(0)-t0<seconds){
        it++;
        nrem=0;
        int mode=rnd(100);
        int k;
        if(mode<50) k=1; else if(mode<80) k=2; else if(mode<95) k=3; else k=4;
        // sometimes target a blocker
        if(rnd(100)<60){
            int b=pick_target_blocker();
            if(b>=0){rem[nrem++]=b;}
        }
        while(nrem<k){
            int v=rnd(V);
            if(!sel[v]) continue;
            int dup=0; for(int j=0;j<nrem;j++) if(rem[j]==v) dup=1;
            if(dup) continue;
            rem[nrem++]=v;
        }
        for(int q=0;q<nrem;q++) remv(rem[q]);
        greedy_fill();
        int news=S;
        int accept = (news>=cur);
        if(!accept){
            int diff=cur-news;
            // simulated annealing-ish: accept small worsening sometimes
            int prob = diff==1?20: (diff==2?1:0);
            if(rnd(1000)<prob) accept=1;
        }
        if(accept){ cur=news; }
        else {
            // undo additions
            for(int q=nadd-1;q>=0;q--) remv(addlist[q]);
            for(int q=0;q<nrem;q++) addv(rem[q]);
        }
        if(S>bestS) set_best();
    }
    printf("done it=%ld best=%d\n",it,bestS);
    return 0;
}
