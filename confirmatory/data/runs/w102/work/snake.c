#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504

static int nb[N][6];
static int pos[N];
static int path[N];
static int pcnt[N];
static int m;
static int bestp[N], bestm;
static unsigned long long rngstate;

static inline unsigned long long rnd64(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline int rndint(int n){return (int)(rnd64()%(unsigned long long)n);}

static inline int vidx(int x,int y,int z){return (x*NY+y)*NZ+z;}

void build(void){
    int x,y,z,k;
    for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
        int v=vidx(x,y,z),c=0;
        nb[v][c++]=vidx((x+1)%NX,y,z);
        nb[v][c++]=vidx((x+NX-1)%NX,y,z);
        nb[v][c++]=vidx(x,(y+1)%NY,z);
        nb[v][c++]=vidx(x,(y+NY-1)%NY,z);
        nb[v][c++]=vidx(x,y,(z+1)%NZ);
        nb[v][c++]=vidx(x,y,(z+NZ-1)%NZ);
        (void)k;
    }
}

static inline void addv(int v){
    pos[v]=m; path[m]=v; m++;
    int i; for(i=0;i<6;i++) pcnt[nb[v][i]]++;
}
static inline void removelast(void){
    m--; int v=path[m]; pos[v]=-1;
    int i; for(i=0;i<6;i++) pcnt[nb[v][i]]--;
}
static void reverse_path(void){
    int i; for(i=0;i<m;i++){ int v=path[i]; path[i]=path[m-1-i]; path[m-1-i]=v; }
    for(i=0;i<m;i++) pos[path[i]]=i;
}

/* grow at tail with randomized greedy; returns count added */
static int grow_tail(int mode){
    int added=0;
    while(1){
        int e=path[m-1];
        int cand[6],nc=0,i;
        for(i=0;i<6;i++){
            int w=nb[e][i];
            if(pos[w]==-1 && pcnt[w]==1) cand[nc++]=w;
        }
        if(nc==0) break;
        int pick;
        if(mode==0){ pick=cand[rndint(nc)]; }
        else {
            /* prefer candidate with most free neighbours (lookahead) */
            int bestscore=-1; int bl[6],nb2=0;
            for(i=0;i<nc;i++){
                int w=cand[i],j,s=0;
                for(j=0;j<6;j++){ int u=nb[w][j]; if(pos[u]==-1 && pcnt[u]==0) s++; }
                if(s>bestscore){bestscore=s;nb2=0;bl[nb2++]=w;}
                else if(s==bestscore) bl[nb2++]=w;
            }
            pick=bl[rndint(nb2)];
        }
        addv(pick); added++;
    }
    return added;
}

static void save_best(const char *fn){
    FILE*f=fopen(fn,"w");
    int i;
    for(i=0;i<m;i++){
        int v=path[i];
        fprintf(f,"%d %d %d\n", v/(NY*NZ), (v/NZ)%NY, v%NZ);
    }
    fclose(f);
}

int main(int argc,char**argv){
    build();
    rngstate = argc>1? strtoull(argv[1],0,10) : 12345;
    if(rngstate==0) rngstate=88172645463325252ULL;
    int K = argc>2? atoi(argv[2]) : 8;
    int mode = argc>3? atoi(argv[3]) : 0;
    double tlim = argc>4? atof(argv[4]) : 10.0;
    const char *out = argc>5? argv[5] : "best.txt";
    clock_t t0=clock();
    bestm=0;
    int i;
    for(i=0;i<N;i++){pos[i]=-1;pcnt[i]=0;}
    m=0;
    addv(rndint(N));
    grow_tail(mode);
    if(m>bestm){bestm=m;memcpy(bestp,path,sizeof(int)*m);save_best(out);}
    long long iter=0;
    while(1){
        if((iter&1023)==0){
            double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
            if(el>tlim) break;
        }
        iter++;
        int t=1+rndint(K);
        if(t>=m) t=m-1;
        int side=rndint(2);
        if(side) reverse_path();
        int j; for(j=0;j<t;j++) removelast();
        grow_tail(mode);
        if(m>bestm){bestm=m;memcpy(bestp,path,sizeof(int)*m);save_best(out);
            fprintf(stderr,"new best %d iter %lld\n",bestm,iter);
        }
    }
    fprintf(stderr,"final best %d\n",bestm);
    return 0;
}
