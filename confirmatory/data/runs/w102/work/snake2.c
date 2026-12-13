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
static int bestm;
static int bestp[N];
static unsigned long long rngstate;

static inline unsigned long long rnd64(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline int rndint(int n){return (int)(rnd64()%(unsigned long long)n);}
static inline int vidx(int x,int y,int z){return (x*NY+y)*NZ+z;}

void build(void){
    int x,y,z;
    for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
        int v=vidx(x,y,z),c=0;
        nb[v][c++]=vidx((x+1)%NX,y,z);
        nb[v][c++]=vidx((x+NX-1)%NX,y,z);
        nb[v][c++]=vidx(x,(y+1)%NY,z);
        nb[v][c++]=vidx(x,(y+NY-1)%NY,z);
        nb[v][c++]=vidx(x,y,(z+1)%NZ);
        nb[v][c++]=vidx(x,y,(z+NZ-1)%NZ);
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
static int grow_tail(void){
    int added=0;
    while(1){
        int e=path[m-1];
        int cand[6],nc=0,i;
        for(i=0;i<6;i++){
            int w=nb[e][i];
            if(pos[w]==-1 && pcnt[w]==1) cand[nc++]=w;
        }
        if(nc==0) break;
        addv(cand[rndint(nc)]); added++;
    }
    return added;
}
static void grow_both(void){
    int ch=1;
    while(ch){
        ch=grow_tail();
        reverse_path();
        ch|=grow_tail();
        reverse_path();
    }
}
static void save_best(const char *fn){
    FILE*f=fopen(fn,"w");
    int i;
    for(i=0;i<bestm;i++){
        int v=bestp[i];
        fprintf(f,"%d %d %d\n", v/(NY*NZ), (v/NZ)%NY, v%NZ);
    }
    fclose(f);
}
int main(int argc,char**argv){
    build();
    rngstate = argc>1? strtoull(argv[1],0,10) : 12345;
    if(rngstate==0) rngstate=88172645463325252ULL;
    int K = argc>2? atoi(argv[2]) : 15;
    int pctrestart = argc>3? atoi(argv[3]) : 5;
    double tlim = argc>4? atof(argv[4]) : 10.0;
    const char *out = argc>5? argv[5] : "best.txt";
    clock_t t0=clock();
    bestm=0;
    int i;
    for(i=0;i<N;i++){pos[i]=-1;pcnt[i]=0;}
    m=0;
    addv(rndint(N));
    grow_both();
    if(m>bestm){bestm=m;memcpy(bestp,path,sizeof(int)*m);save_best(out);}
    long long iter=0;
    while(1){
        if((iter&255)==0){
            double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
            if(el>tlim) break;
        }
        iter++;
        int t;
        if(rndint(100)<pctrestart){
            /* restart from best with small perturb or from scratch */
            if(rndint(2)==0 || bestm<5){
                for(i=0;i<N;i++){pos[i]=-1;pcnt[i]=0;}
                m=0; addv(rndint(N));
            } else {
                for(i=0;i<N;i++){pos[i]=-1;pcnt[i]=0;}
                m=0;
                for(i=0;i<bestm;i++) addv(bestp[i]);
                int tt=1+rndint(K/2+1);
                for(i=0;i<tt;i++) removelast();
            }
        } else {
            t=1+rndint(K);
            if(t>=m) t=m-1;
            int side=rndint(2);
            if(side) reverse_path();
            for(i=0;i<t;i++) removelast();
        }
        grow_both();
        if(m>bestm){bestm=m;memcpy(bestp,path,sizeof(int)*m);save_best(out);
            fprintf(stderr,"new best %d iter %lld\n",bestm,iter);
        }
    }
    fprintf(stderr,"final best %d\n",bestm);
    return 0;
}
