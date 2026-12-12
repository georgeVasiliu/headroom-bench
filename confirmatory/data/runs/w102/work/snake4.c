#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504

static int nb[N][6];
static int inpath[N];
static int pcnt[N];
static int buf[N];
static int s, m;
static int bestm;
static int bestp[N];
static unsigned long long rngstate;
static long long dfsnodes;
static int locbest, locpath[N];

static inline unsigned long long rnd64(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline int rndint(int n){return (int)(rnd64()%(unsigned long long)n);}
static inline int vidx(int x,int y,int z){return (x*NY+y)*NZ+z;}
static inline int pat(int i){return buf[(s+i)%N];}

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
static inline void addv(int v,int tail){
    if(tail) buf[(s+m)%N]=v; else { s=(s+N-1)%N; buf[s]=v; }
    m++; inpath[v]=1;
    int i; for(i=0;i<6;i++) pcnt[nb[v][i]]++;
}
static inline void remv(int tail){
    int v;
    if(tail){ m--; v=buf[(s+m)%N]; }
    else { v=buf[s]; s=(s+1)%N; m--; }
    inpath[v]=0;
    int i; for(i=0;i<6;i++) pcnt[nb[v][i]]--;
}
static inline void clearall(void){
    int i; for(i=0;i<N;i++){inpath[i]=0;pcnt[i]=0;} m=0; s=0;
}
static void setpath(const int*a,int len){
    int i; clearall();
    for(i=0;i<len;i++) addv(a[i],1);
}
static void dfs(void){
    if(dfsnodes<=0) return;
    dfsnodes--;
    if(m>locbest){
        locbest=m;
        int i; for(i=0;i<m;i++) locpath[i]=pat(i);
        if(m>bestm){ bestm=m; memcpy(bestp,locpath,sizeof(int)*m); }
    }
    int cand[12], side[12], nc=0, i;
    int te=pat(m-1), he=pat(0);
    for(i=0;i<6;i++){ int w=nb[te][i]; if(!inpath[w]&&pcnt[w]==1) {cand[nc]=w;side[nc]=1;nc++;} }
    for(i=0;i<6;i++){ int w=nb[he][i]; if(!inpath[w]&&pcnt[w]==1) {cand[nc]=w;side[nc]=0;nc++;} }
    if(nc==0) return;
    for(i=nc-1;i>0;i--){ int j=rndint(i+1); int t=cand[i];cand[i]=cand[j];cand[j]=t; t=side[i];side[i]=side[j];side[j]=t; }
    for(i=0;i<nc;i++){
        if(dfsnodes<=0) return;
        addv(cand[i],side[i]);
        dfs();
        remv(side[i]);
    }
}
static int grow_both(void){
    int added=0,ch=1;
    while(ch){
        ch=0;
        while(1){
            int e=pat(m-1),cand[6],nc=0,i;
            for(i=0;i<6;i++){int w=nb[e][i]; if(!inpath[w]&&pcnt[w]==1) cand[nc++]=w;}
            if(nc==0) break;
            addv(cand[rndint(nc)],1); added++; ch=1;
        }
        /* reverse */
        int tmp[N],i,len=m; for(i=0;i<len;i++) tmp[i]=pat(i);
        clearall(); for(i=0;i<len;i++) addv(tmp[len-1-i],1);
    }
    return added;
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
    int K = argc>2? atoi(argv[2]) : 20;
    long long budget = argc>3? atoll(argv[3]) : 20000;
    double tlim = argc>4? atof(argv[4]) : 10.0;
    const char *out = argc>5? argv[5] : "best.txt";
    int restartgap = argc>6? atoi(argv[6]) : 200;
    clock_t t0=clock();
    bestm=0;
    clearall();
    addv(rndint(N),1);
    grow_both();
    bestm=m; { int i; for(i=0;i<m;i++) bestp[i]=pat(i);} 
    save_best(out);
    int lastsaved=bestm;
    long long iter=0, lastimp=0;
    while(1){
        if((iter&63)==0){
            double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
            if(el>tlim) break;
        }
        iter++;
        /* perturb current */
        if(iter-lastimp>restartgap){ setpath(bestp,bestm); lastimp=iter; }
        int t=1+rndint(K);
        if(t>=m) t=m-1;
        int sd=rndint(2);
        int i; for(i=0;i<t;i++) remv(sd);
        /* regrow */
        if(budget<=0){ grow_both(); locbest=m; }
        else { locbest=m; { int j; for(j=0;j<m;j++) locpath[j]=pat(j);} dfsnodes=budget; dfs(); }
        setpath(locpath,locbest);
        if(locbest>bestm){ bestm=locbest; memcpy(bestp,locpath,sizeof(int)*bestm); lastimp=iter; }
        if(bestm>lastsaved){ save_best(out); lastsaved=bestm; fprintf(stderr,"best %d iter %lld\n",bestm,iter); }
    }
    fprintf(stderr,"final best %d iter %lld\n",bestm,iter);
    return 0;
}
