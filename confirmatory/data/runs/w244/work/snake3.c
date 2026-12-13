#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int adj[N][6];
static unsigned char inP[N], adjCnt[N];
static int path[N], m;
static int best[N], bestm;
static int cur[N], curm;
static int tmpG[N];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned)n); }
static inline int id(int x,int y,int z){ return (x*NY+y)*NZ+z; }
static double cpu(void){ return (double)clock()/CLOCKS_PER_SEC; }
static void build(void){
    int x,y,z;
    for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
        int v=id(x,y,z);
        adj[v][0]=id((x+1)%NX,y,z); adj[v][1]=id((x+NX-1)%NX,y,z);
        adj[v][2]=id(x,(y+1)%NY,z); adj[v][3]=id(x,(y+NY-1)%NY,z);
        adj[v][4]=id(x,y,(z+1)%NZ); adj[v][5]=id(x,y,(z+NZ-1)%NZ);
    }
}
static inline void addv(int v){ inP[v]=1; for(int i=0;i<6;i++) adjCnt[adj[v][i]]++; }
static inline void remv(int v){ inP[v]=0; for(int i=0;i<6;i++) adjCnt[adj[v][i]]--; }
static inline int candsOf(int e,int *c){
    int nc=0;
    for(int i=0;i<6;i++){ int u=adj[e][i]; if(!inP[u] && adjCnt[u]==1) c[nc++]=u; }
    return nc;
}
static inline int onward(int u){
    int k=0;
    for(int i=0;i<6;i++){ int v=adj[u][i]; if(!inP[v] && adjCnt[v]==0) k++; }
    return k;
}
static inline int isAdj(int a,int b){ for(int i=0;i<6;i++) if(adj[a][i]==b) return 1; return 0; }
static int checkPath(int *p,int L){
    static unsigned char seen[N];
    memset(seen,0,sizeof(seen));
    for(int i=0;i<L;i++){ if(seen[p[i]]) return 0; seen[p[i]]=1; }
    for(int i=0;i+1<L;i++) if(!isAdj(p[i],p[i+1])) return 0;
    for(int i=0;i<L;i++) for(int k=0;k<6;k++){ int w=adj[p[i]][k]; if(seen[w]){ int j=-1; for(int t=0;t<L;t++) if(p[t]==w){j=t;break;} if(j>=0 && (j-i>1||i-j>1)) return 0; } }
    return 1;
}
static void saveBest(const char *fn){
    if(!checkPath(best,bestm)){ fprintf(stderr,"SAVE REFUSED invalid bestm=%d\n",bestm); return; }
    FILE *f=fopen(fn,"w"); if(!f) return;
    for(int i=0;i<bestm;i++){ int v=best[i]; int z=v%NZ,t=v/NZ,y=t%NY,x=t/NY; fprintf(f,"%d %d %d\n",x,y,z); }
    fclose(f);
}
static int lbLen; static int lbPath[N]; static long nodes;
static void dfsExt(int *p,int *pm){
    if(*pm>lbLen){ lbLen=*pm; memcpy(lbPath,p,(size_t)(*pm)*sizeof(int)); }
    if(nodes<=0) return;
    nodes--;
    int e=p[*pm-1];
    int c[6],sc[6]; int nc=candsOf(e,c);
    if(nc==0) return;
    for(int i=0;i<nc;i++) sc[i]=onward(c[i])*8+rnd(8);
    for(int i=1;i<nc;i++){ int kc=c[i],ks=sc[i],j=i-1;
        while(j>=0 && sc[j]>ks){ c[j+1]=c[j]; sc[j+1]=sc[j]; j--; }
        c[j+1]=kc; sc[j+1]=ks; }
    for(int i=0;i<nc;i++){
        int u=c[i]; addv(u); p[(*pm)++]=u; dfsExt(p,pm); (*pm)--; remv(u);
        if(nodes<=0) return;
    }
}
/* set state from a path array of length L */
static void loadState(int *p,int L){
    memset(inP,0,sizeof(inP)); memset(adjCnt,0,sizeof(adjCnt));
    for(int i=0;i<L;i++) inP[p[i]]=1;
    for(int i=0;i<L;i++) for(int k=0;k<6;k++) adjCnt[adj[p[i]][k]]++;
}
static int greedyBuild(int start){
    memset(inP,0,sizeof(inP)); memset(adjCnt,0,sizeof(adjCnt));
    int L=0; int v=start; addv(v); tmpG[L++]=v;
    while(1){
        int e=tmpG[L-1];
        int c[6],sc[6]; int nc=candsOf(e,c);
        if(nc==0) break;
        for(int i=0;i<nc;i++) sc[i]=onward(c[i])*8+rnd(8);
        int bi=0; for(int i=1;i<nc;i++) if(sc[i]<sc[bi]) bi=i;
        if(rnd(25)==0) bi=rnd(nc);
        int u=c[bi]; addv(u); tmpG[L++]=u;
    }
    return L;
}
int main(int argc,char**argv){
    double tlim = argc>1? atof(argv[1]) : 10.0;
    if(argc>2) rs = (unsigned long long)atoll(argv[2])*2654435761ULL + 12345ULL;
    const char *fn = argc>3? argv[3] : "/work/best.txt";
    build();
    double t0=cpu();
    bestm=0;
    long iter=0,imp=0;
    double tg = tlim*0.10; if(tg>2.5) tg=2.5;
    /* init: randomized greedy */
    while(cpu()-t0<tg){
        iter++;
        int L=greedyBuild(rnd(N));
        if(L>bestm){ bestm=L; memcpy(best,cur,(size_t)L*sizeof(int)); memcpy(cur,cur,(size_t)L*sizeof(int)); curm=L; saveBest(fn); }
    }
    if(bestm==0){ bestm=greedyBuild(0); memcpy(best,cur,(size_t)bestm*sizeof(int)); saveBest(fn); }
    curm=bestm; memcpy(cur,best,(size_t)bestm*sizeof(int));
    fprintf(stderr,"greedy best=%d t=%.1f\n",bestm,cpu()-t0);
    long budget=300;
    long itersince=0;
    while(cpu()-t0<tlim){
        iter++;
        /* load current state */
        memcpy(path,cur,(size_t)curm*sizeof(int));
        int mm=curm;
        loadState(path,mm);
        int mode=rnd(100);
        int newlen;
        if(mode<80){
            /* truncate tail then extend */
            int maxcut=mm-1; if(maxcut<1) maxcut=1;
            int k = 1+rnd(maxcut<150?maxcut:150);
            if(rnd(8)==0) k=1+rnd(maxcut);
            int keep=mm-k; if(keep<1) keep=1;
            if(rnd(2)) for(int i=0;i<mm/2;i++){ int t=path[i]; path[i]=path[mm-1-i]; path[mm-1-i]=t; }
            for(int j=mm-1;j>=keep;j--) remv(path[j]);
            int pm=keep;
            lbLen=pm; memcpy(lbPath,path,(size_t)pm*sizeof(int));
            nodes=budget;
            dfsExt(path,&pm);
            memcpy(path,lbPath,(size_t)lbLen*sizeof(int));
            newlen=lbLen;
        } else {
            continue;
        }
        if(newlen>=curm){
            curm=newlen; memcpy(cur,path,(size_t)newlen*sizeof(int));
            if(newlen>bestm){ bestm=newlen; memcpy(best,path,(size_t)newlen*sizeof(int)); saveBest(fn); imp++;
                fprintf(stderr,"it %ld t=%.1f len=%d budget=%ld\n",iter,cpu()-t0,bestm,budget); }
        } else if(rnd(100)<3){
            curm=newlen; memcpy(cur,path,(size_t)newlen*sizeof(int));
        }
        if(curm<bestm-40){ curm=bestm; memcpy(cur,best,(size_t)bestm*sizeof(int)); }
        itersince++;
        if(itersince>20000){ itersince=0; if(budget<4000) budget=budget*4/3; }
        if(rnd(20000)==0){ int L=greedyBuild(rnd(N)); if(L>curm){ curm=L; memcpy(cur,tmpG,(size_t)L*sizeof(int)); if(L>bestm){bestm=L;memcpy(best,tmpG,(size_t)L*sizeof(int));saveBest(fn);} } }
    }
    saveBest(fn);
    printf("final best %d iters %ld imp %ld valid=%d\n",bestm,iter,imp,checkPath(best,bestm));
    return 0;
}
