#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int adj[N][6];
static unsigned char inP[N];
static unsigned char adjCnt[N];
static int path[N], m;
static int best[N], bestm;
static unsigned long long rs = 88172645463325252ULL;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned)n); }
static inline int id(int x,int y,int z){ return (x*NY+y)*NZ+z; }
static double cpu(void){ return (double)clock()/CLOCKS_PER_SEC; }

static void build(void){
    int x,y,z;
    for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
        int v=id(x,y,z);
        adj[v][0]=id((x+1)%NX,y,z);
        adj[v][1]=id((x+NX-1)%NX,y,z);
        adj[v][2]=id(x,(y+1)%NY,z);
        adj[v][3]=id(x,(y+NY-1)%NY,z);
        adj[v][4]=id(x,y,(z+1)%NZ);
        adj[v][5]=id(x,y,(z+NZ-1)%NZ);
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
static inline int isAdj(int a,int b){
    for(int i=0;i<6;i++) if(adj[a][i]==b) return 1;
    return 0;
}
static void saveBest(const char *fn){
    FILE *f=fopen(fn,"w");
    if(!f) return;
    for(int i=0;i<bestm;i++){
        int v=best[i];
        int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY;
        fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
}

/* ---------- truncate-and-extend DFS ---------- */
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
        int u=c[i];
        addv(u); p[(*pm)++]=u;
        dfsExt(p,pm);
        (*pm)--; remv(u);
        if(nodes<=0) return;
    }
}

/* ---------- middle re-route DFS ---------- */
static int bV, bDeg, prefLen, suffLen;
static int seg[N], segBest[N], segBestLen, totalBest;
static long nodes2;

static void dfsCon(int x,int L){
    if(nodes2<=0) return;
    nodes2--;
    for(int i=0;i<6;i++){
        int y=adj[x][i];
        if(inP[y] || adjCnt[y]!=1) continue;
        int isb = isAdj(y,bV);
        addv(y);
        seg[L]=y;
        if(isb){
            int total = prefLen + (L+1) + suffLen;
            if(total>totalBest){ totalBest=total; segBestLen=L+1; memcpy(segBest,seg,(size_t)(L+1)*sizeof(int)); }
        } else {
            seg[L]=y;
            dfsCon(y,L+1);
        }
        remv(y);
        if(nodes2<=0) return;
    }
}

int main(int argc,char**argv){
    double tlim = argc>1? atof(argv[1]) : 10.0;
    if(argc>2) rs = (unsigned long long)atoll(argv[2])*2654435761ULL + 12345ULL;
    const char *fn = argc>3? argv[3] : "/work/best.txt";
    build();
    double t0=cpu();
    bestm=0;
    long iter=0;
    double tg = tlim*0.15; if(tg>3.0) tg=3.0;
    while(cpu()-t0<tg){
        iter++;
        memset(inP,0,sizeof(inP)); memset(adjCnt,0,sizeof(adjCnt)); m=0;
        int v=rnd(N);
        addv(v); path[m++]=v;
        while(1){
            int e=path[m-1];
            int c[6],sc[6]; int nc=candsOf(e,c);
            if(nc==0) break;
            for(int i=0;i<nc;i++) sc[i]=onward(c[i])*8+rnd(8);
            int bi=0; for(int i=1;i<nc;i++) if(sc[i]<sc[bi]) bi=i;
            if(rnd(20)==0) bi=rnd(nc);
            int u=c[bi]; addv(u); path[m++]=u;
        }
        if(m>bestm){ bestm=m; memcpy(best,path,(size_t)m*sizeof(int)); saveBest(fn); }
    }
    fprintf(stderr,"greedy done best=%d t=%.1f\n",bestm,cpu()-t0);
    long lns=0,stall=0,lastbest=bestm;
    long budget=600, budget2=3000;
    while(cpu()-t0<tlim){
        lns++;
        /* restore best */
        memcpy(path,best,(size_t)bestm*sizeof(int));
        m=bestm;
        memset(inP,0,sizeof(inP)); memset(adjCnt,0,sizeof(adjCnt));
        for(int i=0;i<m;i++) inP[path[i]]=1;
        for(int i=0;i<m;i++) for(int k=0;k<6;k++) adjCnt[adj[path[i]][k]]++;
        int mode = (rnd(3)==0)?0:1; /* 0: truncate, 1: middle reroute */
        if(mode==0 || m<6){
            int maxcut=m-1; if(maxcut<1) maxcut=1;
            int r=rnd(10), k;
            if(r<6) k=rnd(maxcut<100?maxcut:100)+1;
            else if(r<9) k=rnd(maxcut<250?maxcut:250)+1;
            else k=rnd(maxcut)+1;
            int keep=m-k; if(keep<1) keep=1;
            if(rnd(2)) for(int i=0;i<m/2;i++){ int t=path[i]; path[i]=path[m-1-i]; path[m-1-i]=t; }
            for(int j=m-1;j>=keep;j--) remv(path[j]);
            m=keep;
            lbLen=m; memcpy(lbPath,path,(size_t)m*sizeof(int));
            nodes=budget;
            dfsExt(path,&m);
            if(lbLen>bestm){ bestm=lbLen; memcpy(best,lbPath,(size_t)bestm*sizeof(int)); saveBest(fn);
                fprintf(stderr,"ext %ld t=%.1f len=%d\n",lns,cpu()-t0,bestm); }
        } else {
            /* middle reroute: remove v[i..j], reconnect v[i-1] to v[j+1] */
            int mm=m;
            int i = 1+rnd(mm-2);
            int maxj = mm-2;
            int jmaxlen = maxj-i+1; if(jmaxlen<1) continue;
            int r=rnd(10), R;
            if(r<6) R = rnd(jmaxlen<40?jmaxlen:40)+1;
            else R = rnd(jmaxlen)+1;
            int j = i+R-1;
            /* reverse sometimes so that both ends get variety */
            int rev = rnd(2);
            if(rev) for(int t=0;t<mm/2;t++){ int tmp=path[t]; path[t]=path[mm-1-t]; path[mm-1-t]=tmp; }
            /* now remove path[i..j] */
            int a=path[i-1];
            bV=path[j+1];
            prefLen=i; suffLen=mm-j-1;
            bDeg = (j+1==mm-1)?0:1;
            /* sanity: bDeg should equal adjCnt[bV] */
            bDeg = adjCnt[bV];
            for(int t=j;t>=i;t--) remv(path[t]);
            totalBest=mm; segBestLen=0;
            nodes2=budget2;
            dfsCon(a,0);
            if(totalBest>bestm){
                /* build new path */
                int np[N], nl=0;
                for(int t=0;t<i;t++) np[nl++]=path[t];
                for(int t=0;t<segBestLen;t++) np[nl++]=segBest[t];
                for(int t=j+1;t<mm;t++) np[nl++]=path[t];
                bestm=nl; memcpy(best,np,(size_t)nl*sizeof(int)); saveBest(fn);
                fprintf(stderr,"reroute %ld t=%.1f len=%d R=%d L=%d\n",lns,cpu()-t0,bestm,R,segBestLen);
            }
        }
        if(bestm>lastbest){ lastbest=bestm; stall=0; }
        else { stall++; if(stall%4000==0){ if(budget<5000) budget=budget*3/2; if(budget2<40000) budget2=budget2*3/2; } }
    }
    saveBest(fn);
    printf("final best %d (iters %ld lns %ld)\n",bestm,iter,lns);
    return 0;
}
