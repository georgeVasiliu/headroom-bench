#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

static int nbr[NV][6];
static unsigned char inpath[NV];
static int deg[NV];
static int path[NV], plen;
static int best[NV], bestlen;
static int lb[NV], lblen;
static long long nodes, budget;
static double deadline;
static int stopped;
static int heur;

static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }
static unsigned long long rs;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>33); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

/* direction from path[plen-2] to path[plen-1]; returns axis*2+sign code or -1 */
static int lastdir(void){
    if(plen<2) return -1;
    int a=path[plen-2], b=path[plen-1];
    int ax=a/(NY*NZ), ay=(a/NZ)%NY, az=a%NZ;
    int bx=b/(NY*NZ), by=(b/NZ)%NY, bz=b%NZ;
    if(bx!=ax){ return ((bx==(ax+1)%NX)?0:1); }
    if(by!=ay){ return ((by==(ay+1)%NY)?2:3); }
    return ((bz==(az+1)%NZ)?4:5);
}
/* direction from v to w */
static int dirto(int v,int w){
    int ax=v/(NY*NZ), ay=(v/NZ)%NY, az=v%NZ;
    int bx=w/(NY*NZ), by=(w/NZ)%NY, bz=w%NZ;
    if(bx!=ax) return ((bx==(ax+1)%NX)?0:1);
    if(by!=ay) return ((by==(ay+1)%NY)?2:3);
    return ((bz==(az+1)%NZ)?4:5);
}
static inline int nopt(int w){
    int c=0;
    for(int i=0;i<6;i++){ int u=nbr[w][i]; if(!inpath[u] && deg[u]==1) c++; }
    return c;
}
static void dfs(int v){
    int list[6], key[6], nc=0, i, k;
    if(stopped) return;
    if(nodes++ > budget) return;
    if((nodes & 1023)==0 && now()>deadline){ stopped=1; return; }
    int ld = (heur>=3)? lastdir() : -1;
    for(i=0;i<6;i++){ int w=nbr[v][i]; if(!inpath[w] && deg[w]==1){
        list[nc]=w;
        int kv;
        if(heur==0) kv=(int)(rnd()%1000);
        else if(heur==1) kv=nopt(w);
        else if(heur==2) kv=-nopt(w);
        else if(heur==3){ int d=dirto(v,w); kv = (d==ld)?0:((d==(ld^1))?1:2)*100 + (int)(rnd()%100); }
        else if(heur==4){ int d=dirto(v,w); kv = ((d==ld)?0:((d==(ld^1))?1:2))*100 + nopt(w); }
        else if(heur==5){ int d=dirto(v,w); kv = ((d==ld)?0:((d==(ld^1))?1:2))*1000 + (int)(rnd()%1000); }
        else kv=(int)(rnd()%1000);
        key[nc]=kv; nc++; } }
    for(i=1;i<nc;i++){ int kk=key[i], ll=list[i], j=i-1;
        while(j>=0 && key[j]>kk){ key[j+1]=key[j]; list[j+1]=list[j]; j--; }
        key[j+1]=kk; list[j+1]=ll; }
    for(i=0;i<nc;i++){
        if(nodes>budget||stopped) return;
        int w=list[i];
        path[plen++]=w; inpath[w]=1;
        for(k=0;k<6;k++) deg[nbr[w][k]]++;
        if(plen>lblen){ lblen=plen; memcpy(lb,path,sizeof(int)*plen); }
        if(plen>bestlen){ bestlen=plen; memcpy(best,path,sizeof(int)*plen); }
        dfs(w);
        for(k=0;k<6;k++) deg[nbr[w][k]]--;
        inpath[w]=0; plen--;
    }
}
static void push(int w){ path[plen++]=w; inpath[w]=1; for(int k=0;k<6;k++) deg[nbr[w][k]]++; }
static void clearstate(void){ memset(inpath,0,sizeof(inpath)); memset(deg,0,sizeof(deg)); plen=0; }
static void load(const int*src,int n){ clearstate(); for(int i=0;i<n;i++) push(src[i]); }
static void reverse_path(void){ for(int i=0,j=plen-1;i<j;i++,j--){ int t=path[i]; path[i]=path[j]; path[j]=t; } }
static void drop_head(void){
    int w=path[0]; inpath[w]=0;
    for(int k=0;k<6;k++) deg[nbr[w][k]]--;
    memmove(path,path+1,sizeof(int)*(plen-1)); plen--;
}
static void savebest(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<bestlen;i++){ int v=best[i]; fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ); }
    fclose(f);
}
int main(int argc,char**argv){
    int i,x,y,z;
    double tlim = argc>1 ? atof(argv[1]) : 60.0;
    long long B = argc>2 ? atoll(argv[2]) : 2000;
    rs = argc>3 ? (unsigned long long)atoll(argv[3]) : 88172645463325252ULL;
    heur = argc>4 ? atoi(argv[4]) : 0;
    const char*outfn = argc>5 ? argv[5] : "/work/best.txt";
    for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
        int v=vid(x,y,z), c=0;
        nbr[v][c++]=vid((x+1)%NX,y,z); nbr[v][c++]=vid((x+NX-1)%NX,y,z);
        nbr[v][c++]=vid(x,(y+1)%NY,z); nbr[v][c++]=vid(x,(y+NY-1)%NY,z);
        nbr[v][c++]=vid(x,y,(z+1)%NZ); nbr[v][c++]=vid(x,y,(z+NZ-1)%NZ);
    }
    double t0=now(); deadline=t0+tlim; bestlen=0;
    clearstate(); push(rnd()%NV);
    budget=50000; nodes=0; lblen=plen; memcpy(lb,path,sizeof(int)*plen); dfs(path[plen-1]);
    load(best,bestlen);
    long long iters=0; double lastsave=now();
    while(now()<deadline){
        iters++;
        int mode=rnd()%1000;
        if(mode<10){
            clearstate(); push(rnd()%NV);
            lblen=plen; memcpy(lb,path,sizeof(int)*plen); nodes=0; budget=B; dfs(path[plen-1]);
            load(lb,lblen);
        } else if(mode<60){
            int d=1+rnd()%(1+bestlen/3); int L=bestlen-d; if(L<1)L=1;
            if(rnd()&1) load(best,L); else load(best+bestlen-L,L);
            lblen=plen; memcpy(lb,path,sizeof(int)*plen); nodes=0; budget=B; dfs(path[plen-1]);
            load(lb,lblen);
        } else {
            if(rnd()&1) reverse_path();
            int ndrop=1+(rnd()%100<20?rnd()%4:0);
            for(i=0;i<ndrop && plen>1;i++) drop_head();
            lblen=plen; memcpy(lb,path,sizeof(int)*plen); nodes=0; budget=B; dfs(path[plen-1]);
            load(lb,lblen);
        }
        if(now()-lastsave>0.5){ lastsave=now(); savebest(outfn); }
    }
    savebest(outfn);
    printf("heur=%d B=%lld best=%d iters=%lld\n",heur,B,bestlen,iters);
    return 0;
}
