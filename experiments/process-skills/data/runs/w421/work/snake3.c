#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXN 4096
static int D[3];
static int N;
static int nbr[MAXN][6];
static int deg[MAXN];

static uint64_t rs = 0x123456789abcdefULL;
static inline uint64_t rnd64(void){
    rs += 0x9E3779B97F4A7C15ULL;
    uint64_t z = rs;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static inline int rnd(int n){ return (int)(rnd64() % (uint64_t)n); }

static int idof(int x,int y,int z){ return (x*D[1] + y)*D[2] + z; }
static void coords(int v,int*c){ c[2]=v%D[2]; int t=v/D[2]; c[1]=t%D[1]; c[0]=t/D[1]; }

static int buf[MAXN+400];
static int h,t;
static int inpath[MAXN];
static int cnt[MAXN];

static int bestpath[MAXN];
static int bestlen=0;
static const char *outfile="best3.txt";

/* dfs-local best */
static int locpath[MAXN];
static int loclen=0;
static long nodesleft=0;

static void savebest(void){
    FILE *f=fopen(outfile,"w"); if(!f) return;
    for(int i=0;i<bestlen;i++){int c[3];coords(bestpath[i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}
    fclose(f);
}
static inline void pushback(int v){ buf[++t]=v; inpath[v]=1; for(int k=0;k<deg[v];k++) cnt[nbr[v][k]]++; }
static inline void pushfront(int v){ buf[--h]=v; inpath[v]=1; for(int k=0;k<deg[v];k++) cnt[nbr[v][k]]++; }
static inline void popback(void){ int v=buf[t--]; inpath[v]=0; for(int k=0;k<deg[v];k++) cnt[nbr[v][k]]--; }
static inline void popfront(void){ int v=buf[h++]; inpath[v]=0; for(int k=0;k<deg[v];k++) cnt[nbr[v][k]]--; }
static void clearstate(void){ h=200; t=199; memset(inpath,0,sizeof(int)*N); memset(cnt,0,sizeof(int)*N); }

static inline int costof(int w,int e){
    int c=0;
    for(int k=0;k<deg[w];k++){ int u=nbr[w][k]; if(u!=e && cnt[u]>0) c++; }
    return c;
}

static void dfs(void){
    int len=t-h+1;
    if(len>loclen){ loclen=len; for(int i=0;i<len;i++) locpath[i]=buf[h+i]; }
    if(nodesleft<=0) return;
    nodesleft--;
    /* gather candidates both ends */
    int cand[16],cst[16],side[16],m=0;
    int e0=buf[h], e1=buf[t];
    for(int k=0;k<deg[e0];k++){ int w=nbr[e0][k]; if(!inpath[w]&&cnt[w]==1){ cand[m]=w;cst[m]=costof(w,e0);side[m]=0;m++; } }
    if(e1!=e0) for(int k=0;k<deg[e1];k++){ int w=nbr[e1][k]; if(!inpath[w]&&cnt[w]==1){ cand[m]=w;cst[m]=costof(w,e1);side[m]=1;m++; } }
    /* sort by cost (insertion) with random tie-break */
    for(int i=1;i<m;i++){
        int c=cand[i],s=cst[i],sd=side[i],j=i-1;
        while(j>=0 && cst[j]>s){ cand[j+1]=cand[j];cst[j+1]=cst[j];side[j+1]=side[j];j--; }
        cand[j+1]=c;cst[j+1]=s;side[j+1]=sd;
    }
    for(int i=0;i<m;i++){
        if(nodesleft<=0) return;
        if(side[i]==0) pushfront(cand[i]); else pushback(cand[i]);
        dfs();
        if(side[i]==0) popfront(); else popback();
    }
}

static void savecur(void){
    int len=t-h+1;
    if(len>bestlen){ bestlen=len; for(int i=0;i<len;i++) bestpath[i]=buf[h+i]; savebest(); fprintf(stderr,"best %d\n",bestlen); }
}
static int cur[MAXN]; static int curlen=0;

int main(int argc,char**argv){
    double tlim=(argc>1)?atof(argv[1]):10.0;
    int a=(argc>2)?atoi(argv[2]):7, b=(argc>3)?atoi(argv[3]):8, c=(argc>4)?atoi(argv[4]):9;
    if(argc>5) rs=(uint64_t)strtoull(argv[5],0,10)*0x9E3779B97F4A7C15ULL+12345;
    long budget=(argc>6)?atol(argv[6]):300;
    int pacc=(argc>7)?atoi(argv[7]):0; /* percent accept -1 */
    D[0]=a;D[1]=b;D[2]=c;N=a*b*c;
    for(int x=0;x<a;x++)for(int y=0;y<b;y++)for(int z=0;z<c;z++){
        int v=idof(x,y,z),m=0;
        if(a>2){ nbr[v][m++]=idof((x+1)%a,y,z); nbr[v][m++]=idof((x+a-1)%a,y,z); }
        else if(a==2){ nbr[v][m++]=idof((x+1)%a,y,z); }
        if(b>2){ nbr[v][m++]=idof(x,(y+1)%b,z); nbr[v][m++]=idof(x,(y+b-1)%b,z); }
        else if(b==2){ nbr[v][m++]=idof(x,(y+1)%b,z); }
        if(c>2){ nbr[v][m++]=idof(x,y,(z+1)%c); nbr[v][m++]=idof(x,y,(z+c-1)%c); }
        else if(c==2){ nbr[v][m++]=idof(x,y,(z+1)%c); }
        deg[v]=m;
    }
    clock_t start=clock();
    long iters=0;
    clearstate(); pushback(rnd(N)); loclen=0; nodesleft=budget; dfs();
    clearstate(); for(int i=0;i<loclen;i++) pushback(locpath[i]);
    savecur(); curlen=t-h+1; memcpy(cur,buf+h,sizeof(int)*curlen);
    long sinceimp=0;
    while(1){
        if(((double)(clock()-start))/CLOCKS_PER_SEC>tlim) break;
        iters++;
        clearstate();
        for(int i=0;i<curlen;i++) pushback(cur[i]);
        int r=rnd(100), cut;
        if(r<50) cut=1+rnd(3);
        else if(r<85) cut=1+rnd(curlen/3+1);
        else cut=1+rnd(curlen/2+1);
        if(cut>=curlen) cut=curlen-1;
        if(rnd(2)){ for(int i=h,j=t;i<j;i++,j--){int tmp=buf[i];buf[i]=buf[j];buf[j]=tmp;} }
        for(int i=0;i<cut&&t>h;i++) popback();
        loclen=t-h+1;
        for(int i=0;i<loclen;i++) locpath[i]=buf[h+i];
        nodesleft=budget;
        dfs();
        int len=loclen;
        int acc = (len>=curlen) || (len==curlen-1 && rnd(100)<pacc);
        if(acc){
            clearstate(); for(int i=0;i<len;i++) pushback(locpath[i]);
            curlen=len; memcpy(cur,locpath,sizeof(int)*len); savecur();
        }
        sinceimp++;
        if(sinceimp>200000){ clearstate(); for(int i=0;i<bestlen;i++) pushback(bestpath[i]); curlen=bestlen; memcpy(cur,bestpath,sizeof(int)*bestlen); sinceimp=0; }
    }
    fprintf(stderr,"N=%d iters %ld best %d\n",N,iters,bestlen);
    printf("%d\n",bestlen);
    return 0;
}
