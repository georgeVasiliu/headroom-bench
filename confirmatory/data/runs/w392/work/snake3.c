#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

static int NX,NY,NZ,NDIM,NV,DEG;
static int adj[600][6];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

static uint64_t rngstate = 88172645463325252ULL;
static inline uint64_t rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rndint(int n){ return (int)(rnd()%(uint64_t)n); }

static int cnt[600], used[600];
static int buf[1400]; static int lo,hi;   /* path = buf[lo..hi-1] */
static int best[600], bestLen=0;

static int dfsbest[600], dfsbestLen=0;
static long long budget;

static int candidates(int e,int *out){
    int k=0;
    for(int i=0;i<DEG;i++){ int v=adj[e][i]; if(!used[v] && cnt[v]==1) out[k++]=v; }
    return k;
}
static inline void addback(int v){ used[v]=1; buf[hi++]=v; for(int i=0;i<DEG;i++) cnt[adj[v][i]]++; }
static inline void addfront(int v){ used[v]=1; buf[--lo]=v; for(int i=0;i<DEG;i++) cnt[adj[v][i]]++; }
static inline void remback(){ int v=buf[--hi]; used[v]=0; for(int i=0;i<DEG;i++) cnt[adj[v][i]]--; }
static inline void remfront(){ int v=buf[lo++]; used[v]=0; for(int i=0;i<DEG;i++) cnt[adj[v][i]]--; }

/* order candidates by fewest onward options (warnsdorff), randomized ties */
static int ordercand(int e,int *c,int k){
    int sc[6];
    int nxt[6];
    for(int i=0;i<k;i++){
        int v=c[i]; used[v]=1; for(int j=0;j<DEG;j++) cnt[adj[v][j]]++;
        sc[i]=candidates(v,nxt);
        used[v]=0; for(int j=0;j<DEG;j++) cnt[adj[v][j]]--;
        sc[i]=sc[i]*4 + rndint(4);
    }
    for(int i=1;i<k;i++){ int cs=sc[i],cv=c[i],j=i-1;
        while(j>=0&&sc[j]>cs){sc[j+1]=sc[j];c[j+1]=c[j];j--;}
        sc[j+1]=cs;c[j+1]=cv; }
    return k;
}

static void dfs(void){
    int len=hi-lo;
    if(len>dfsbestLen){ dfsbestLen=len; memcpy(dfsbest,buf+lo,len*sizeof(int)); }
    if(budget<=0) return;
    budget--;
    int ch[6],ct[6];
    int kc=candidates(buf[hi-1],ch);
    int kt=candidates(buf[lo],ct);
    ordercand(buf[hi-1],ch,kc);
    ordercand(buf[lo],ct,kt);
    for(int i=0;i<kc;i++){ addback(ch[i]); dfs(); remback(); if(budget<=0) return; }
    for(int i=0;i<kt;i++){ addfront(ct[i]); dfs(); remfront(); if(budget<=0) return; }
}

static void rebuild(void){
    memset(cnt,0,sizeof(cnt)); memset(used,0,sizeof(used));
    for(int i=lo;i<hi;i++) used[buf[i]]=1;
    for(int i=lo;i<hi;i++){ int v=buf[i]; for(int j=0;j<DEG;j++) cnt[adj[v][j]]++; }
}

int main(int argc,char**argv){
    NX=atoi(argv[1]); NY=atoi(argv[2]); NZ=atoi(argv[3]); NDIM=atoi(argv[4]);
    double tlimit=atof(argv[5]); long long b0=atoll(argv[6]);
    if(argc>7) rngstate ^= (uint64_t)atoll(argv[7])*0x9E3779B97F4A7C15ULL;
    rngstate ^= (uint64_t)time(NULL);
    NV=NX*NY*NZ;
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=vid(x,y,z),k=0;
        if(NX>1){ adj[v][k++]=vid((x+1)%NX,y,z); adj[v][k++]=vid((x+NX-1)%NX,y,z);}
        if(NY>1){ adj[v][k++]=vid(x,(y+1)%NY,z); adj[v][k++]=vid(x,(y+NY-1)%NY,z);}
        if(NDIM>2){ adj[v][k++]=vid(x,y,(z+1)%NZ); adj[v][k++]=vid(x,y,(z+NZ-1)%NZ);}
        DEG=k;
    }
    clock_t t0=clock();
    /* seed: random greedy */
    lo=700;hi=700;
    rebuild();
    addback(rndint(NV));
    { long long save=budget; budget=200; dfs(); budget=save; }
    if(dfsbestLen>bestLen){bestLen=dfsbestLen;memcpy(best,dfsbest,dfsbestLen*sizeof(int));}
    long long it=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
        it++;
        /* choose kept segment from best (or current) */
        int src[600]; int srclen;
        /* use current dfsbest most of the time, else global best */
        if(rndint(10)<8){ srclen=dfsbestLen; memcpy(src,dfsbest,srclen*sizeof(int)); }
        else { srclen=bestLen; memcpy(src,best,srclen*sizeof(int)); }
        if(srclen<2) srclen=2;
        int r=rndint(100),i,j;
        if(r<70){ i=0; j=srclen-1-rndint(srclen/2+1); }
        else if(r<90){ i=rndint(srclen/2+1); j=srclen-1; }
        else { i=rndint(srclen/2); j=srclen-1-rndint(srclen/2); if(j<i){i=0;j=srclen-1;} }
        int k=j-i+1;
        lo=700; hi=700+k;
        memcpy(buf+lo,src+i,k*sizeof(int));
        rebuild();
        dfsbestLen=0; budget=b0;
        dfs();
        if(dfsbestLen>bestLen){bestLen=dfsbestLen;memcpy(best,dfsbest,dfsbestLen*sizeof(int));
            fprintf(stderr,"it %lld new best %d\n",it,bestLen);}
    }
    fprintf(stderr,"iters %lld best %d\n",it,bestLen);
    printf("%d\n",bestLen);
    for(int i=0;i<bestLen;i++){
        int v=best[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
        printf("%d %d %d\n",x,y,z);
    }
    return 0;
}
