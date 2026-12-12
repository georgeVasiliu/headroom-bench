#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define POOL 12

static int nbr[N][6];
static int cnt[N];
static char occ[N];
static int path[N];
static int best[N], bestlen = 0;
static int poolbuf[POOL][N];
static int poollen[POOL];
static long long nodes = 0, nodeLimit = 0;
static int aborted = 0;
static double noiseP = 0.0;
static int res[N], reslen = 0;

static unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long xrnd(void){
    rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17;
    return rngstate;
}
static inline double urand(void){ return (double)(xrnd()>>11) * (1.0/9007199254740992.0); }
static inline int irand(int n){ return (int)(xrnd()%(unsigned long long)n); }

static int idx(int x,int y,int z){ return (z*NY + y)*NX + x; }

static void buildNbr(void){
    for(int z=0;z<NZ;z++)for(int y=0;y<NY;y++)for(int x=0;x<NX;x++){
        int v = idx(x,y,z), k=0;
        nbr[v][k++] = idx((x+1)%NX,y,z);
        nbr[v][k++] = idx((x+NX-1)%NX,y,z);
        nbr[v][k++] = idx(x,(y+1)%NY,z);
        nbr[v][k++] = idx(x,(y+NY-1)%NY,z);
        nbr[v][k++] = idx(x,y,(z+1)%NZ);
        nbr[v][k++] = idx(x,y,(z+NZ-1)%NZ);
    }
}

static void saveBest(int len){
    if(len > bestlen){
        bestlen = len;
        memcpy(best, path, len*sizeof(int));
        FILE *f = fopen("best.txt","w");
        for(int i=0;i<len;i++){
            int v = best[i];
            fprintf(f,"%d %d %d\n", v%NX, (v/NX)%NY, v/(NX*NY));
        }
        fclose(f);
        printf("best %d  (nodes %lld)\n", bestlen, nodes);
        fflush(stdout);
    }
}

static void place(int v){
    occ[v]=1;
    for(int i=0;i<6;i++) cnt[nbr[v][i]]++;
}
static void unplace(int v){
    occ[v]=0;
    for(int i=0;i<6;i++) cnt[nbr[v][i]]--;
}

static void reverseArr(int *a,int len){ for(int i=0;i<len/2;i++){int t=a[i];a[i]=a[len-1-i];a[len-1-i]=t;} }

static void dfs(int len){
    if(len > bestlen) saveBest(len);
    if(len > reslen){ reslen = len; memcpy(res, path, len*sizeof(int)); }
    if(nodes > nodeLimit){ aborted=1; return; }
    nodes++;
    int u = path[len-1];
    int cand[6], sc[6], nc=0;
    for(int i=0;i<6;i++){
        int w = nbr[u][i];
        if(occ[w]) continue;
        if(cnt[w] != 1) continue;
        int s=0;
        for(int j=0;j<6;j++){
            int t = nbr[w][j];
            if(!occ[t] && cnt[t]==0) s++;
        }
        cand[nc]=w; sc[nc]=s; nc++;
    }
    if(nc==0){
        /* try extending from the head: reverse and continue */
        if(len>=3 && len<N){
            reverseArr(path,len);
            int u2=path[len-1];
            int c2[6], s2[6], n2=0;
            for(int i=0;i<6;i++){
                int w=nbr[u2][i];
                if(occ[w]||cnt[w]!=1) continue;
                int s=0;
                for(int j=0;j<6;j++){int t=nbr[w][j]; if(!occ[t]&&cnt[t]==0) s++;}
                c2[n2]=w; s2[n2]=s; n2++;
            }
            for(int i=1;i<n2;i++){int c=c2[i],s=s2[i],j=i-1;
                while(j>=0&&s2[j]>s){c2[j+1]=c2[j];s2[j+1]=s2[j];j--;}
                c2[j+1]=c; s2[j+1]=s;}
            for(int i=0;i<n2;){
                int j=i;
                while(j+1<n2 && s2[j+1]==s2[i]) j++;
                for(int k2=j;k2>i;k2--){int r=i+irand(k2-i+1);int t=c2[k2];c2[k2]=c2[r];c2[r]=t;}
                i=j+1;
            }
            for(int i=0;i<n2;i++){
                int w=c2[i]; path[len]=w; place(w); dfs(len+1); unplace(w);
                if(aborted){ reverseArr(path,len); return; }
            }
            reverseArr(path,len);
        }
        return;
    }
    for(int i=1;i<nc;i++){
        int c=cand[i], s=sc[i], j=i-1;
        while(j>=0 && sc[j] > s){ cand[j+1]=cand[j]; sc[j+1]=sc[j]; j--; }
        cand[j+1]=c; sc[j+1]=s;
    }
    for(int i=0;i<nc;){
        int j=i;
        while(j+1<nc && sc[j+1]==sc[i]) j++;
        for(int k=j;k>i;k--){ int r = i + irand(k-i+1); int t=cand[k]; cand[k]=cand[r]; cand[r]=t; }
        i=j+1;
    }
    if(nc>1 && urand()<noiseP){
        int r = irand(nc);
        int t=cand[0]; cand[0]=cand[r]; cand[r]=t;
    }
    for(int i=0;i<nc;i++){
        int w=cand[i];
        path[len]=w; place(w);
        dfs(len+1);
        unplace(w);
        if(aborted) return;
    }
}

static void poolInsert(int *p, int len){
    /* find shortest slot */
    int mi=0;
    for(int i=1;i<POOL;i++) if(poollen[i]<poollen[mi]) mi=i;
    if(len>=poollen[mi]){
        memcpy(poolbuf[mi], p, len*sizeof(int));
        poollen[mi]=len;
    }
}

int main(int argc, char**argv){
    double tlimit = (argc>1)? atof(argv[1]) : 20.0;
    unsigned long long seed = (argc>2)? strtoull(argv[2],0,10) : 12345;
    int Rmax = (argc>3)? atoi(argv[3]) : 40;
    long long LO = (argc>4)? atoll(argv[4]) : 3000;
    long long HI = (argc>5)? atoll(argv[5]) : 60000;
    double nz = (argc>6)? atof(argv[6]) : 0.35;
    rngstate = seed*2654435761ULL + 88172645463325252ULL;
    if(rngstate==0) rngstate=1;
    buildNbr();
    memset(cnt,0,sizeof(cnt));
    memset(occ,0,sizeof(occ));
    for(int i=0;i<POOL;i++) poollen[i]=0;
    clock_t t0 = clock();
    long long iters=0;
    while(1){
        double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el > tlimit) break;
        int src = -1;
        if(urand()<0.06){ src=-1; }
        else {
            /* pick random pool member, prefer long */
            for(int t=0;t<4;t++){
                int i=irand(POOL);
                if(src<0 || poollen[i]>poollen[src]) src=i;
            }
            if(poollen[src]<2) src=-1;
        }
        int k;
        if(src<0){
            int s=irand(N);
            path[0]=s; k=1;
        } else {
            int srclen=poollen[src];
            memcpy(path, poolbuf[src], srclen*sizeof(int));
            if(urand()<0.5) reverseArr(path,srclen);
            int r;
            double u=urand();
            if(u<0.15) r = 1 + irand(Rmax>1?Rmax:1)*3;
            else r = 1 + irand(Rmax);
            if(r>srclen-1) r=srclen-1;
            if(r<0) r=0;
            k = srclen - r;
        }
        for(int i=0;i<k;i++) place(path[i]);
        nodes=0; aborted=0; reslen=0;
        nodeLimit = LO + (long long)(xrnd()%(unsigned long long)(HI-LO+1));
        noiseP = 0.05 + nz*urand();
        dfs(k);
        for(int i=0;i<k;i++) unplace(path[i]);
        if(reslen>0) poolInsert(res, reslen);
        iters++;
        if(iters%30000==0){ for(int i=0;i<POOL;i++) if(poollen[i]<3) poollen[i]=0; }
    }
    printf("final best %d iters %lld\n", bestlen, iters);
    return 0;
}
