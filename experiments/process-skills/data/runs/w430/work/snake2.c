#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int nbr[N][6];
static int cnt[N];
static char occ[N];
static int path[N];
static int best[N], bestlen = 0;
static long long nodes = 0, nodeLimit = 0;
static int aborted = 0;
static double noiseP = 0.0;

static unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long xrnd(void){
    rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17;
    return rngstate;
}
static inline double urand(void){ return (double)(xrnd()>>11) * (1.0/9007199254740992.0); }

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

static void dfs(int len){
    if(len > bestlen) saveBest(len);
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
        /* try extending from the head instead: reverse and continue */
        if(len>2){
            for(int i=0;i<len/2;i++){ int t=path[i]; path[i]=path[len-1-i]; path[len-1-i]=t; }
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
            for(int i=0;i<n2;i++){
                int w=c2[i]; path[len]=w; place(w); dfs(len+1); unplace(w);
                if(aborted){ for(int k2=0;k2<len/2;k2++){int t=path[k2];path[k2]=path[len-1-k2];path[len-1-k2]=t;} return; }
            }
            for(int i=0;i<len/2;i++){ int t=path[i]; path[i]=path[len-1-i]; path[len-1-i]=t; }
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
        for(int k=j;k>i;k--){
            int r = i + (int)(xrnd() % (unsigned long long)(k-i+1));
            int t=cand[k]; cand[k]=cand[r]; cand[r]=t;
        }
        i=j+1;
    }
    if(nc>1 && urand()<noiseP){
        int r = (int)(xrnd()%(unsigned long long)nc);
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

int main(int argc, char**argv){
    double tlimit = (argc>1)? atof(argv[1]) : 20.0;
    unsigned long long seed = (argc>2)? strtoull(argv[2],0,10) : 12345;
    rngstate = seed*2654435761ULL + 88172645463325252ULL;
    if(rngstate==0) rngstate=1;
    buildNbr();
    memset(cnt,0,sizeof(cnt));
    memset(occ,0,sizeof(occ));
    clock_t t0 = clock();
    double el;
    /* Phase 1: random restarts */
    long long nrestart=0;
    while(1){
        el = (double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el > tlimit*0.25) break;
        nodes=0; aborted=0; nodeLimit=2000000;
        int s = (int)(xrnd()%N);
        path[0]=s; place(s);
        noiseP = 0.15;
        dfs(1);
        unplace(s);
        nrestart++;
    }
    printf("phase1 done best=%d restarts=%lld t=%.1f\n", bestlen, nrestart, el); fflush(stdout);
    /* Phase 2: ILS from best */
    long long iters=0;
    int R = 40;
    while(1){
        el = (double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el > tlimit) break;
        if(bestlen<2){ int s=(int)(xrnd()%N); path[0]=s; place(s); nodes=0; aborted=0; nodeLimit=2000000; dfs(1); unplace(s); continue; }
        int r = 1 + (int)(xrnd() % (unsigned long long)R);
        if(r > bestlen-1) r = bestlen-1;
        int k = bestlen - r;
        /* place prefix */
        for(int i=0;i<k;i++){ path[i]=best[i]; place(best[i]); }
        nodes=0; aborted=0;
        nodeLimit = 20000 + (long long)(xrnd()%200000);
        noiseP = 0.1 + 0.3*urand();
        dfs(k);
        for(int i=0;i<k;i++) unplace(best[i]);
        iters++;
        if(iters%2000==0){
            /* occasional full restart */
            nodes=0; aborted=0; nodeLimit=2000000;
            int s=(int)(xrnd()%N); path[0]=s; place(s); noiseP=0.15; dfs(1); unplace(s);
        }
    }
    printf("final best %d iters %lld\n", bestlen, iters);
    return 0;
}
