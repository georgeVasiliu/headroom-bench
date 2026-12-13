#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define X 7
#define Y 8
#define Z 9
#define N (X*Y*Z)

static int nbr[N][6];
static int occ[N];
static int cnt[N];
static int path[N];
static int plen;
static int best[N]; static int bestlen=0;
static long long nodes=0, nodebudget=0;
static unsigned long long rngstate=88172645463325252ULL;
static int stopflag=0;

static inline unsigned long long xr(){ unsigned long long x=rngstate; x^=x<<13; x^=x>>7; x^=x<<17; rngstate=x; return x; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }

static inline int vid(int x,int y,int z){return (x*Y+y)*Z+z;}

void save_best(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<bestlen;i++){
        int v=best[i];
        fprintf(f,"%d %d %d\n", v/(Y*Z), (v/Z)%Y, v%Z);
    }
    fclose(f);
}

static int savewhen=0;
static char outfile[256];

void dfs(void){
    nodes++;
    if(plen>bestlen){ bestlen=plen; memcpy(best,path,sizeof(int)*plen); if(savewhen) save_best(outfile); }
    if(nodes>nodebudget) return;
    int e=path[plen-1];
    int cand[6], nc=0;
    for(int i=0;i<6;i++){int u=nbr[e][i]; if(occ[u]<0 && cnt[u]==1) cand[nc++]=u;}
    for(int i=nc-1;i>0;i--){int j=rnd(i+1); int t=cand[i];cand[i]=cand[j];cand[j]=t;}
    for(int i=0;i<nc;i++){
        int u=cand[i];
        occ[u]=plen; path[plen++]=u;
        for(int k=0;k<6;k++) cnt[nbr[u][k]]++;
        dfs();
        plen--; occ[u]=-1;
        for(int k=0;k<6;k++) cnt[nbr[u][k]]--;
        if(nodes>nodebudget) return;
    }
}

void set_path_from(int *arr,int len){
    plen=len;
    memset(occ,-1,sizeof(occ));
    memset(cnt,0,sizeof(cnt));
    for(int i=0;i<len;i++){
        path[i]=arr[i]; occ[arr[i]]=i;
        for(int k=0;k<6;k++) cnt[nbr[arr[i]][k]]++;
    }
}

int main(int argc,char**argv){
    double T = argc>1? atof(argv[1]) : 10.0;
    rngstate = argc>2? strtoull(argv[2],0,10) : 12345;
    int B = argc>3? atoi(argv[3]) : 20000;   /* base node budget */
    strcpy(outfile, argc>4? argv[4] : "best.txt");
    savewhen=1;
    /* build graph */
    for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){
        int v=vid(x,y,z), k=0;
        nbr[v][k++]=vid((x+1)%X,y,z);
        nbr[v][k++]=vid((x+X-1)%X,y,z);
        nbr[v][k++]=vid(x,(y+1)%Y,z);
        nbr[v][k++]=vid(x,(y+Y-1)%Y,z);
        nbr[v][k++]=vid(x,y,(z+1)%Z);
        nbr[v][k++]=vid(x,y,(z+Z-1)%Z);
    }
    memset(occ,-1,sizeof(occ));
    clock_t t0=clock();
    long long iters=0;
    int tmp[N];
    while(1){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>T) break;
        iters++;
        nodes=0;
        int r=rnd(100);
        if(bestlen<5 || r<8){
            /* fresh random start */
            int s=rnd(N);
            tmp[0]=s; set_path_from(tmp,1);
            /* random first step */
            nodebudget=B;
            dfs();
        } else {
            /* ILS: truncate best path (maybe reversed) */
            int rev = rnd(2);
            int k;
            if(r<35) k=0;                    /* full best path, try to extend */
            else k = 1 + rnd(bestlen<40?bestlen-1:40);
            int keep = bestlen-k; if(keep<1) keep=1;
            for(int i=0;i<keep;i++) tmp[i] = rev? best[bestlen-1-i] : best[i];
            set_path_from(tmp,keep);
            nodebudget = (long long)B * (1+rnd(3));
            dfs();
        }
        if((iters&1023)==0){
            fprintf(stderr,"t=%.1f iters=%lld best=%d\n",el,iters,bestlen);
        }
    }
    save_best(outfile);
    fprintf(stderr,"FINAL best=%d iters=%lld\n",bestlen,iters);
    printf("SCORE %d\n",bestlen);
    return 0;
}
