#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define D0 7
#define D1 8
#define D2 9
#define N (D0*D1*D2)

static int nx[N][6];
static int cnt[N];        /* number of neighbours inside current set */
static int pos[N];        /* index in arr, -1 if not in path */
static int arr[2*N+8];
static int lo, hi, len;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()% (unsigned long long)n); }

static int bestlen = 0;
static int bestarr[N];

static inline int id(int x,int y,int z){ return (x*D1+y)*D2+z; }

static void setup(void){
    int x,y,z;
    for(x=0;x<D0;x++)for(y=0;y<D1;y++)for(z=0;z<D2;z++){
        int v=id(x,y,z), k=0;
        nx[v][k++]=id((x+1)%D0,y,z);
        nx[v][k++]=id((x+D0-1)%D0,y,z);
        nx[v][k++]=id(x,(y+1)%D1,z);
        nx[v][k++]=id(x,(y+D1-1)%D1,z);
        nx[v][k++]=id(x,y,(z+1)%D2);
        nx[v][k++]=id(x,y,(z+D2-1)%D2);
    }
    memset(pos,-1,sizeof pos);
    memset(cnt,0,sizeof cnt);
}

static inline void push_front(int v){
    lo--; arr[lo]=v; pos[v]=lo; len++;
    for(int i=0;i<6;i++) cnt[nx[v][i]]++;
}
static inline void push_back(int v){
    arr[hi]=v; pos[v]=hi; hi++; len++;
    for(int i=0;i<6;i++) cnt[nx[v][i]]++;
}
static inline void pop_front(void){
    int v=arr[lo]; pos[v]=-1; lo++; len--;
    for(int i=0;i<6;i++) cnt[nx[v][i]]--;
}
static inline void pop_back(void){
    int v=arr[hi-1]; pos[v]=-1; hi--; len--;
    for(int i=0;i<6;i++) cnt[nx[v][i]]--;
}

static inline int freecount(int v){
    int f=0;
    for(int i=0;i<6;i++){ int w=nx[v][i]; if(cnt[w]==0) f++; }
    return f;
}

static void reset_path(void){
    while(len>0) pop_back();
    lo=hi=N+4;
}

static void record_best(void){
    if(len>bestlen){
        bestlen=len;
        for(int i=0;i<len;i++) bestarr[i]=arr[lo+i];
    }
}

/* ---------- randomized greedy grow (Warnsdorff) ---------- */
static void grow(void){
    for(;;){
        int cands[16]; int nc=0; int minf=1000;
        int ends[2]; int ne=0;
        ends[ne++]=arr[lo]; ends[ne++]=arr[hi-1];
        for(int e=0;e<ne;e++){
            int v=ends[e];
            for(int i=0;i<6;i++){
                int w=nx[v][i];
                if(pos[w]<0 && cnt[w]==1){
                    int f=freecount(w);
                    if(f<minf){ minf=f; nc=0; cands[nc++]=w; }
                    else if(f==minf) cands[nc++]=w;
                }
            }
        }
        if(nc==0) return;
        int w=cands[rndi(nc)];
        {
            int front=0, back=0;
            for(int i=0;i<6;i++){ if(nx[arr[lo]][i]==w) front=1; if(nx[arr[hi-1]][i]==w) back=1; }
            if(front && back){ if(rnd()&1) push_front(w); else push_back(w); }
            else if(front) push_front(w);
            else if(back) push_back(w);
            else return;
        }
    }
}

/* ---------- bounded DFS regrow ---------- */
static long long nodes_left;
static int localbest; static int localarr[N];

static void dfs(void){
    if(len>localbest){
        localbest=len;
        for(int i=0;i<len;i++) localarr[i]=arr[lo+i];
    }
    if(nodes_left<=0) return;
    nodes_left--;
    int cand[16]; int key[16]; int nc=0;
    int ends[2]; ends[0]=arr[lo]; ends[1]=arr[hi-1];
    for(int e=0;e<2;e++){
        int v=ends[e];
        for(int i=0;i<6;i++){
            int w=nx[v][i];
            if(pos[w]<0 && cnt[w]==1){
                int f=freecount(w);
                cand[nc]=w; key[nc]=f*4 + rndi(3); nc++;
            }
        }
    }
    if(nc==0) return;
    /* insertion sort by key */
    for(int i=1;i<nc;i++){
        int k=key[i], c=cand[i], j=i-1;
        while(j>=0 && key[j]>k){ key[j+1]=key[j]; cand[j+1]=cand[j]; j--; }
        key[j+1]=k; cand[j+1]=c;
    }
    for(int t=0;t<nc;t++){
        int w=cand[t];
        int front=0, back=0;
        for(int i=0;i<6;i++){ if(nx[arr[lo]][i]==w) front=1; if(nx[arr[hi-1]][i]==w) back=1; }
        if(front){
            push_front(w);
            dfs();
            pop_front();
        } else if(back){
            push_back(w);
            dfs();
            pop_back();
        }
    }
}

static void load_best(void){
    reset_path();
    for(int i=0;i<bestlen;i++) push_back(bestarr[i]);
}
static void load_local(void){
    reset_path();
    for(int i=0;i<localbest;i++) push_back(localarr[i]);
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 30.0;
    long long seed = argc>2? atoll(argv[2]) : 12345;
    rs = 88172645463325252ULL ^ (unsigned long long)(seed*2654435761ULL+12345ULL);
    for(int i=0;i<50;i++) rnd();
    setup();
    clock_t t0=clock();
    /* initial: randomized greedy from scratch */
    {
        reset_path();
        int v=rndi(N);
        push_back(v);
        grow();
        record_best();
    }
    long long iter=0, improves=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        iter++;
        /* perturb from best (or current) */
        if(len==0) load_best();
        int K = 3 + rndi(18);
        int endsel = rndi(2);
        int k = 0;
        while(k<K && len>1){ if(endsel) pop_back(); else pop_front(); k++; }
        nodes_left = 300 + rndi(4000);
        localbest = len;
        for(int i=0;i<len;i++) localarr[i]=arr[lo+i];
        dfs();
        if(localbest>bestlen){
            improves++;
            bestlen=localbest;
            for(int i=0;i<localbest;i++) bestarr[i]=localarr[i];
            load_best();
            if(bestlen%5==0 || 1){
                fprintf(stderr,"iter %lld best %d  (t=%.1f)\n",iter,bestlen,(double)(clock()-t0)/CLOCKS_PER_SEC);
            }
        }
        if(localbest>=len){
            load_local();
        } else {
            load_best();  /* revert to best */
        }
        if((iter&1023)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC < tlimit*0.5){
            /* occasional full restart */
            if(rndi(8)==0){
                reset_path();
                push_back(rndi(N));
                grow();
                if(len>bestlen){ bestlen=len; for(int i=0;i<len;i++) bestarr[i]=arr[lo+i]; }
            }
        }
    }
    fprintf(stderr,"DONE iters=%lld best=%d\n",iter,bestlen);
    FILE*f=fopen("/work/best.txt","w");
    for(int i=0;i<bestlen;i++){
        int v=bestarr[i];
        int x=v/(D1*D2), y=(v/D2)%D1, z=v%D2;
        fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
    printf("BEST %d\n",bestlen);
    return 0;
}
