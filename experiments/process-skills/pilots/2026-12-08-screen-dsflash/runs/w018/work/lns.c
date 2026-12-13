#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 33
static int p[N];
static unsigned char cnt[33*66];
static int cost;

static inline void addp(int dx,int dy){unsigned char*c=&cnt[dx*66+dy+33]; if(*c)cost++; (*c)++;}
static inline void remp(int dx,int dy){unsigned char*c=&cnt[dx*66+dy+33]; (*c)--; if(*c)cost--;}

static void rebuild(void){
    memset(cnt,0,sizeof cnt); cost=0;
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++) addp(j-i,p[j]-p[i]);
}

static int saveBestVal;
static void save(int c){
    char path[128]; sprintf(path,"/work/lnsbest_%d.txt",c);
    FILE*f=fopen(path,"wb"); if(!f) return;
    for(int i=0;i<N;i++) fprintf(f,"%d ",p[i]+1);
    fclose(f);
}

static int K;
static int remFlag[N], colOrder[N], nvals, vals[N];
static int curAssign[N], bestAssign[N];
static int bestDelta, runDelta;
static int usedVal[N];
static unsigned char cntBK[33*66];
static int baseCost;

/* add/rem pair delta tracking for DFS (separate from global cost) */
static inline int addq(int dx,int dy){
    unsigned char*c=&cnt[dx*66+dy+33]; (*c)++; return (*c)>=2;
}
static inline void remq(int dx,int dy){ cnt[dx*66+dy+33]--; }

static inline void pairOne(int i,int j,int add){
    int a=i<j?i:j, b=i<j?j:i;
    int dx=b-a, dy=p[b]-p[a];
    if(add){ if(addq(dx,dy)) runDelta++; }
    else remq(dx,dy);
}

static void dfs(int d){
    if(d==K){
        if(runDelta<bestDelta){
            bestDelta=runDelta;
            memcpy(bestAssign,curAssign,sizeof(int)*K);
        }
        return;
    }
    int col=colOrder[d];
    for(int t=0;t<K;t++){
        if(usedVal[t]) continue;
        int v=vals[t];
        usedVal[t]=1; p[col]=v; curAssign[d]=v;
        int before=runDelta;
        for(int x=0;x<N;x++){
            if(x==col) continue;
            if(remFlag[x]){
                /* only add if already assigned: find its order index */
                int od=-1;
                for(int q=0;q<d;q++) if(colOrder[q]==x){od=q;break;}
                if(od<0) continue;
            }
            pairOne(col,x,1);
        }
        if(runDelta<=bestDelta) dfs(d+1);
        /* undo */
        for(int x=N-1;x>=0;x--){
            if(x==col) continue;
            if(remFlag[x]){
                int od=-1;
                for(int q=0;q<d;q++) if(colOrder[q]==x){od=q;break;}
                if(od<0) continue;
            }
            pairOne(col,x,0);
        }
        runDelta=before;
        usedVal[t]=0;
    }
    p[col]=-1;
}

int main(int argc,char**argv){
    unsigned seed=argc>1?(unsigned)atoi(argv[1]):1;
    long iters=argc>2?atol(argv[2]):1000000L;
    K=argc>3?atoi(argv[3]):7;
    double bias=argc>4?atof(argv[4]):0.5;
    srand(seed);
    for(int i=0;i<N;i++) p[i]=i;
    for(int i=N-1;i>0;i--){int j=rand()%(i+1);int t=p[i];p[i]=p[j];p[j]=t;}
    rebuild();
    int best=cost; save(cost);
    /* collect colliding columns list refreshed each iter */
    for(long it=0; it<iters && best>0; it++){
        /* choose removed columns */
        memset(remFlag,0,sizeof remFlag);
        if((double)rand()/RAND_MAX < bias){
            /* bias: pick from columns involved in duplicate vectors */
            int cand[2*N*N],nc=0;
            for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){
                int dx=j-i,dy=p[j]-p[i];
                if(cnt[dx*66+dy+33]>1){ cand[nc++]=i; cand[nc++]=j; }
            }
            for(int k=0;k<K;k++){
                int c;
                if(nc>0 && (double)rand()/RAND_MAX<0.85) c=cand[rand()%nc];
                else c=rand()%N;
                remFlag[c]=1;
            }
        } else {
            for(int k=0;k<K;k++) remFlag[rand()%N]=1;
        }
        /* count actual removed */
        int kk=0;
        for(int i=0;i<N;i++) if(remFlag[i]) colOrder[kk++]=i;
        if(kk!=K){ /* redo with exact K distinct */
            memset(remFlag,0,sizeof remFlag); kk=0;
            while(kk<K){ int c=rand()%N; if(!remFlag[c]){remFlag[c]=1;colOrder[kk++]=c;} }
        }
        /* shuffle colOrder */
        for(int i=K-1;i>0;i--){int j=rand()%(i+1);int t=colOrder[i];colOrder[i]=colOrder[j];colOrder[j]=t;}
        /* remove pairs involving removed columns */
        for(int i=0;i<N;i++)for(int j=i+1;j<N;j++) if(remFlag[i]||remFlag[j]) remp(j-i,p[j]-p[i]);
        baseCost=cost;
        /* values pool */
        for(int k=0;k<K;k++) vals[k]=p[colOrder[k]];
        for(int i=0;i<K;i++) for(int j=i+1;j<K;j++) if(vals[i]>vals[j]){int t=vals[i];vals[i]=vals[j];vals[j]=t;}
        /* DFS */
        bestDelta=1<<30; runDelta=0;
        memset(usedVal,0,sizeof usedVal);
        dfs(0);
        /* apply */
        for(int k=0;k<K;k++) p[colOrder[k]]=bestAssign[k];
        rebuild();
        if(cost<best){ best=cost; save(best); }
    }
    fprintf(stderr,"seed %u best %d\n",seed,best);
    return 0;
}
