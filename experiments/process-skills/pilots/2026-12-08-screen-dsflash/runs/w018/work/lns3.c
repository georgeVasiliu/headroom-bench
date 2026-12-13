#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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

static void writefile(const char*path){FILE*f=fopen(path,"wb");if(!f)return;for(int i=0;i<N;i++)fprintf(f,"%d ",p[i]+1);fclose(f);}

static int K; static long nodecap;
static int remFlag[N], colOrder[N], vals[N];
static int curAssign[N], bestAssign[N];
static int bestDelta, runDelta;
static int usedVal[N], orderIdx[N];

static inline void pairOne(int i,int j,int add){
    int a=i<j?i:j, b=i<j?j:i;
    int dx=b-a, dy=p[b]-p[a];
    unsigned char*c=&cnt[dx*66+dy+33];
    if(add){ (*c)++; if(*c>=2) runDelta++; }
    else (*c)--;
}

static long nodes=0;
static void dfs(int d){
    if(++nodes>nodecap) return;
    if(d==K){
        if(runDelta<bestDelta){ bestDelta=runDelta; memcpy(bestAssign,curAssign,sizeof(int)*K); }
        return;
    }
    int col=colOrder[d];
    for(int t=0;t<K;t++){
        if(usedVal[t]) continue;
        int v=vals[t];
        usedVal[t]=1; p[col]=v; curAssign[d]=v; orderIdx[col]=d;
        int before=runDelta;
        for(int x=0;x<N;x++){
            if(x==col) continue;
            if(remFlag[x] && orderIdx[x]<0) continue;
            pairOne(col,x,1);
        }
        if(runDelta<=bestDelta) dfs(d+1);
        for(int x=0;x<N;x++){
            if(x==col) continue;
            if(remFlag[x] && orderIdx[x]<0) continue;
            pairOne(col,x,0);
        }
        runDelta=before; orderIdx[col]=-1; usedVal[t]=0;
    }
    p[col]=-1;
}

int main(int argc,char**argv){
    unsigned seed=argc>1?(unsigned)atoi(argv[1]):1;
    long iters=argc>2?atol(argv[2]):1000000L;
    K=argc>3?atoi(argv[3]):8;
    const char*initfile=argc>4?argv[4]:"";
    int stag=argc>5?atoi(argv[5]):2000; const char*OUT=argc>6?argv[6]:"/work/out.txt"; nodecap=argc>7?atol(argv[7]):200000000L;
    srand(seed);
    if(initfile[0]){
        FILE*f=fopen(initfile,"r");
        if(!f){fprintf(stderr,"cannot open\n");return 1;}
        for(int i=0;i<N;i++) { if(fscanf(f,"%d",&p[i])!=1){fprintf(stderr,"bad init\n");return 1;} p[i]--; }
        fclose(f);
    } else {
        for(int i=0;i<N;i++) p[i]=i;
        for(int i=N-1;i>0;i--){int j=rand()%(i+1);int t=p[i];p[i]=p[j];p[j]=t;}
    }
    rebuild();
    int best=cost; int bestp[N]; memcpy(bestp,p,sizeof p);
    writefile(OUT);
    printf("init cost %d\n",cost);
    long sinceimp=0;
    for(long it=0; it<iters && best>0; it++){
        memset(remFlag,0,sizeof remFlag);
        for(int i=0;i<N;i++) orderIdx[i]=-1;
        if((double)rand()/RAND_MAX < 0.75){
            int cand[2*N*N],nc=0;
            for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){
                int dx=j-i,dy=p[j]-p[i];
                if(cnt[dx*66+dy+33]>1){ cand[nc++]=i; cand[nc++]=j; }
            }
            int used2[N]; memset(used2,0,sizeof used2); int kk=0;
            while(kk<K){
                int c;
                if(nc>0 && (double)rand()/RAND_MAX<0.9) c=cand[rand()%nc];
                else c=rand()%N;
                if(!used2[c]){ used2[c]=1; remFlag[c]=1; colOrder[kk++]=c; }
            }
        } else {
            int kk=0,used2[N]; memset(used2,0,sizeof used2);
            while(kk<K){ int c=rand()%N; if(!used2[c]){used2[c]=1;remFlag[c]=1;colOrder[kk++]=c;} }
        }
        for(int i=K-1;i>0;i--){int j=rand()%(i+1);int t=colOrder[i];colOrder[i]=colOrder[j];colOrder[j]=t;}
        for(int i=0;i<N;i++)for(int j=i+1;j<N;j++) if(remFlag[i]||remFlag[j]) remp(j-i,p[j]-p[i]);
        for(int k=0;k<K;k++) vals[k]=p[colOrder[k]];
        for(int i=0;i<K;i++) for(int j=i+1;j<K;j++) if(vals[i]>vals[j]){int t=vals[i];vals[i]=vals[j];vals[j]=t;}
        bestDelta=1<<30; runDelta=0; nodes=0; memset(usedVal,0,sizeof usedVal);
        dfs(0);
        for(int k=0;k<K;k++) p[colOrder[k]]=bestAssign[k];
        rebuild();
        if(cost<best){
            best=cost; memcpy(bestp,p,sizeof p);
            writefile(OUT);
            printf("iter %ld cost %d\n",it,best); fflush(stdout);
            sinceimp=0;
            if(best==0) break;
        } else sinceimp++;
        if(sinceimp>stag){
            /* perturb from best */
            memcpy(p,bestp,sizeof p);
            int m=3+rand()%4;
            for(int t=0;t<m;t++){int a=rand()%N,b=rand()%N;int x=p[a];p[a]=p[b];p[b]=x;}
            rebuild(); sinceimp=0;
        }
    }
    printf("FINAL best %d\n",best);
    return 0;
}
