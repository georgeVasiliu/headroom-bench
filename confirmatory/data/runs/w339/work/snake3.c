#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int X,Y,Z,N;
static int (*adj)[6];
static int *inpath,*blk,*path,*bestpath,*curpath;
static int plen, cnt0, bestlen;
static long nodes, nodebudget;
static double tlimit;
static struct timespec t0;
static unsigned long long rngstate = 88172645463325252ULL;
static const char *outfile="/work/best.txt";

static inline unsigned long long rnd64(void){
    rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17;
    return rngstate;
}
static inline int rnd(int n){ return (int)(rnd64() % (unsigned long long)n); }
static double now(void){
    struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
    return (t.tv_sec-t0.tv_sec)+1e-9*(t.tv_nsec-t0.tv_nsec);
}
static int V(int x,int y,int z){ return (x*Y+y)*Z+z; }

static void save(void){
    FILE *f=fopen(outfile,"w");
    if(!f) return;
    for(int i=0;i<bestlen;i++){ int v=bestpath[i]; fprintf(f,"%d %d %d\n", v/(Y*Z), (v/Z)%Y, v%Z); }
    fclose(f);
}
static inline void addv(int v){
    inpath[v]=1;
    for(int i=0;i<6;i++){ int w=adj[v][i]; if(!inpath[w]){ if(blk[w]==0) cnt0--; blk[w]++; } }
    path[plen++]=v;
}
static inline void remv(int v){
    plen--;
    for(int i=0;i<6;i++){ int w=adj[v][i]; if(!inpath[w]){ blk[w]--; if(blk[w]==0) cnt0++; } }
    inpath[v]=0;
}
static int cando=1;

static void record(void){
    if(plen>bestlen){ bestlen=plen; memcpy(bestpath,path,sizeof(int)*plen); save(); }
}
static void revpath(void){ for(int i=0,j=plen-1;i<j;i++,j--){ int t=path[i];path[i]=path[j];path[j]=t; } }
static void tryextend_tail(void){
    int added=0;
    for(;;){
        int head=path[plen-1], cand[6], nc=0;
        for(int i=0;i<6;i++){ int v=adj[head][i]; if(!inpath[v] && blk[v]==1) cand[nc++]=v; }
        if(!nc) break;
        addv(cand[rnd(nc)]); added++;
    }
    if(plen>bestlen) record();
    while(added--) remv(path[plen-1]);
}
static void frotextend(void){ revpath(); tryextend_tail(); revpath(); }

static void dfs(int head){
    if(!cando) return;
    if(++nodes>nodebudget){ cando=0; return; }
    if((nodes&2047)==0 && now()>tlimit){ cando=0; return; }
    if(plen+cnt0<=bestlen) return;
    int cand[6], sc[6], nc=0;
    for(int i=0;i<6;i++){ int v=adj[head][i]; if(!inpath[v] && blk[v]==1) cand[nc++]=v; }
    if(nc==0){
        if(plen>bestlen){ record(); frotextend(); }
        return;
    }
    for(int k=0;k<nc;k++){ int v=cand[k], c=0;
        for(int i=0;i<6;i++){ int w=adj[v][i]; if(!inpath[w] && blk[w]==0) c++; }
        sc[k]=c; }
    for(int k=1;k<nc;k++){ int v=cand[k],s=sc[k],j=k-1;
        while(j>=0&&sc[j]>s){cand[j+1]=cand[j];sc[j+1]=sc[j];j--;} cand[j+1]=v;sc[j+1]=s; }
    for(int k=0;k<nc;k++){ int mm=k; while(mm+1<nc&&sc[mm+1]==sc[k]) mm++;
        for(int a=mm;a>k;a--){ int b=k+rnd(a-k+1); int t=cand[a];cand[a]=cand[b];cand[b]=t; } }
    for(int k=0;k<nc;k++){ int v=cand[k]; addv(v); dfs(v); remv(v); if(!cando) return; }
}

static void loadstate(int m,int *p){
    memset(inpath,0,sizeof(int)*N); memset(blk,0,sizeof(int)*N);
    cnt0=N; plen=0;
    for(int i=0;i<m;i++) addv(p[i]);
}

int main(int argc,char**argv){
    X=atoi(argv[1]); Y=atoi(argv[2]); Z=atoi(argv[3]);
    double tl=argc>4?atof(argv[4]):10.0;
    long b1=argc>5?atol(argv[5]):20000;   // phase1 restart budget
    int kmax=argc>6?atoi(argv[6]):40;     // max suffix cut
    long b2=argc>7?atol(argv[7]):3000;    // ILS regrow budget
    if(argc>8) rngstate=strtoull(argv[8],0,10)*2654435761ULL+12345;
    if(argc>9) outfile=argv[9];
    N=X*Y*Z;
    adj=malloc(sizeof(int)*6*N);
    inpath=calloc(N,sizeof(int)); blk=calloc(N,sizeof(int));
    path=malloc(sizeof(int)*(N+2)); bestpath=malloc(sizeof(int)*(N+2)); curpath=malloc(sizeof(int)*(N+2));
    clock_gettime(CLOCK_MONOTONIC,&t0); tlimit=tl;
    for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){
        int v=V(x,y,z), k=0; int c[3]={x,y,z}; int dim[3]={X,Y,Z};
        for(int d=0;d<3;d++){
            int w[3]={x,y,z};
            w[d]=(c[d]+1)%dim[d]; adj[v][k++]=V(w[0],w[1],w[2]);
            w[d]=(c[d]-1+dim[d])%dim[d]; adj[v][k++]=V(w[0],w[1],w[2]);
        }
    }
    bestlen=0;
    double tphase1 = tl*0.25;
    nodebudget=b1;
    while(now()<tphase1){
        int s=rnd(N);
        memset(inpath,0,sizeof(int)*N); memset(blk,0,sizeof(int)*N);
        cnt0=N; plen=0; nodes=0; cando=1;
        addv(s); dfs(s);
        if(bestlen>=N) break;
    }
    if(bestlen==0){ fprintf(stderr,"no sol\n"); return 1; }
    int curm=bestlen; memcpy(curpath,bestpath,sizeof(int)*curm);
    long iters=0;
    while(now()<tlimit){
        iters++;
        int k=1+rnd(kmax);
        if(k>curm-2) k=curm-2;
        if(k<1) k=1;
        int keep=curm-k;
        loadstate(keep,curpath);
        bestlen=curm-1;             // only accept strict improvements
        memcpy(bestpath,path,sizeof(int)*plen);
        nodes=0; cando=1; nodebudget=b2;
        dfs(path[plen-1]);
        if(bestlen>curm){
            curm=bestlen; memcpy(curpath,bestpath,sizeof(int)*curm);
        } else if(bestlen==curm && (rnd(2)==0)){
            memcpy(curpath,bestpath,sizeof(int)*curm);
        } else {
            // occasional acceptance of equal/worse: keep cur
            if(rnd(20)==0 && bestlen>=keep){ curm=bestlen; memcpy(curpath,bestpath,sizeof(int)*curm); }
        }
        bestlen=curm; memcpy(bestpath,curpath,sizeof(int)*curm);
        if(curm>=N) break;
    }
    save();
    fprintf(stderr,"dims %dx%dx%d best=%d (%.3f) iters=%ld\n",X,Y,Z,bestlen,(double)bestlen/N,iters);
    printf("%d\n",bestlen);
    return 0;
}
