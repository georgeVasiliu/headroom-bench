#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include <stdint.h>

#define MAXN 512
static int N;
static int a[MAXN];
static int C[MAXN];
static long long E;
static long long tabu[MAXN];
static int dc[MAXN];
static int dcb[MAXN];

static uint64_t rs=88172645463325252ULL;
static inline uint64_t xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int m){return (int)(xr()%(uint64_t)m);}

static long long bestE; static int besta[MAXN];
static const char *outfile;
static clock_t t0;
static double tlimit;
static inline double elapsed(void){return (double)(clock()-t0)/CLOCKS_PER_SEC;}

static void computeC(void){
    E=0;
    for(int k=1;k<N;k++){
        int s=0;
        for(int i=1;i+k<=N;i++) s+=a[i]*a[i+k];
        C[k]=s; E+=(long long)s*s;
    }
}
static void savebest(void){
    FILE*f=fopen(outfile,"w");
    for(int i=1;i<=N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
}
static inline void trybest(void){
    if(E<bestE){bestE=E;memcpy(besta,a,sizeof(int)*(N+2));savebest();}
}
static inline int deltaE(int i,int *dc){
    int ai=a[i];
    int lim1=N-i, lim2=i-1;
    int dE=0;
    for(int k=1;k<N;k++){
        int d=0;
        if(k<=lim1) d+=a[i+k];
        if(k<=lim2) d+=a[i-k];
        d = -2*ai*d;
        dc[k]=d;
        dE += 2*C[k]*d + d*d;
    }
    return dE;
}

static long long tabu_run(long long maxIter,int tb,int tr,int*outA){
    computeC();
    memset(tabu,0,sizeof(long long)*(N+2));
    long long lbE=E; memcpy(outA,a,sizeof(int)*(N+2));
    trybest();
    for(long long it=1;it<=maxIter;it++){
        int bi=-1,bd=INT_MAX;
        for(int i=1;i<=N;i++){
            int d=deltaE(i,dc);
            if(tabu[i]>it && E+d>=bestE) continue;
            if(d<bd){bd=d;bi=i;}
        }
        if(bi<0) break;
        deltaE(bi,dcb);
        for(int k=1;k<N;k++) C[k]+=dcb[k];
        E+=bd;
        a[bi]=-a[bi];
        tabu[bi]=it+tb+rnd(tr+1);
        if(E<lbE){lbE=E;memcpy(outA,a,sizeof(int)*(N+2));}
        trybest();
        if((it&255)==0 && elapsed()>tlimit) return lbE;
    }
    return lbE;
}

/* ---------------- self avoiding walk ---------------- */
#define TBITS 21
#define TSIZE (1u<<TBITS)
static uint64_t *ht_key;
static uint32_t *ht_stamp;
static uint32_t gen=1;
static uint64_t rh[MAXN];
static void ht_clear(void){ gen++; if(gen==0){memset(ht_stamp,0,sizeof(uint32_t)*TSIZE);gen=1;} }
static inline uint32_t hindex(uint64_t h){ return (uint32_t)((h*0x9E3779B97F4A7C15ULL)>>(64-TBITS)); }
static inline int ht_has(uint64_t h){
    uint32_t idx=hindex(h);
    for(int p=0;p<8;p++){
        uint32_t j=(idx+p)&(TSIZE-1);
        if(ht_stamp[j]!=gen) return 0;
        if(ht_key[j]==h) return 1;
    }
    return 0;
}
static inline void ht_add(uint64_t h){
    uint32_t idx=hindex(h);
    for(int p=0;p<8;p++){
        uint32_t j=(idx+p)&(TSIZE-1);
        if(ht_stamp[j]!=gen){ht_stamp[j]=gen;ht_key[j]=h;return;}
        if(ht_key[j]==h) return;
    }
    ht_stamp[idx]=gen;ht_key[idx]=h;
}

static void saw_run(long long maxStep, int pert, int*outA){
    computeC();
    uint64_t h=0;
    for(int i=1;i<=N;i++) h += (a[i]>0)? rh[i] : (0-rh[i]);
    ht_add(h);
    long long lbE=E; memcpy(outA,a,sizeof(int)*(N+2));
    trybest();
    for(long long s=0;s<maxStep;s++){
        int bi=-1,bd=INT_MAX;
        for(int i=1;i<=N;i++){
            uint64_t hh = h - 2*((a[i]>0)? rh[i] : (0-rh[i]));
            if(ht_has(hh)) continue;
            int d=deltaE(i,dc);
            if(d<bd){bd=d;bi=i;}
        }
        if(bi<0) break;
        deltaE(bi,dcb);
        for(int k=1;k<N;k++) C[k]+=dcb[k];
        E+=bd;
        h -= 2*((a[bi]>0)? rh[bi] : (0-rh[bi]));
        a[bi]=-a[bi];
        ht_add(h);
        if(E<lbE){lbE=E;memcpy(outA,a,sizeof(int)*(N+2));}
        trybest();
        if((s&255)==0 && elapsed()>tlimit) return;
    }
    (void)pert;
}

int main(int argc,char**argv){
    N=atoi(argv[1]);
    tlimit=atof(argv[2]);
    rs ^= (uint64_t)atoll(argv[3])*0x9E3779B97F4A7C15ULL + 12345;
    outfile=argv[4];
    int mode=atoi(argv[5]);
    bestE=LLONG_MAX;
    t0=clock();
    for(int i=0;i<16;i++) xr();
    for(int i=0;i<MAXN;i++) rh[i]=xr()|1ULL;
    ht_key=malloc(sizeof(uint64_t)*TSIZE);
    ht_stamp=calloc(TSIZE,sizeof(uint32_t));
    if(!ht_key||!ht_stamp){fprintf(stderr,"alloc fail\n");return 1;}

    if(mode==1){
        int tb=atoi(argv[6]), tr=atoi(argv[7]);
        long long mi=atoll(argv[8]);
        int cur[MAXN],nw[MAXN];
        long long curE;
        /* first run from random */
        for(int i=1;i<=N;i++) a[i]=rnd(2)?1:-1;
        curE=tabu_run(mi,tb,tr,cur);
        while(elapsed()<tlimit){
            if(rnd(100)<70){
                memcpy(a,cur,sizeof(int)*(N+2));
                int k=1+rnd(6);
                for(int j=0;j<k;j++) a[1+rnd(N)]*=-1;
            } else {
                for(int i=1;i<=N;i++) a[i]=rnd(2)?1:-1;
            }
            long long e=tabu_run(mi,tb,tr,nw);
            if(e<curE){curE=e;memcpy(cur,nw,sizeof(int)*(N+2));}
        }
    } else if(mode==3){
        long long ms=atoll(argv[6]);
        int pert=argc>7?atoi(argv[7]):4;
        int cur[MAXN];
        for(int i=1;i<=N;i++) a[i]=rnd(2)?1:-1;
        saw_run(ms,0,cur);
        long long curE=bestE;
        while(elapsed()<tlimit){
            if(rnd(100)<60){
                memcpy(a,cur,sizeof(int)*(N+2));
                int k=1+rnd(pert);
                for(int j=0;j<k;j++) a[1+rnd(N)]*=-1;
            } else {
                for(int i=1;i<=N;i++) a[i]=rnd(2)?1:-1;
            }
            long long before=bestE;
            saw_run(ms,0,cur);
            curE=bestE;
            (void)before; (void)curE;
        }
    }
    fprintf(stderr,"bestE=%lld\n",bestE);
    return 0;
}
