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
static int dcs[MAXN];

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

/* tabu polish: run tabu search from current a for up to maxIter iters (also stop at global time limit);
   returns best energy found, state copied to outA */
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

/* skew symmetric helpers: free variable j (1..M) controls positions j and N+1-j */
static int M;
static inline int mirror(int j){ return N+1-j; }

/* combined delta of flipping x_j in skew representation */
static inline int deltaSkew(int j,int *dcout){
    int m=mirror(j);
    int d1=deltaE(j,dcout);       /* state S */
    for(int k=1;k<N;k++) C[k]+=dcout[k];
    a[j]=-a[j];
    int d2=deltaE(m,dcs);         /* state S' */
    for(int k=1;k<N;k++) C[k]-=dcout[k];
    a[j]=-a[j];
    return d1+d2;
}
static inline void applySkew(int j){
    int m=mirror(j);
    int d1=deltaE(j,dcb);
    for(int k=1;k<N;k++) C[k]+=dcb[k];
    a[j]=-a[j];
    int d2=deltaE(m,dcs);
    for(int k=1;k<N;k++) C[k]+=dcs[k];
    a[m]=-a[m];
    E+=d1+d2;
}

/* SAW over a chosen move set: type 0 = all positions, type 1 = skew pairs */
static void saw_run(long long maxStep,int type,int*outA){
    ht_clear();
    computeC();
    uint64_t h=0;
    for(int i=1;i<=N;i++) h += (a[i]>0)? rh[i] : (0-rh[i]);
    ht_add(h);
    long long lbE=E; memcpy(outA,a,sizeof(int)*(N+2));
    trybest();
    for(long long s=0;s<maxStep;s++){
        int bi=-1,bd=INT_MAX;
        if(type==0){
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
        } else {
            for(int j=1;j<=M;j++){
                uint64_t hj = h - 2*((a[j]>0)? rh[j] : (0-rh[j]));
                int m=mirror(j);
                if(m!=j) hj -= 2*((a[m]>0)? rh[m] : (0-rh[m]));
                if(ht_has(hj)) continue;
                int d=deltaSkew(j,dc);
                if(d<bd){bd=d;bi=j;}
            }
            if(bi<0) break;
            h -= 2*((a[bi]>0)? rh[bi] : (0-rh[bi]));
            { int m=mirror(bi); if(m!=bi) h -= 2*((a[m]>0)? rh[m] : (0-rh[m])); }
            applySkew(bi);
        }
        ht_add(h);
        if(E<lbE){lbE=E;memcpy(outA,a,sizeof(int)*(N+2));}
        trybest();
        if((s&255)==0 && elapsed()>tlimit) return;
    }
}

static void randomSeq(void){ for(int i=1;i<=N;i++) a[i]=rnd(2)?1:-1; a[1]=1; }
static void randomSkew(void){
    M=N/2;
    for(int i=1;i<=M;i++){
        int v=rnd(2)?1:-1;
        a[i]=v;
        a[N+1-i]= ((i&1)? v : -v);
    }
}


/* ---------- simulated annealing ---------- */
#include <math.h>
static void sa_run(double until, double T0, double Tmin, long long cycleMoves, int pert){
    computeC();
    trybest();
    long long moves=0;
    double T=T0;
    double ratio=pow(Tmin/T0, 1.0/200.0); /* T multiplied by ratio every cycleMoves/200 moves */
    long long sub=cycleMoves/200; if(sub<1) sub=1;
    while(1){
        int i=1+rnd(N);
        int d=deltaE(i,dc);
        int acc;
        if(d<=0) acc=1;
        else acc = ((double)(xr()>>11)*(1.0/9007199254740992.0) < exp(-(double)d/T));
        if(acc){
            for(int k=1;k<N;k++) C[k]+=dc[k];
            E+=d; a[i]=-a[i];
            if(E<bestE) trybest();
        }
        moves++;
        if((moves%sub)==0){
            T*=ratio;
            if(T<Tmin){
                /* restart cycle */
                memcpy(a,besta,sizeof(int)*(N+2));
                int k=1+rnd(pert);
                for(int j=0;j<k;j++) a[1+rnd(N)]*=-1;
                computeC();
                T=T0;
                if(elapsed()>until) return;
            }
        }
        if((moves&1023)==0 && elapsed()>until) return;
    }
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
    M=N/2;

    if(mode==3 || mode==4){
        long long ms=atoll(argv[6]);
        int pert=argc>7?atoi(argv[7]):4;
        int type=(mode==4);
        int cur[MAXN];
        if(type) randomSkew(); else randomSeq();
        saw_run(ms,type,cur);
        while(elapsed()<tlimit){
            if(rnd(100)<60){
                memcpy(a,cur,sizeof(int)*(N+2));
                int k=1+rnd(pert);
                for(int j2=0;j2<k;j2++){
                    if(type){ int j=1+rnd(M); int m=mirror(j); a[j]=-a[j]; if(m!=j)a[m]=-a[m]; }
                    else a[1+rnd(N)]*=-1;
                }
            } else {
                if(type) randomSkew(); else randomSeq();
            }
            saw_run(ms,type,cur);
        }
    } else if(mode==5){
        double until=atof(argv[6]);
        double T0=atof(argv[7]), Tmin=atof(argv[8]);
        long long cm=atoll(argv[9]);
        int pert=atoi(argv[10]);
        if(argc>11){ /* load start from file */ }
        randomSeq();
        sa_run(until,T0,Tmin,cm,pert);
    } else if(mode==2){
        /* memetic: population + tabu polish + uniform crossover */
        int POP=atoi(argv[6]);
        long long K=atoll(argv[7]);
        int tb=atoi(argv[8]), tr=atoi(argv[9]);
        int **pop=malloc(sizeof(int*)*POP);
        long long *pe=malloc(sizeof(long long)*POP);
        int tmp[MAXN];
        for(int p=0;p<POP;p++){
            pop[p]=malloc(sizeof(int)*(N+2));
            randomSeq();
            pe[p]=tabu_run(K,tb,tr,tmp);
            memcpy(pop[p],tmp,sizeof(int)*(N+2));
            if(elapsed()>tlimit) break;
        }
        while(elapsed()<tlimit){
            int i1=rnd(POP), i2=rnd(POP);
            /* tournament */
            if(pe[i2]<pe[i1]) i1=i2;
            i2=rnd(POP); int i3=rnd(POP);
            if(pe[i3]<pe[i2]) i2=i3;
            for(int i=1;i<=N;i++) a[i] = (rnd(2)? pop[i1][i] : pop[i2][i]);
            a[1]=1;
            long long e=tabu_run(K,tb,tr,tmp);
            /* find worst */
            int w=0; for(int p=1;p<POP;p++) if(pe[p]>pe[w]) w=p;
            if(e<pe[w]){ pe[w]=e; memcpy(pop[w],tmp,sizeof(int)*(N+2)); }
            else if(rnd(100)<5){ /* diversify worst */ }
        }
    }
    fprintf(stderr,"bestE=%lld\n",bestE);
    return 0;
}
