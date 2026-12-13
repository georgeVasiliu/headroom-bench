#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>

#define NMAX 200
#define HASHBITS 21
#define HASHSIZE (1u<<HASHBITS)
#define HASHMASK (HASHSIZE-1)

static int n = 178;
static int ai[NMAX];
static float af[NMAX], arf[NMAX], Cf[NMAX];
static int Cint[NMAX];
static int R[NMAX];
static long E;
static int bestai[NMAX];
static long bestE;
static uint64_t zob[NMAX], curhash;
static unsigned long long s0;
static inline uint64_t xr(void){ s0^=s0<<13; s0^=s0>>7; s0^=s0<<17; return s0; }
static inline double urand(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static clock_t t0; static double secs;
static const char* outpath;
static double elapsed(void){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }

static void recompute(void){
    for (int k=1;k<n;k++){ int c=0; for(int p=0;p+k<n;p++) c+=ai[p]*ai[p+k]; Cint[k]=c; Cf[k]=(float)c; }
    long e=0; for (int k=1;k<n;k++) e += (long)Cint[k]*Cint[k]; E=e;
    for (int p=0;p<n;p++){ int m=(p<n-1-p)?p:n-1-p; int r=0; for(int k=1;k<=m;k++) r+=ai[p-k]*ai[p+k]; R[p]=r; }
    for (int p=0;p<n;p++){ af[p]=(float)ai[p]; arf[n-1-p]=(float)ai[p]; }
    curhash=0; for (int p=0;p<n;p++) if (ai[p]<0) curhash ^= zob[p];
}

static void record(void){
    if (E<bestE){
        bestE=E;
        for(int p=0;p<n;p++) bestai[p]=ai[p];
        fprintf(stderr,"improve E=%ld F=%.4f score=%ld t=%.1f\n",E,(double)n*n/(2.0*(double)E),15842000000L/E,elapsed());
        fflush(stderr);
    }
}
static void write_sol(void){
    FILE* f=fopen(outpath,"w"); if(!f) return;
    for(int p=0;p<n;p++) fputc(bestai[p]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}

/* exact delta for single flip at 0-based position p */
static inline int delta_single(int p){
    int de=0, ap=ai[p];
    for (int k=1;k<n;k++){
        int t=0;
        if (p-k>=0) t+=ai[p-k];
        if (p+k<n) t+=ai[p+k];
        int d=-2*ap*t;
        de += 2*Cint[k]*d + d*d;
    }
    return de;
}
static inline void apply_single(int p){
    int ap=ai[p];
    for (int k=1;k<n;k++){
        int t=0;
        if (p-k>=0) t+=ai[p-k];
        if (p+k<n) t+=ai[p+k];
        int d=-2*ap*t;
        Cint[k]+=d; Cf[k]=(float)Cint[k];
    }
    ai[p]=-ap; af[p]=(float)ai[p]; arf[n-1-p]=af[p];
    /* R update */
    int lo=(p+1)/2, hi=(n-1+p)/2;  /* 2q-p in [0,n-1] */
    if (lo<0) lo=0; if (hi>n-1) hi=n-1;
    for (int q=lo;q<=hi;q++){
        if (q==p) continue;
        int other=2*q-p;
        R[q] += -2*ap*ai[other];
    }
    if (ap<0) curhash ^= zob[p];
}

/* fast delta for all positions: de[p] = -4 a_p T_p + 4 Q_p */
static void all_deltas(int* de){
    const float* c1 = Cf+1;
    for (int p=0;p<n;p++){
        float s=0;
        const float* x = arf + (n-p);
        for (int u=0;u<p;u++) s += x[u]*c1[u];
        const float* y = af + p + 1;
        for (int u=0;u<n-1-p;u++) s += y[u]*c1[u];
        int Ti = (int)lrintf(s);
        de[p] = -4*ai[p]*Ti + 4*(n-1+2*R[p]);
    }
}

static void greedy(void){
    int improved=1;
    while(improved){
        improved=0; long bd=0; int bp=-1;
        for(int p=0;p<n;p++){ long d=delta_single(p); if(d<bd){bd=d;bp=p;} }
        if(bp>=0){ apply_single(bp); E+=bd; improved=1; }
    }
}

static int load(const char* path){
    FILE* f=fopen(path,"r"); if(!f) return 0;
    int p=0,c;
    while((c=fgetc(f))!=EOF && p<n){ if(c=='+')ai[p++]=1; else if(c=='-')ai[p++]=-1; }
    fclose(f);
    if(p<n) return 0;
    recompute(); return 1;
}

static uint64_t htab[HASHSIZE];
static long long totalsteps=0;

int main(int argc,char**argv){
    int mode=atoi(argv[1]);
    secs=atof(argv[2]);
    s0=strtoull(argv[3],0,10)*6364136223846793005ULL+1442695040888963407ULL;
    if(!s0) s0=12345;
    outpath=argc>4?argv[4]:"/work/best3.txt";
    int tenure=(argc>5)?atoi(argv[5]):10;
    long noimpLim=(argc>6)?atol(argv[6]):5000;
    t0=clock();
    for(int p=0;p<n;p++) zob[p]=xr()|1;
    int started=0;
    if(argc>7) started=load(argv[7]);
    if(!started){ for(int p=0;p<n;p++) ai[p]=(xr()&1)?1:-1; recompute(); }
    bestE=E; for(int p=0;p<n;p++) bestai[p]=ai[p];
    record();


    if(mode==9){
        int de[NMAX];
        for(int trial=0;trial<300;trial++){
            for(int p=0;p<n;p++) ai[p]=(xr()&1)?1:-1;
            recompute();
            for(int t=0;t<20;t++){
                all_deltas(de);
                for(int p=0;p<n;p++){ int e=delta_single(p); if(e!=de[p]){ printf("MISMATCH p=%d fast=%d exact=%d\n",p,de[p],e); return 1; } }
                { int pp=(int)(xr()%(unsigned)n); E+=de[pp]; apply_single(pp); }
            }
            /* verify E and Cint */
            long Et=0; for(int k=1;k<n;k++){ int c=0; for(int p=0;p+k<n;p++) c+=ai[p]*ai[p+k]; if(c!=Cint[k]){printf("C bad\n");return 1;} Et+=(long)c*c; }
            if(Et!=E){ printf("E bad %ld %ld\n",Et,E); return 1; }
        }
        printf("ALL OK\n"); return 0;
    }
    if(mode==0){
        /* tabu search, best improvement */
        static long tabuUntil[NMAX];
        int de[NMAX];
        while(elapsed()<secs){
            if(xr()%4==0){
                for(int p=0;p<n;p++) ai[p]=(xr()&1)?1:-1;
                recompute();
            } else {
                for(int p=0;p<n;p++) ai[p]=bestai[p];
                recompute();
                int npert = 3+(int)(xr()%20);
                for(int t=0;t<npert;t++) apply_single((int)(xr()%(unsigned)n));
                recompute();
            }
            if(E<bestE) record();
            for(int p=0;p<n;p++) tabuUntil[p]=0;
            long step=0, runbest=E; int noimp=0;
            while(noimp<noimpLim){
                all_deltas(de);
                long bd=1L<<60; int bp=-1;
                for(int p=0;p<n;p++){
                    if(tabuUntil[p]>step && E+de[p]>=runbest) continue;
                    if(de[p]<bd){ bd=de[p]; bp=p; }
                }
                if(bp<0) break;
                apply_single(bp); E+=bd; totalsteps++;
                tabuUntil[bp]=step+tenure+(long)(xr()%10);
                step++;
                if(E<bestE) record();
                if(E<runbest){ runbest=E; noimp=0; } else noimp++;
                if((step&63)==0 && elapsed()>secs) break;
            }
            greedy(); record(); write_sol();
        }
    } else if(mode==1){
        /* self-avoiding walk (lssOrel style) */
        int de[NMAX];
        while(elapsed()<secs){
            for(int p=0;p<n;p++) ai[p]=(xr()&1)?1:-1;
            recompute();
            if(E<bestE) record();
            memset(htab,0,sizeof(htab));
            long step=0;
            while(1){
                htab[curhash & HASHMASK] = curhash;
                all_deltas(de);
                long bd=1L<<60; int bp=-1;
                for(int p=0;p<n;p++){
                    uint64_t h=curhash ^ zob[p];
                    if(htab[h & HASHMASK]==h) continue;
                    if(de[p]<bd){ bd=de[p]; bp=p; }
                }
                if(bp<0) break;
                apply_single(bp); E+=bd; step++;
                if(E<bestE) record();
                if((step&63)==0 && elapsed()>secs) break;
            }
            greedy(); record(); write_sol();
        }
    }
    greedy(); record(); write_sol();
    /* final exact verification of best */
    for(int p=0;p<n;p++) ai[p]=bestai[p];
    recompute();
    fprintf(stderr,"final E=%ld (best %ld) F=%.4f steps=%lld rate=%.0f/s\n",E,bestE,(double)n*n/(2.0*(double)bestE),totalsteps,totalsteps/secs);
    return 0;
}
