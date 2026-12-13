#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

#define N 178

static int a[N+2], C[N+2], dc[N+2], dE[N+2];
static int E;

static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd() % (uint64_t)m); }
static inline double rndd(void){ return (double)(rnd()>>11) * (1.0/9007199254740992.0); }

static int bestA[N+2], gBest;

static void initE(void){
    E = 0;
    for(int k=1;k<N;k++){
        int s=0;
        for(int i=1;i+k<=N;i++) s += a[i]*a[i+k];
        C[k]=s; E += s*s;
    }
}

static inline int delta_store(int j){
    int aj=a[j], de=0;
    for(int k=1;k<N;k++){
        int s=0;
        if(j-k>=1) s += a[j-k];
        if(j+k<=N) s += a[j+k];
        int d = -2*aj*s;
        dc[k]=d;
        de += (2*C[k]+d)*d;
    }
    return de;
}

static inline void apply_stored(int j){
    int de=0;
    for(int k=1;k<N;k++){ de += (2*C[k]+dc[k])*dc[k]; C[k]+=dc[k]; }
    E += de;
    a[j] = -a[j];
}

static void save(void){
    FILE *f=fopen("/work/best.txt","w");
    for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-', f);
    fputc('\n', f); fclose(f);
    fprintf(stderr,"SAVED E=%d\n", gBest);
}

static inline void check_best(void){
    if(E < gBest){ gBest = E; memcpy(bestA,a,sizeof(int)*(N+2)); save(); }
}

/* steepest descent to local optimum; returns final E */
static int descend(void){
    for(;;){
        int bj=-1,bd=0;
        for(int j=1;j<=N;j++){
            int de=delta_store(j);
            if(bj<0 || de<bd){ bj=j; bd=de; }
        }
        if(bd>=0) break;
        apply_stored(bj);
        check_best();
    }
    return E;
}

/* SA with cycles restarting from global best */
static void sa_cycles(long steps, double T0, double Tmin, int nlev, int cycles){
    long per = steps/cycles; if(per<1) per=1;
    long perLevel = per/nlev; if(perLevel<1) perLevel=1;
    double alpha = pow(Tmin/T0, 1.0/(double)nlev);
    for(int cy=0; cy<cycles; cy++){
        memcpy(a,bestA,sizeof(int)*(N+2));
        initE();
        double T=T0;
        for(int lev=0; lev<nlev; lev++){
            double invT=1.0/T;
            for(long q=0;q<perLevel;q++){
                int j=1+rndint(N);
                int de=delta_store(j);
                if(de<=0) apply_stored(j);
                else if(rndd()<exp(-(double)de*invT)) apply_stored(j);
                check_best();
            }
            T*=alpha;
        }
        descend();
    }
}

static void ils(long iters, int qmin, int qmax){
    for(long it=0; it<iters; it++){
        memcpy(a,bestA,sizeof(int)*(N+2));
        initE();
        int q = qmin + rndint(qmax-qmin+1);
        for(int t=0;t<q;t++){
            int j=1+rndint(N);
            delta_store(j); apply_stored(j);
        }
        descend();
    }
}

int main(int argc, char **argv){
    /* usage: labs4 mode seconds seed [p1 p2 p3] */
    int mode = argc>1?atoi(argv[1]):1;
    double secs = argc>2?atof(argv[2]):10.0;
    long seed = argc>3?atol(argv[3]):1;
    rs = (uint64_t)seed*2654435761ULL + 88172645463325252ULL;
    for(int i=0;i<20;i++) rnd();
    /* start from current best file if exists */
    FILE *f=fopen("/work/best.txt","r");
    int have=0;
    if(f){
        char buf[4096]; 
        if(fgets(buf,sizeof buf,f)){
            int n=0;
            for(char *p=buf; *p && n<N; p++){
                if(*p=='+'){ a[++n]=1; }
                else if(*p=='-'){ a[++n]=-1; }
            }
            if(n==N) have=1;
        }
        fclose(f);
    }
    if(!have) for(int i=1;i<=N;i++) a[i]=(rnd()&1)?1:-1;
    initE();
    gBest=E; memcpy(bestA,a,sizeof(int)*(N+2));
    fprintf(stderr,"start E=%d mode=%d\n", E, mode);
    clock_t t0=clock();
    if(mode==1){
        double T0=argc>4?atof(argv[4]):100.0, Tmin=argc>5?atof(argv[5]):0.5;
        int nlev=argc>6?atoi(argv[6]):100, cycles=argc>7?atoi(argv[7]):1;
        long steps=argc>8?atol(argv[8]):4000000;
        while((double)(clock()-t0)/CLOCKS_PER_SEC < secs){
            sa_cycles(steps, T0,Tmin,nlev,cycles);
        }
    } else {
        int qmin=argc>4?atoi(argv[4]):2, qmax=argc>5?atoi(argv[5]):8;
        while((double)(clock()-t0)/CLOCKS_PER_SEC < secs){
            ils(200, qmin, qmax);
        }
    }
    printf("mode=%d bestE=%d MF=%.3f\n", mode, gBest, 15842.0/gBest);
    return 0;
}
