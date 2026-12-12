#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
static signed char a[N];
static int C[N];
static long long E;
static int besta[N];
static long long bestE;
static unsigned long long rs;

static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(rnd()%(unsigned long long)m); }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void compute_all(void){
    for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; }
    long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k];
    E=e;
}
static inline long long deltaE(int i){
    long long d=0; int ai=a[i];
    for(int k=1;k<N;k++){
        int s=0;
        if(i-k>=0) s+=a[i-k];
        if(i+k<N) s+=a[i+k];
        int dc=-2*ai*s;
        d+=2*(long long)C[k]*dc + (long long)dc*dc;
    }
    return d;
}
static inline void flip(int i){
    int ai=a[i];
    for(int k=1;k<N;k++){
        int s=0;
        if(i-k>=0) s+=a[i-k];
        if(i+k<N) s+=a[i+k];
        C[k]+=-2*ai*s;
    }
    a[i]=(signed char)(-ai);
    /* recompute E incrementally is annoying; recompute cheap enough */
    long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k];
    E=e;
}
static void save_best(const char*path){
    FILE*f=fopen(path,"w");
    if(!f) return;
    for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
}
static int tabu[N];
static int cur[N];

static void record(void){
    if(E<bestE){
        bestE=E;
        for(int i=0;i<N;i++) besta[i]=a[i];
        save_best("best.txt");
        printf("E=%lld score=%lld\n",E,15842000000LL/E); fflush(stdout);
    }
}

int main(int argc,char**argv){
    unsigned long long seed = argc>1?strtoull(argv[1],0,10):12345;
    double tlimit = argc>2?atof(argv[2]):30.0;
    int startmode = argc>3?atoi(argv[3]):0; /* 0 random, 1 from file best.txt */
    rs = seed*2654435761ULL + 88172645463325252ULL;
    if(!rs) rs=1;
    bestE = 1LL<<60;
    if(startmode==1){
        FILE*f=fopen("best.txt","r");
        if(f){ int i=0,ch; while((ch=fgetc(f))!=EOF && i<N){ if(ch=='+'){a[i++]=1;} else if(ch=='-'){a[i++]=-1;} } fclose(f);
            if(i==N){ compute_all(); record(); } }
    }
    clock_t t0=clock();
    long long iters=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        /* start */
        if(startmode==1 && bestE<(1LL<<59)){
            for(int i=0;i<N;i++) a[i]=besta[i];
            int flips = 3 + rndi(6);
            for(int t=0;t<flips;t++){ int i=rndi(N); a[i]=-a[i]; }
        } else {
            for(int i=0;i<N;i++) a[i]= (rnd()&1)?1:-1;
        }
        compute_all();
        for(int i=0;i<N;i++){ tabu[i]=0; cur[i]=0; }
        int tenureBase = 6 + rndi(10);
        long long localBest=E;
        int noimp=0;
        int maxnoimp = 2000 + rndi(4000);
        for(long long it=1; ; it++){
            int bi=-1; long long bd=0; int ties=0;
            for(int i=0;i<N;i++){
                long long d=deltaE(i);
                int istabu = (tabu[i]>it);
                if(istabu && (E+d>=localBest)) continue;
                if(bi<0 || d<bd){ bi=i; bd=d; ties=1; }
                else if(d==bd){ ties++; if(rndi(ties)==0){ bi=i; } }
            }
            if(bi<0) break;
            flip(bi);
            tabu[bi] = it + tenureBase + rndi(5);
            iters++;
            if(E<localBest){ localBest=E; noimp=0; } else noimp++;
            record();
            if(noimp>maxnoimp) break;
            if(bestE<=0) break;
        }
        if(bestE<0) break;
    }
    printf("done iters=%lld bestE=%lld score=%lld\n",iters,bestE,15842000000LL/bestE);
    return 0;
}
