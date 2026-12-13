#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define N 650
#define MAXDIV 32

static int x[N+1];
static int L[N+1];
static int off[N+1];
static short Sarr[8192];          /* flat storage: S[d][m] at off[d]+m, m=1..L[d] */
static int ndiv[N+1];
static int divd[N+1][MAXDIV];    /* divisors d of i */
static int divk[N+1][MAXDIV];    /* k = i/d */
static long long E;
static int totSlots;

static unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long xrand(void){
    rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17;
    return rngstate;
}
static inline int rndint(int n){ return (int)(xrand() % (unsigned long long)n); }

static void init_tables(void){
    totSlots = 1;
    for (int d=1; d<=N; d++){
        L[d] = N/d;
        off[d] = totSlots;
        totSlots += L[d]+1;
    }
    for (int i=1;i<=N;i++) ndiv[i]=0;
    for (int d=1; d<=N; d++)
        for (int i=d; i<=N; i+=d){
            int j = ndiv[i]++;
            divd[i][j] = d;
            divk[i][j] = i/d;
        }
}

static void build_S(void){
    E = 0;
    for (int d=1; d<=N; d++){
        int t = 0;
        int o = off[d];
        for (int m=1; m<=L[d]; m++){
            t += x[m*d];
            Sarr[o+m] = (short)t;
            E += (long long)t*t;
        }
    }
}

static inline long long delta_flip(int i){
    int xi = x[i];
    long long dl = 0;
    int nd = ndiv[i];
    for (int j=0;j<nd;j++){
        int d = divd[i][j], k = divk[i][j];
        int o = off[d], Ld = L[d];
        /* new = old - 2*xi ; delta = 4 - 4*xi*old */
        for (int m=k; m<=Ld; m++)
            dl += 4 - 4*xi*(int)Sarr[o+m];
    }
    return dl;
}

static inline void apply_flip(int i){
    int xi = x[i];
    int nd = ndiv[i];
    for (int j=0;j<nd;j++){
        int d = divd[i][j], k = divk[i][j];
        int o = off[d], Ld = L[d];
        for (int m=k; m<=Ld; m++){
            int old = Sarr[o+m];
            int nw = old - 2*xi;
            E += (long long)nw*nw - (long long)old*old;
            Sarr[o+m] = (short)nw;
        }
    }
    x[i] = -xi;
}

static int order[N];

static long long descend(void){
    int improved = 1;
    while (improved){
        improved = 0;
        for (int t=0;t<N;t++){
            int i = order[t];
            if (delta_flip(i) < 0){ apply_flip(i); improved = 1; }
        }
    }
    return E;
}

static long long bestE;
static int bestx[N+1];

static void save_best(const char *path){
    FILE *f = fopen(path,"w");
    if(!f) return;
    for (int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-', f);
    fputc('\n', f);
    fclose(f);
}

int main(int argc, char**argv){
    double timelimit = 20.0;
    const char *outpath = "best.txt";
    int seed = 1;
    int mode = 0; /* 0 random start, 1 alternate, 2 period4, 3 from file */
    const char *inpath = NULL;
    for (int a=1;a<argc;a++){
        if(!strcmp(argv[a],"-t")) timelimit = atof(argv[++a]);
        else if(!strcmp(argv[a],"-o")) outpath = argv[++a];
        else if(!strcmp(argv[a],"-s")) seed = atoi(argv[++a]);
        else if(!strcmp(argv[a],"-m")) mode = atoi(argv[++a]);
        else if(!strcmp(argv[a],"-i")) inpath = argv[++a];
    }
    init_tables();
    rngstate ^= (unsigned long long)seed * 0x9E3779B97F4A7C15ULL;
    for (int i=0;i<50;i++) xrand();
    for (int i=0;i<N;i++) order[i]=i+1;

    for (int i=1;i<=N;i++){
        if (mode==1) x[i] = (i%2==1)?1:-1;
        else if (mode==2){ int r=i%4; x[i] = (r==1||r==0)?1:-1; }
        else x[i] = (rndint(2))?1:-1;
    }
    if (inpath){
        FILE*f=fopen(inpath,"r"); int c,idx=1;
        if(f){ while((c=fgetc(f))!=EOF && idx<=N){ if(c=='+') x[idx++]=1; else if(c=='-') x[idx++]=-1; } fclose(f);}
    }
    build_S();
    bestE = E; memcpy(bestx,x,sizeof(x));
    save_best(outpath);
    fprintf(stderr,"start E=%lld\n",E);

    clock_t t0 = clock();
    long long iters=0;
    while (1){
        double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
        if (el > timelimit) break;
        /* perturb from current best */
        memcpy(x,bestx,sizeof(x));
        build_S();
        int k = 1 + rndint(10);
        for (int j=0;j<k;j++) apply_flip(1+rndint(N));
        /* randomize order */
        for (int i=N-1;i>0;i--){ int j=rndint(i+1); int tmp=order[i]; order[i]=order[j]; order[j]=tmp; }
        descend();
        iters++;
        if (E < bestE){
            bestE = E; memcpy(bestx,x,sizeof(x)); save_best(outpath);
            fprintf(stderr,"it %lld E=%lld  (%.2fs)\n",iters,bestE,(double)(clock()-t0)/CLOCKS_PER_SEC);
        }
    }
    fprintf(stderr,"done iters=%lld bestE=%lld\n",iters,bestE);
    save_best(outpath);
    printf("%lld\n",bestE);
    return 0;
}
