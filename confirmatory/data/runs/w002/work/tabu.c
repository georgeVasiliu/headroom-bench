#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define N 650
#define MAXDIV 32

static int x[N+1];
static int L[N+1];
static int ndiv[N+1];
static int divd[N+1][MAXDIV];
static long long E;
static int g[N+1];
static int bestx[N+1];
static long long bestE;
static long long tabu[N+1];
static int qdiag[N+1];

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xrand(void){
    rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17;
    return rs;
}
static inline int rndint(int n){ return (int)(xrand() % (unsigned long long)n); }

static void init_tables(void){
    for (int d=1; d<=N; d++) L[d] = N/d;
    for (int j=1;j<=N;j++) qdiag[j]=0;
    for (int d=1; d<=N; d++) for (int a=1;a<=L[d];a++) qdiag[a*d] += L[d]-a+1;
    for (int i=1;i<=N;i++) ndiv[i]=0;
    for (int d=1; d<=N; d++)
        for (int i=d; i<=N; i+=d){
            int j = ndiv[i]++;
            divd[i][j] = d;
        }
}

/* compute g[j] = (Qx)_j and E from scratch */
static int tmpS[N+1], tmpT[N+2];
static void build_g(void){
    for (int j=1;j<=N;j++) g[j]=0;
    for (int d=1; d<=N; d++){
        int Ld = L[d];
        int s=0;
        for (int a=1;a<=Ld;a++){ s += x[a*d]; tmpS[a]=s; }
        int t=0;
        tmpT[Ld+1]=0;
        for (int a=Ld;a>=1;a--){ t += (Ld-a+1)*x[a*d]; tmpT[a]=t; }
        for (int a=1;a<=Ld;a++){
            g[a*d] += (Ld-a+1)*tmpS[a] + tmpT[a+1];
        }
    }
    long long e=0;
    for (int j=1;j<=N;j++) e += (long long)x[j]*g[j];
    E = e;
}

static void save_best(const char *path){
    FILE *f = fopen(path,"w");
    if(!f) return;
    for (int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-', f);
    fputc('\n', f);
    fclose(f);
}

static inline void do_flip(int i){
    int xi = x[i];
    int nd = ndiv[i];
    for (int q=0;q<nd;q++){
        int d = divd[i][q];
        int a = i/d, Ld = L[d];
        int c1 = -2*xi*(Ld-a+1);
        int *gp = g;
        for (int b=1;b<=a;b++) gp[d*b] += c1;
        for (int b=a+1;b<=Ld;b++) gp[d*b] += -2*xi*(Ld-b+1);
    }
    x[i] = -xi;
}

int main(int argc, char**argv){
    double timelimit = 20.0;
    const char *outpath = "bt.txt";
    const char *inpath = NULL;
    int seed = 1;
    int tenure = 20;
    long long stag = 200000;
    for (int a=1;a<argc;a++){
        if(!strcmp(argv[a],"-t")) timelimit = atof(argv[++a]);
        else if(!strcmp(argv[a],"-o")) outpath = argv[++a];
        else if(!strcmp(argv[a],"-s")) seed = atoi(argv[++a]);
        else if(!strcmp(argv[a],"-i")) inpath = argv[++a];
        else if(!strcmp(argv[a],"-T")) tenure = atoi(argv[++a]);
        else if(!strcmp(argv[a],"-g")) stag = atoll(argv[++a]);
    }
    init_tables();
    rs ^= (unsigned long long)seed * 0x9E3779B97F4A7C15ULL;
    for (int i=0;i<100;i++) xrand();
    for (int i=1;i<=N;i++) x[i] = rndint(2)?1:-1;
    if (inpath){
        FILE*f=fopen(inpath,"r"); int c,idx=1;
        if(f){ while((c=fgetc(f))!=EOF && idx<=N){ if(c=='+') x[idx++]=1; else if(c=='-') x[idx++]=-1; } fclose(f);}
    }
    build_g();
    bestE = E; memcpy(bestx,x,sizeof(x)); save_best(outpath);
    fprintf(stderr,"start E=%lld\n",E);
    clock_t t0=clock();
    long long iter=0, lastimp=0;
    for (int j=1;j<=N;j++) tabu[j]=0;
    while(1){
        if ((iter & 1023)==0){
            double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
            if (el>timelimit) break;
        }
        /* choose best allowed move */
        int bj=-1; long long bd=0;
        for (int j=1;j<=N;j++){
            long long dj = -4LL*x[j]*g[j] + 4LL*qdiag[j];
            if (tabu[j] > iter && !(E+dj < bestE)) continue;
            if (bj<0 || dj<bd){ bd=dj; bj=j; }
        }
        if (bj<0){ /* all tabu: clear */
            for (int j=1;j<=N;j++) tabu[j]=0; continue;
        }
        E += bd;
        do_flip(bj);
        tabu[bj] = iter + tenure + rndint(tenure/2+2);
        iter++;
        if (E < bestE){
            bestE=E; memcpy(bestx,x,sizeof(x)); save_best(outpath);
            lastimp=iter;
            if(iter%50000<3000) fprintf(stderr,"iter %lld E=%lld (%.2fs)\n",iter,bestE,(double)(clock()-t0)/CLOCKS_PER_SEC);
        } else if (iter - lastimp > stag){
            /* restart: usually from best with kick, sometimes fresh random */
            int fresh = (rndint(5)==0);
            if (fresh) { for (int j=1;j<=N;j++) x[j] = rndint(2)?1:-1; }
            else {
                memcpy(x,bestx,sizeof(x));
                int k = 2 + rndint(14);
                for (int q=0;q<k;q++) x[1+rndint(N)] *= -1;
            }
            build_g();
            for (int j=1;j<=N;j++) tabu[j]=0;
            tenure = 15 + rndint(70);
            lastimp=iter;
        }
    }
    fprintf(stderr,"done iter=%lld bestE=%lld\n",iter,bestE);
    save_best(outpath);
    printf("%lld\n",bestE);
    return 0;
}
