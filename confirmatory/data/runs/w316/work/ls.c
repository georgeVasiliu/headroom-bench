#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 650

static int A[N][N];
static int x[N], b[N];
static long long E;
static int bestx[N];
static long long bestE;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (double)(xr()>>11) * (1.0/9007199254740992.0); }

static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec + 1e-9*t.tv_nsec; }

static void recompute(void){
    long long e=0;
    for(int i=0;i<N;i++){
        long long s=0;
        const int *Ai=A[i];
        for(int j=0;j<N;j++) s += (long long)Ai[j]*x[j];
        b[i]=(int)s;
        e += (long long)x[i]*(long long)b[i];
    }
    E=e;
}

/* greedy 1-flip descent to local min */
static void descent(void){
    for(;;){
        int bi=-1; long long bd=0;
        for(int k=0;k<N;k++){
            long long d = -4LL*x[k]*b[k];
            if(d<bd){ bd=d; bi=k; }
        }
        if(bi<0) return;
        int xk=x[bi];
        E += bd;
        const int *Ai=A[bi];
        for(int j=0;j<N;j++) b[j] -= 2*xk*Ai[j];
        x[bi]=-xk;
    }
}

/* first-improvement randomized descent */
static void descent_rand(void){
    for(;;){
        int bi=-1; long long bd=0;
        int start=(int)(xr()%N);
        for(int t=0;t<N;t++){
            int k=start+t; if(k>=N)k-=N;
            long long d = -4LL*x[k]*b[k];
            if(d<bd){ bd=d; bi=k; break; }
        }
        if(bi<0) return;
        int xk=x[bi];
        E += bd;
        const int *Ai=A[bi];
        for(int j=0;j<N;j++) b[j] -= 2*xk*Ai[j];
        x[bi]=-xk;
    }
}

static void save_best(const char *fn){
    FILE *f=fopen(fn,"w");
    for(int i=0;i<N;i++) fputc(bestx[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
}

int main(int argc,char**argv){
    double TMAX = argc>1? atof(argv[1]) : 10.0;
    const char *fn = argc>2? argv[2] : "best.txt";
    unsigned long long seed = argc>3? strtoull(argv[3],0,10) : 12345;
    rs ^= seed*0x9E3779B97F4A7C15ULL; for(int i=0;i<20;i++) xr();

    /* build A */
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) A[i][j]=0;
    for(int d=1;d<=N;d++){
        int L=N/d;
        for(int a=1;a<=L;a++){
            int i=d*a-1;
            for(int c=1;c<=L;c++){
                int j=d*c-1;
                int mx = a>c?a:c;
                A[i][j] += L+1-mx;
            }
        }
    }

    bestE = -1;
    double t0=now();
    long long iters=0, restarts=0;
    /* initial */
    for(int i=0;i<N;i++) x[i] = (xr()&1)?1:-1;
    recompute();
    descent();
    if(bestE<0 || E<bestE){ bestE=E; memcpy(bestx,x,sizeof x); }

    int perturb = 8;
    while(now()-t0 < TMAX){
        restarts++;
        /* perturb best */
        memcpy(x,bestx,sizeof x);
        int q = perturb + (int)(xr()% (unsigned)(perturb+1));
        for(int t=0;t<q;t++){ int k=(int)(xr()%N); x[k]=-x[k]; }
        recompute();
        descent_rand();
        iters++;
        if(E<bestE){
            bestE=E; memcpy(bestx,x,sizeof x); save_best(fn);
            if(perturb>2) perturb--;
        } else {
            if((xr()&7)==0 && perturb<40) perturb++;
        }
    }
    save_best(fn);
    fprintf(stderr,"bestE=%lld restarts=%lld\n",bestE,restarts);
    printf("%lld\n",bestE);
    return 0;
}
