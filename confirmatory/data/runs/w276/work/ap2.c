#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650

static int *A;
static int Nd[N+1];
static inline int Aat(int i,int j){return A[i*N+j];}

void buildA(void){
    A = malloc(sizeof(int)*N*N);
    for(int d=1; d<=N; d++) Nd[d] = N/d;
    for(int i=1;i<=N;i++) for(int j=1;j<=N;j++){
        int a=i,b=j; while(b){int t=a%b;a=b;b=t;} int gd=a;
        int s=0;
        for(int d=1; d<=gd; d++) if(gd%d==0){
            int mi=i/d, mj=j/d; int mx = mi>mj?mi:mj;
            s += Nd[d] - mx + 1;
        }
        A[(i-1)*N+(j-1)]=s;
    }
}

static int x[N+1];
static long long g[N+1];

long long energyOf(int *xx){
    for(int i=1;i<=N;i++){ long long s=0; int *row=&A[(i-1)*N]; for(int j=1;j<=N;j++) s += (long long)row[j-1]*xx[j]; g[i]=s; }
    long long E=0; for(int i=1;i<=N;i++) E += (long long)xx[i]*g[i];
    return E;
}
long long energyDirect(int *xx){
    long long E=0;
    for(int d=1; d<=N; d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=xx[i]; E+=t*t; } }
    return E;
}

static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd64(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs;}
static inline int rndint(int n){ return (int)(rnd64()%(unsigned long long)n); }

int bestx[N+1]; long long bestE=1000000000000LL;

void saveBest(const char *fn){
    FILE *f=fopen(fn,"w");
    for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
void loadSeq(const char *fn){
    FILE *f=fopen(fn,"r"); if(!f) return;
    int c,k=1; while((c=fgetc(f))!=EOF && k<=N){ if(c=='+'){x[k++]=1;} else if(c=='-'){x[k++]=-1;} }
    fclose(f);
}

static inline void flip(int i){
    long long c=-2LL*x[i]; int *row=&A[(i-1)*N];
    for(int j=1;j<=N;j++) g[j]+=c*row[j-1];
    x[i]=-x[i];
}

/* 1-flip descent */
long long greedy1(long long E){
    int improved=1;
    while(improved){
        improved=0;
        for(int i=1;i<=N;i++){
            long long delta = -4LL*x[i]*(g[i] - (long long)Aat(i-1,i-1)*x[i]);
            if(delta<0){ E+=delta; flip(i); improved=1; }
        }
    }
    return E;
}
/* 2-flip steepest descent (best improvement), repeated */
long long greedy2(long long E){
    for(;;){
        long long bd=0; int bi=-1,bj=-1;
        static long long d1[N+1];
        for(int i=1;i<=N;i++) d1[i]=-4LL*x[i]*(g[i]-(long long)Aat(i-1,i-1)*x[i]);
        for(int i=1;i<=N;i++){
            long long d1i=d1[i]; long long xi=x[i]; int *row=&A[(i-1)*N];
            for(int j=i+1;j<=N;j++){
                long long d = d1i + d1[j] + 8LL*xi*x[j]*row[j-1];
                if(d<bd){ bd=d; bi=i; bj=j; }
            }
        }
        if(bi<0) return E;
        E+=bd; flip(bi); flip(bj);
    }
}

void anneal(int sweeps, double T0, double T1){
    for(int i=1;i<=N;i++) x[i]= (rnd64()&1)?1:-1;
    long long E=energyOf(x);
    for(int s=0;s<sweeps;s++){
        double T = T0*pow(T1/T0, (double)s/(double)(sweeps>1?sweeps-1:1));
        long long Ti = (long long)T;
        for(int k=0;k<N;k++){
            int i = 1+rndint(N);
            long long delta = -4LL*x[i]*(g[i] - (long long)Aat(i-1,i-1)*x[i]);
            if(delta<=Ti){ E+=delta; flip(i); }
        }
        if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); }
    }
}

int main(int argc,char**argv){
    clock_t t0=clock();
    buildA();
    double timelimit = argc>1?atof(argv[1]):30.0;
    if(argc>2) rngs ^= (unsigned long long)atoll(argv[2])*2654435761ULL+12345;
    for(int i=0;i<20;i++) rnd64();
    const char *out = argc>3?argv[3]:"/work/best.txt";
    /* load current best if exists */
    loadSeq(out);
    long long E=energyOf(x);
    printf("loaded E=%lld (direct %lld)\n",E,energyDirect(x));
    bestE=E; memcpy(bestx,x,sizeof(int)*(N+1));
    /* Phase A: a few SA runs */
    int saRuns=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < timelimit*0.35){
        anneal(4000, 900.0, 0.4);
        saRuns++;
    }
    memcpy(x,bestx,sizeof(int)*(N+1)); E=energyOf(x);
    E=greedy1(E); E=greedy2(E);
    if(E<bestE){bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); saveBest(out);}
    printf("after SA(%d runs)+descent: E=%lld  t=%.1f\n",saRuns,E,(double)(clock()-t0)/CLOCKS_PER_SEC);
    fflush(stdout);
    /* Phase B: iterated local search from best */
    long long curE=bestE; memcpy(x,bestx,sizeof(int)*(N+1)); E=energyOf(x);
    int iters=0, sinceImp=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < timelimit){
        /* perturb: flip q random vars */
        int q = 3 + rndint(20);
        for(int k=0;k<q;k++){ int i=1+rndint(N); E+= -4LL*x[i]*(g[i]-(long long)Aat(i-1,i-1)*x[i]); flip(i); }
        E=greedy1(E); E=greedy2(E);
        iters++;
        if(E<=curE){ curE=E; sinceImp=0;
            if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); saveBest(out);
                printf("  new best E=%lld (iter %d, t=%.1f)\n",E,iters,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout);}
        } else {
            sinceImp++;
            /* revert to best */
            memcpy(x,bestx,sizeof(int)*(N+1)); E=energyOf(x); curE=E;
        }
    }
    printf("final bestE=%lld direct=%lld iters=%d time=%.1f\n",bestE,energyDirect(bestx),iters,(double)(clock()-t0)/CLOCKS_PER_SEC);
    saveBest(out);
    return 0;
}
