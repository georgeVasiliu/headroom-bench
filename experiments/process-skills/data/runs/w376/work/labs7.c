// LABS n=178 : memetic algorithm (population + uniform crossover + tabu refinement)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 178
#define OFF N
#define MAXPOP 64
static int8_t a[3*N+8];
static int C[N];
static int R[2*N+2];
static int P[N+1];
static int newP[N+1];
static int tabu[N+1];
static int8_t bestSeq[N+1];
static int bestE = INT_MAX;
static int curE;

typedef struct { int8_t a[3*N+8]; int E; } Ind;
static Ind pop[MAXPOP];
static int popSize = 16;
static const char *outfile = "/work/best_seq.txt";

static void initState(void){
    memset(C,0,sizeof(C)); memset(R,0,sizeof(R));
    for (int k=1;k<N;k++){ int s=0; for(int i=1;i+k<=N;i++) s+=a[OFF+i]*a[OFF+i+k]; C[k]=s; }
    for (int K=2;K<=2*N;K++){ int s=0; for(int m=1;m<=N;m++){ int j=K-m; if(j>=1&&j<=N) s+=a[OFF+m]*a[OFF+j]; } R[K]=s; }
    for (int j=1;j<=N;j++){ int s=0; for(int k=1;k<N;k++) s+=C[k]*(a[OFF+j+k]+a[OFF+j-k]); P[j]=s; }
    int e=0; for (int k=1;k<N;k++) e+=C[k]*C[k];
    curE=e;
}
static inline int dE(int j){ return -4*a[OFF+j]*P[j] + 4*(N + R[2*j] - 2); }

static inline void applyFlip(int j){
    const int aj = a[OFF+j];
    const int nj2 = -2*aj;
    const int8_t *pa = a + OFF + j;
    int newPj = P[j] - 2*aj*N - 2*aj*R[2*j] + 4*aj;
    for (int k=1;k<N;k++){
        int s = pa[k] + pa[-k];
        int Cold = C[k];
        C[k] = Cold + nj2*s;
        int base = 4*s - 4*aj*Cold;
        int jp = j+k, jm = j-k;
        if (jp<=N){ newP[jp] = P[jp] + base - 2*aj*R[2*j+k] + 4*a[OFF+jp]; R[2*j+k] += -4*aj*pa[k]; }
        if (jm>=1){ newP[jm] = P[jm] + base - 2*aj*R[2*j-k] + 4*a[OFF+jm]; R[2*j-k] += -4*aj*pa[-k]; }
    }
    newP[j] = newPj;
    a[OFF+j] = (int8_t)(-aj);
    memcpy(P,newP,sizeof(int)*(N+1));
}

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static double now(clock_t t0){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }

static void writeBest(void){
    FILE *f=fopen(outfile,"w");
    if(!f) return;
    for(int i=1;i<=N;i++) fputc(bestSeq[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}

// tabu refinement; returns best energy reached; leaves state at run-best
static int refine(long long L, int tmin, int tmax){
    for (int j=0;j<=N;j++) tabu[j]=0;
    int runE = curE; int runSeqOK=1;
    int8_t runSeq[N+1]; memcpy(runSeq,a+OFF,N+1);
    long long iter=0;
    while (iter<L){
        int bj=-1,bd=INT_MAX;
        for (int j=1;j<=N;j++){
            int d=dE(j);
            if (tabu[j]>(int)iter && curE+d>=bestE) continue;
            if (d<bd){ bd=d; bj=j; }
        }
        if (bj<0){ bj=1+(int)(rnd()%N); bd=dE(bj); }
        applyFlip(bj); curE+=bd; iter++;
        tabu[bj]=(int)(iter+tmin+(int)(rnd()%(unsigned)(tmax-tmin+1)));
        if (curE<runE){ runE=curE; memcpy(runSeq,a+OFF,N+1); runSeqOK=1;
            if (curE<bestE){ bestE=curE; memcpy(bestSeq,a+OFF,N+1); writeBest(); } }
    }
    if (runSeqOK){ memcpy(a+OFF,runSeq,N+1); initState(); }
    return runE;
}

int main(int argc, char **argv){
    double tl = argc>1 ? atof(argv[1]) : 10.0;
    rs        = argc>2 ? strtoull(argv[2],0,10) : 1;
    rs = rs*6364136223846793005ULL+1442695040888963407ULL; if(!rs) rs=7;
    long long L = argc>3 ? atoll(argv[3]) : 20000;
    int tmin    = argc>4 ? atoi(argv[4]) : 8;
    int tmax    = argc>5 ? atoi(argv[5]) : 24;
    popSize     = argc>6 ? atoi(argv[6]) : 16;
    if (popSize<2) popSize=2; if (popSize>MAXPOP) popSize=MAXPOP;
    if (argc>7) outfile = argv[7];
    int tour    = argc>8 ? atoi(argv[8]) : 3;
    clock_t t0=clock();
    long long children=0, iters=0;

    // init population
    for (int i=0;i<popSize;i++){
        for (int j=1;j<=N;j++) a[OFF+j]=(rnd()&1)?1:-1;
        initState();
        int e = refine(L, tmin, tmax);
        pop[i].E = e; memcpy(pop[i].a+OFF,a+OFF,N+1);
    }
    if (bestE==INT_MAX){ // ensure best set
        int bi=0; for(int i=1;i<popSize;i++) if(pop[i].E<pop[bi].E) bi=i;
        bestE=pop[bi].E; memcpy(bestSeq,pop[bi].a+OFF,N+1); writeBest();
    }
    while (now(t0)<tl){
        // tournament select two distinct parents
        int p1=0,p2=0;
        for (int t=0;t<tour;t++){ int c=(int)(rnd()%popSize); if (pop[c].E<pop[p1].E) p1=c; }
        do { p2=(int)(rnd()%popSize); } while (p2==p1);
        for (int t=0;t<tour;t++){ int c=(int)(rnd()%popSize); if (pop[c].E<pop[p2].E) p2=c; }
        if (p1==p2) p2=(p1+1)%popSize;
        // child
        int mode = (int)(rnd()%10);
        if (mode<8){ // uniform crossover
            for (int j=1;j<=N;j++) a[OFF+j] = (rnd()&1)? pop[p1].a[OFF+j] : pop[p2].a[OFF+j];
        } else { // mutation of a single parent
            memcpy(a+OFF,pop[p1].a+OFF,N+1);
            int k=1+(int)(rnd()%(unsigned)(N/4));
            for (int t=0;t<k;t++) a[OFF+(1+(int)(rnd()%N))] *= -1;
        }
        initState();
        int e = refine(L, tmin, tmax);
        children++; iters += L;
        // replace worst if better
        int worst=0; for (int i=1;i<popSize;i++) if (pop[i].E>pop[worst].E) worst=i;
        if (e < pop[worst].E){ pop[worst].E=e; memcpy(pop[worst].a+OFF,a+OFF,N+1); }
        // stagnation: if population converges, restart worst randomly
        if ((children & 63)==0){
            int best=0; for (int i=1;i<popSize;i++) if (pop[i].E<pop[best].E) best=i;
            if (pop[best].E < bestE){ bestE=pop[best].E; memcpy(bestSeq,pop[best].a+OFF,N+1); writeBest(); }
            if (now(t0)>=tl) break;
        }
    }
    printf("bestE=%d children=%lld iters=%lld\n",bestE,children,iters);
    return 0;
}
