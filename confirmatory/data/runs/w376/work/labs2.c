// LABS n=178 : iterated tabu search with O(n) incremental energy-gradient updates
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 178
static int8_t a[N+2];       // a[1..N], a[0]=a[N+1]=0
static int C[N];            // C[1..N-1]
static int R[2*N+2];        // R[2..2N]
static int P[N+1];          // P[1..N]
static int newP[N+1];
static int tabu[N+1];
static int8_t bestSeq[N+1];
static int bestE = INT_MAX;
static int curE;

static inline int A(int i){ return (i>=1 && i<=N) ? a[i] : 0; }

static void initState(void){
    memset(C,0,sizeof(C)); memset(R,0,sizeof(R)); memset(P,0,sizeof(P));
    for (int k=1;k<N;k++){ int s=0; for(int i=1;i+k<=N;i++) s+=a[i]*a[i+k]; C[k]=s; }
    for (int K=2;K<=2*N;K++){ int s=0; for(int m=1;m<=N;m++){ int j=K-m; if(j>=1&&j<=N) s+=a[m]*a[j]; } R[K]=s; }
    for (int j=1;j<=N;j++){ int s=0; for(int k=1;k<N;k++) s+=C[k]*(A(j+k)+A(j-k)); P[j]=s; }
    int e=0; for (int k=1;k<N;k++) e+=C[k]*C[k];
    curE=e;
    if (e<bestE){ bestE=e; memcpy(bestSeq,a,N+1); }
}

static inline int dE(int j){
    return -4*a[j]*P[j] + 4*(N + R[2*j] - 2);
}

static inline void applyFlip(int j){
    int aj = a[j];
    // new P values using old C,R,a
    for (int jj=1; jj<=N; jj++){
        if (jj==j){ newP[jj] = P[jj] - 2*aj*N - 2*aj*R[2*j] + 4*aj; continue; }
        int k = jj>j ? jj-j : j-jj;
        int dk = -2*aj*(A(j+k)+A(j-k));
        newP[jj] = P[jj] - 4*aj*C[k] - 2*aj*R[j+jj] + 4*a[jj] - 2*aj*dk;
    }
    for (int k=1;k<N;k++) C[k] += -2*aj*(A(j+k)+A(j-k));
    for (int m=1;m<=N;m++){ int K=j+m; if (K!=2*j) R[K] += -4*aj*a[m]; }
    a[j] = (int8_t)(-aj);
    memcpy(P,newP,sizeof(int)*(N+1));
}

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void saveBest(void){
    FILE *f = fopen("/work/best_seq.txt","w");
    if(!f) return;
    for (int i=1;i<=N;i++) fputc(bestSeq[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
}

int main(int argc, char **argv){
    double tl   = argc>1 ? atof(argv[1]) : 10.0;
    rs          = argc>2 ? strtoull(argv[2],0,10) : 12345;
    rs = rs*6364136223846793005ULL + 1442695040888963407ULL;
    int tmin    = argc>3 ? atoi(argv[3]) : 8;
    int tmax    = argc>4 ? atoi(argv[4]) : 24;
    long long runIters = argc>5 ? atoll(argv[5]) : 200000;
    int kickMax = argc>6 ? atoi(argv[6]) : 20;
    clock_t t0 = clock();
    long long totalIter = 0; long long restarts = 0;

    // optional seed from file
    if (argc>7){
        FILE *f=fopen(argv[7],"r");
        if(f){ int n=0,c; while((c=fgetc(f))!=EOF && n<N){ if(c=='+'||c=='-'){ a[++n] = c=='+'?1:-1; } } fclose(f);
            if(n==N){ initState(); saveBest(); } }
    }

    while ((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
        if (restarts==0 && bestE==INT_MAX){
            for (int i=1;i<=N;i++) a[i] = (rnd()&1)?1:-1;
        } else {
            memcpy(a,bestSeq,N+1);
            int k = 1 + (int)(rnd() % (unsigned)kickMax);
            for (int t=0;t<k;t++) a[1 + (int)(rnd()%N)] *= -1;
        }
        initState();
        for (int j=0;j<=N;j++) tabu[j]=0;
        long long iter=0; long long lastImp=0;
        int runBest = curE;
        while (iter < runIters){
            int bj = -1, bd = INT_MAX;
            for (int j=1;j<=N;j++){
                int d = dE(j);
                if (tabu[j] > iter && curE + d >= bestE) continue;
                if (d < bd){ bd = d; bj = j; }
            }
            if (bj < 0){ bj = 1 + (int)(rnd()%N); bd = dE(bj); }
            applyFlip(bj);
            curE += bd;
            iter++;
            tabu[bj] = (int)(iter + tmin + (int)(rnd()%(unsigned)(tmax-tmin+1)));
            if (curE < bestE){
                bestE = curE; memcpy(bestSeq,a,N+1); saveBest(); lastImp = iter;
            }
            if (curE < runBest) runBest = curE;
            if ((iter & 4095)==0){
                if ((double)(clock()-t0)/CLOCKS_PER_SEC > tl) break;
                int e=0; for (int k=1;k<N;k++) e+=C[k]*C[k];
                if (e != curE){ fprintf(stderr,"energy drift at iter %lld: %d vs %d\n",iter,e,curE); curE=e; }
            }
        }
        totalIter += iter;
        restarts++;
    }
    printf("bestE=%d restarts=%lld iters=%lld rate=%.0f/s\n", bestE, restarts, totalIter,
           totalIter/((double)(clock()-t0)/CLOCKS_PER_SEC));
    saveBest();
    return 0;
}
