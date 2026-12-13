// LABS n=178 : iterated tabu search, fused O(n) incremental updates, padded a[]
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 178
#define OFF N
static int8_t a[3*N+8];         // a[OFF+i], i=1..N ; zero elsewhere
static int C[N];                // C[1..N-1]
static int R[2*N+2];            // R[2..2N]
static int P[N+1];              // P[1..N]
static int newP[N+1];
static int tabu[N+1];
static int8_t bestSeq[N+1];
static int bestE = INT_MAX;
static int curE;

typedef struct { int8_t a[3*N+8]; int C[N]; int R[2*N+2]; int P[N+1]; int E; } State;
#define MAXPOP 64
static State eli, runbest, tmp;
static State pop[MAXPOP];
static int popSize = 1;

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

static void saveState(State *s){
    memcpy(s->a,a,sizeof(s->a)); memcpy(s->C,C,sizeof(s->C));
    memcpy(s->R,R,sizeof(s->R)); memcpy(s->P,P,sizeof(s->P)); s->E=curE;
}
static void loadState(const State *s){
    memcpy(a,s->a,sizeof(s->a)); memcpy(C,s->C,sizeof(s->C));
    memcpy(R,s->R,sizeof(s->R)); memcpy(P,s->P,sizeof(s->P)); curE=s->E;
}

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static const char *outfile="/work/best_seq.txt";
static void writeBest(void){
    FILE *f=fopen(outfile,"w");
    if(!f) return;
    for(int i=1;i<=N;i++) fputc(bestSeq[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void noteBest(void){ bestE=curE; memcpy(bestSeq,a+OFF,N+1); writeBest(); }

static double now(clock_t t0){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }

static int verifyState(void){
    static int Cb[N], Rb[2*N+2], Pb[N+1];
    for (int k=1;k<N;k++){ int s=0; for(int i=1;i+k<=N;i++) s+=a[OFF+i]*a[OFF+i+k]; Cb[k]=s; }
    for (int K=2;K<=2*N;K++){ int s=0; for(int m=1;m<=N;m++){ int j=K-m; if(j>=1&&j<=N) s+=a[OFF+m]*a[OFF+j]; } Rb[K]=s; }
    for (int j=1;j<=N;j++){ int s=0; for(int k=1;k<N;k++) s+=Cb[k]*(a[OFF+j+k]+a[OFF+j-k]); Pb[j]=s; }
    int e=0; for (int k=1;k<N;k++) e+=Cb[k]*Cb[k];
    int bad=0;
    for (int k=1;k<N;k++) if (C[k]!=Cb[k]) {bad=1;break;}
    for (int K=2;K<=2*N;K++) if (R[K]!=Rb[K]) {bad=2;break;}
    for (int j=1;j<=N;j++) if (P[j]!=Pb[j]) {bad=3;break;}
    if (e!=curE) bad=4;
    if (bad){ printf("VERIFY FAIL code=%d\n",bad); return 0; }
    return 1;
}

int main(int argc, char **argv){
    double tl = argc>1 ? atof(argv[1]) : 10.0;
    rs        = argc>2 ? strtoull(argv[2],0,10) : 1;
    rs = rs*6364136223846793005ULL+1442695040888963407ULL; if(!rs) rs=7;
    long long L  = argc>3 ? atoll(argv[3]) : 50000;   // tabu iterations per run
    int tmin     = argc>4 ? atoi(argv[4]) : 8;
    int tmax     = argc>5 ? atoi(argv[5]) : 24;
    int kickMax  = argc>6 ? atoi(argv[6]) : 0;        // kick applied to elite at run start
    int thresh   = argc>7 ? atoi(argv[7]) : 0;        // acceptance threshold vs elite
    int chk      = argc>8 ? atoi(argv[8]) : 0;
    popSize      = argc>9 ? atoi(argv[9]) : 1;
    if (popSize<1) popSize=1; if (popSize>MAXPOP) popSize=MAXPOP;
    if (argc>10) outfile = argv[10];
    int stagn   = argc>12 ? atoi(argv[12]) : 0;   // random restart after this many runs w/o improvement
    long long lastImpRun = 0;
    clock_t t0=clock();
    long long total=0, runs=0; int prevBest=INT_MAX;

    // initial solution
    { int nn=0;
      if (argc>11){
        FILE *f=fopen(argv[11],"r");
        if (f){ int c; while((c=fgetc(f))!=EOF && nn<N){ if(c=='+'||c=='-'){ a[OFF+(++nn)]= c=='+'?1:-1; } } fclose(f); }
      }
      if (nn!=N) for (int i=1;i<=N;i++) a[OFF+i]=(rnd()&1)?1:-1;
    }
    initState(); noteBest(); saveState(&eli);

    for (int i=0;i<popSize;i++){ for (int j=1;j<=N;j++) a[OFF+j]=(rnd()&1)?1:-1; initState(); saveState(&pop[i]); if(curE<bestE) noteBest(); }
    if (popSize>1) loadState(&eli); else loadState(&pop[0]);
    while (now(t0) < tl){
        // choose starting point
        if (runs>0){
            if (popSize>1){ loadState(&pop[rnd()%popSize]); }
            if (kickMax>0){
                if (popSize==1) loadState(&eli);
                int k = 1 + (int)(rnd()%(unsigned)kickMax);
                for (int t=0;t<k;t++){ int j=1+(int)(rnd()%N); int d=dE(j); applyFlip(j); curE+=d; }
            } else if (popSize==1) loadState(&eli);
        }
        for (int j=0;j<=N;j++) tabu[j]=0;
        int runBestE = curE; saveState(&runbest);
        long long iter=0;
        while (iter<L){
            if ((iter & 1023)==0 && now(t0)>=tl) break;
            int bj=-1,bd=INT_MAX;
            for (int j=1;j<=N;j++){
                int d=dE(j);
                if (tabu[j]>(int)iter && curE+d>=bestE) continue;
                if (d<bd){ bd=d; bj=j; }
            }
            if (bj<0){ bj=1+(int)(rnd()%N); bd=dE(bj); }
            applyFlip(bj); curE+=bd; iter++; total++;
            tabu[bj]=(int)(iter+tmin+(int)(rnd()%(unsigned)(tmax-tmin+1)));
            if (curE<runBestE){ runBestE=curE; saveState(&runbest); if(curE<bestE) noteBest(); }
            if (chk && (iter & 4095)==0) verifyState();
        }
        runs++;
        if (bestE < prevBest){ prevBest = bestE; lastImpRun = runs; }
        if (stagn>0 && runs-lastImpRun > stagn){
            for (int i=1;i<=N;i++) a[OFF+i]=(rnd()&1)?1:-1;
            initState(); saveState(&eli); if (curE<bestE) noteBest(); lastImpRun=runs;
        }
        // next start: runbest (always) ; eli updated via noteBest
        loadState(&runbest);
        if (curE <= eli.E + thresh) { saveState(&eli); }
        if (popSize>1){
            int worst=0; for (int i=1;i<popSize;i++) if (pop[i].E>pop[worst].E) worst=i;
            if (runbest.E < pop[worst].E) pop[worst]=runbest;
        }
    }
    printf("bestE=%d runs=%lld iters=%lld rate=%.0f/s\n",bestE,runs,total,total/now(t0));
    return 0;
}
