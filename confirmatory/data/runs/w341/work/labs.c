#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int a[N];
static int C[N];
static long long E;

static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rint_(int m){ return (int)(rnd()%(unsigned)m); }

static long long energy(){
    long long e=0; int k,i;
    for(k=1;k<N;k++){ int c=0; for(i=0;i<N-k;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c; }
    return e;
}
static inline long long deltaE(int j){
    long long d=0; int k;
    int aj=a[j];
    for(k=1;k<N;k++){
        int s=0;
        if(j+k<N) s+=a[j+k];
        if(j-k>=0) s+=a[j-k];
        d += (-4*aj*s)*C[k] + 4*s*s;
    }
    return d;
}
static inline void applyFlip(int j){
    int k; int aj=a[j];
    for(k=1;k<N;k++){
        int s=0;
        if(j+k<N) s+=a[j+k];
        if(j-k>=0) s+=a[j-k];
        C[k] += -2*aj*s;
    }
    a[j]=-aj;
}
int main(int argc,char**argv){
    double tl = argc>1? atof(argv[1]) : 20.0;
    rs = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
    if(!rs) rs=12345;
    clock_t t0=clock();
    int bestE=1<<30; int bestA[N];
    long long iters=0, runs=0;
    while(1){
        if(((iters&1023)==0) && ((double)(clock()-t0)/CLOCKS_PER_SEC > tl)) break;
        // random start
        int i; for(i=0;i<N;i++) a[i] = (rnd()&1)?1:-1;
        E = energy();
        int tabu[N]; for(i=0;i<N;i++) tabu[i]=0;
        long long it=0;
        int runBest=E; int runBestA[N]; memcpy(runBestA,a,sizeof(a));
        int stall=0;
        while(stall<2000){
            // pick best move
            long long bd=0; int bj=-1; long long tie=0;
            for(i=0;i<N;i++){
                long long d=deltaE(i);
                if(tabu[i]>it && E+d>=bestE) continue;
                if(bj<0 || d<bd || (d==bd && (rnd()&1))){ if(bj<0||d<bd){bd=d;bj=i;tie=1;} else bj=i; }
            }
            if(bj<0){ // all tabu: pick random
                bj=rint_(N); bd=deltaE(bj);
            }
            applyFlip(bj);
            E+=bd;
            tabu[bj] = it + 8 + rint_(12);
            it++; iters++;
            if(E<runBest){ runBest=E; memcpy(runBestA,a,sizeof(a)); stall=0; } else stall++;
            if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); 
                printf("E=%d iter=%lld run=%lld\n",bestE,iters,runs); fflush(stdout);
                FILE*f=fopen("best.txt","w"); for(i=0;i<N;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
            }
        }
        runs++;
    }
    printf("final best E=%d iters=%lld runs=%lld\n",bestE,iters,runs);
    return 0;
}
