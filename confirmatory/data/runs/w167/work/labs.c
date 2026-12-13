#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>

#define N 178
#define MAXEXT (4*N+10)

static int a[N], C[N], bestA[N];
static int aext[MAXEXT], Cext[N];
static long long bestE;
static uint64_t rngstate;
static clock_t tstart;

static inline uint64_t rnd64(void){
    uint64_t x=rngstate;
    x ^= x<<13; x ^= x>>7; x ^= x<<17;
    rngstate=x; return x;
}
static inline int rndint(int n){ return (int)(rnd64()%(uint64_t)n); }

static void save_best(void){
    FILE *f=fopen("/work/best.txt","w");
    if(!f) return;
    for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
    FILE *g=fopen("/work/bestE.txt","w");
    if(g){ fprintf(g,"%lld\n",bestE); fclose(g); }
}

static long long energy(int *arr){
    long long E=0;
    for(int k=1;k<N;k++){
        int c=0;
        for(int i=0;i+k<N;i++) c += arr[i]*arr[i+k];
        E += (long long)c*c;
    }
    return E;
}

static void setup_ext(void){
    for(int i=0;i<MAXEXT;i++) aext[i]=0;
    for(int i=0;i<N;i++) aext[i+2*N]=a[i];
}

static void compute_C(void){
    for(int k=1;k<N;k++){
        int c=0;
        for(int i=0;i+k<N;i++) c += a[i]*a[i+k];
        C[k]=c;
    }
}

static void print_seq(const char* tag){
    printf("%s E=%lld : ",tag,bestE);
    for(int i=0;i<N;i++) putchar(bestA[i]>0?'+':'-');
    putchar('\n');
}

int main(int argc,char**argv){
    double timelimit = argc>1 ? atof(argv[1]) : 30.0;
    int mode = argc>2 ? atoi(argv[2]) : 0; // 0 tabu, 1 iterated local search
    rngstate = argc>3 ? strtoull(argv[3],0,10) : 123456789ULL;
    if(rngstate==0) rngstate=88172645463325252ULL;
    tstart=clock();
    bestE=1000000000000LL;

    // initial all random
    for(int i=0;i<N;i++) a[i]=(rnd64()&1)?1:-1;
    compute_C();
    long long E=energy(a);
    memcpy(bestA,a,sizeof(a)); bestE=E; save_best();

    int restart=0;
    while((double)(clock()-tstart)/CLOCKS_PER_SEC < timelimit){
        restart++;
        // initialize sequence: random, or perturb best sometimes
        if(restart==1 || (rnd64()%4)!=0){
            for(int i=0;i<N;i++) a[i]=(rnd64()&1)?1:-1;
        } else {
            memcpy(a,bestA,sizeof(a));
            int np=2+rndint(8);
            for(int p=0;p<np;p++){ int j=rndint(N); a[j]=-a[j]; }
        }
        compute_C();
        E=energy(a);
        if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); save_best(); }

        if(mode==0){
            int tabu[N];
            for(int i=0;i<N;i++) tabu[i]=0;
            long long last_improve=0;
            int tenure_base = 6 + rndint(10);
            for(long long iter=1; ; iter++){
                if((iter&1023)==0 && (double)(clock()-tstart)/CLOCKS_PER_SEC >= timelimit) break;
                setup_ext();
                long long bestval=0; int bestj=-1;
                // evaluate all flips
                for(int j=0;j<N;j++){
                    int aj=a[j];
                    long long dE=0;
                    // aext index j+2N; neighbors j+2N+k, j+2N-k
                    int base=j+2*N;
                    for(int k=1;k<N;k++){
                        int t = aext[base+k] + aext[base-k];
                        int dC = -2*aj*t;
                        dE += 2LL*C[k]*dC + (long long)dC*dC;
                    }
                    long long val = E + dE;
                    int isTabu = (tabu[j] > iter);
                    if(isTabu && val >= bestE) continue;
                    if(bestj<0 || val < bestval){
                        bestval=val; bestj=j;
                    }
                }
                if(bestj<0){
                    // all tabu: choose random
                    bestj=rndint(N);
                }
                int j=bestj;
                int aj=a[j];
                int base=j+2*N;
                // apply: update C and a
                for(int k=1;k<N;k++){
                    int t = aext[base+k] + aext[base-k];
                    int dC = -2*aj*t;
                    C[k]+=dC;
                }
                E=bestval;
                a[j]=-a[j];
                tabu[j]=iter + tenure_base + rndint(5);
                if(E<bestE){
                    bestE=E; memcpy(bestA,a,sizeof(a)); save_best();
                    // print occasionally? no
                }
                if(E < bestval) {}
                if(E <= 0) break;
                if(iter - last_improve > 3000 + 20*N){
                    break;
                }
                // reset last_improve when this run's best improves
                static long long runbest=1000000000000LL;
                if(iter==1) runbest=1000000000000LL;
                if(E<runbest){ runbest=E; last_improve=iter; }
            }
        } else {
            // iterated local search: steepest descent, perturb at local opt
            long long curbest=E;
            for(int step=0; step<100000; step++){
                if((step&255)==0 && (double)(clock()-tstart)/CLOCKS_PER_SEC >= timelimit) break;
                setup_ext();
                long long bestval=E; int bestj=-1;
                for(int j=0;j<N;j++){
                    int aj=a[j]; int base=j+2*N; long long dE=0;
                    for(int k=1;k<N;k++){
                        int t=aext[base+k]+aext[base-k];
                        int dC=-2*aj*t;
                        dE += 2LL*C[k]*dC + (long long)dC*dC;
                    }
                    long long val=E+dE;
                    if(val<bestval){ bestval=val; bestj=j; }
                }
                if(bestj<0){
                    // local optimum: perturb best found in this run
                    if(E<curbest) curbest=E;
                    // start from best global? or perturb current
                    if((rnd64()%2)==0) memcpy(a,bestA,sizeof(a));
                    int np=2+rndint(10);
                    for(int p=0;p<np;p++){ int j=rndint(N); a[j]=-a[j]; }
                    compute_C(); E=energy(a);
                    continue;
                }
                int j=bestj; int aj=a[j]; int base=j+2*N;
                for(int k=1;k<N;k++){
                    int t=aext[base+k]+aext[base-k];
                    C[k]+=-2*aj*t;
                }
                E=bestval; a[j]=-a[j];
                if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); save_best(); }
            }
        }
    }
    print_seq("FINAL");
    printf("time %.2f restarts %d\n",(double)(clock()-tstart)/CLOCKS_PER_SEC,restart);
    return 0;
}
