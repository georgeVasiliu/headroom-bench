#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178

static int a[N];
static int C[N];
static long long E;
static int besta[N];
static long long bestE;
static int tabu[N];
static int d[N];

static unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long xrand(void){
    rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17;
    return rngstate;
}
static inline int rnd(int m){ return (int)(xrand() % (unsigned)m); }

static void compute_all(void){
    int i,k;
    E = 0;
    for(k=1;k<N;k++){
        int c=0;
        for(i=0;i+k<N;i++) c += a[i]*a[i+k];
        C[k]=c; E += (long long)c*c;
    }
}

static long long eval_single(int j){
    long long delta=0;
    int aj=a[j];
    for(int k=1;k<N;k++){
        int t=0;
        if(j-k>=0) t+=a[j-k];
        if(j+k<N) t+=a[j+k];
        int dk = -2*aj*t;
        d[k]=dk;
        delta += 2LL*C[k]*dk + (long long)dk*dk;
    }
    return delta;
}
static void apply_single(int j,long long delta){
    a[j]=-a[j];
    for(int k=1;k<N;k++) C[k]+=d[k];
    E+=delta;
}

/* pair flip: flip a[i] and a[j], j = N-1-i (skew-symmetric move) */
static long long eval_pair(int i,int j){
    long long delta=0;
    int ai=a[i], aj=a[j];
    int dd=j-i;
    for(int k=1;k<N;k++){
        int A=0,B=0;
        if(i-k>=0)A+=a[i-k];
        if(i+k<N)A+=a[i+k];
        if(j-k>=0)B+=a[j-k];
        if(j+k<N)B+=a[j+k];
        int dk=-2*ai*A-2*aj*B;
        if(k==dd) dk += 4*ai*aj;
        d[k]=dk;
        delta += 2LL*C[k]*dk+(long long)dk*dk;
    }
    return delta;
}
static void apply_pair(int i,int j,long long delta){
    a[i]=-a[i]; a[j]=-a[j];
    for(int k=1;k<N;k++) C[k]+=d[k];
    E+=delta;
}

static void save_best(const char *fn){
    FILE *f=fopen(fn,"w");
    if(!f) return;
    for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
}

static void init_general(int mode){
    /* mode 0: random; mode 1: skew-symmetric random; mode 2: from besta */
    if(mode==2){ memcpy(a,besta,sizeof(a)); return; }
    for(int i=0;i<N;i++) a[i] = (rnd(2)?1:-1);
    if(mode==1){
        for(int i=0;i<N/2;i++){
            int b=(rnd(2)?1:-1);
            a[i]=b;
            a[N-1-i]= ((i&1)? -b : b);
        }
    }
}

int main(int argc,char**argv){
    int mode = argc>1? atoi(argv[1]) : 0;      /* 0 general, 1 skew */
    double tlimit = argc>2? atof(argv[2]) : 60.0;
    const char *outfn = argc>3? argv[3] : "best.txt";
    rngstate ^= (unsigned long long)(argc>4?atoi(argv[4]):12345)*0x9E3779B97F4A7C15ULL;
    if(rngstate==0) rngstate=123456789ULL;

    clock_t t0=clock();
    bestE = 1LL<<60;

    int nvar = (mode==1)? N/2 : N;
    long long iter_total=0;

    while(1){
        double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el > tlimit) break;
        init_general(mode==1?1:0);
        compute_all();
        if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); save_best(outfn); }
        for(int i=0;i<N;i++) tabu[i]=0;

        long long iter=0;
        long long lastimp=0;
        int maxstall = 20000 + 200*nvar;
        while(1){
            iter++;
            if((iter&1023)==0){
                double el2 = (double)(clock()-t0)/CLOCKS_PER_SEC;
                if(el2 > tlimit) { 
                    if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_best(outfn);}
                    break;
                }
            }
            long long bestdelta = (1LL<<62);
            int bestidx=-1;
            int ties=0;
            for(int v=0; v<nvar; v++){
                long long dl;
                if(mode==1) dl = eval_pair(v, N-1-v);
                else dl = eval_single(v);
                int isTabu = (tabu[v] > iter);
                if(isTabu && !(E+dl < bestE)) continue;
                if(dl < bestdelta){ bestdelta=dl; bestidx=v; ties=1; }
                else if(dl==bestdelta){ ties++; if(rnd(ties)==0) bestidx=v; }
            }
            if(bestidx<0){ /* all tabu: pick random */
                bestidx = rnd(nvar);
                if(mode==1) bestdelta = eval_pair(bestidx, N-1-bestidx);
                else bestdelta = eval_single(bestidx);
            } else {
                /* recompute d[] for chosen move */
                if(mode==1) eval_pair(bestidx, N-1-bestidx);
                else eval_single(bestidx);
            }
            if(mode==1) apply_pair(bestidx, N-1-bestidx, bestdelta);
            else apply_single(bestidx, bestdelta);
            int tenure = 5 + rnd(nvar/4 + 5);
            tabu[bestidx] = (int)(iter + tenure);
            if(E < bestE){
                bestE=E; memcpy(besta,a,sizeof(a)); save_best(outfn);
                lastimp=iter;
            }
            if(iter - lastimp > maxstall) break;
        }
        iter_total += iter;
        {
            double el2 = (double)(clock()-t0)/CLOCKS_PER_SEC;
            if(el2 > tlimit) break;
        }
    }
    fprintf(stderr,"mode=%d bestE=%lld iters=%lld\n",mode,bestE,iter_total);
    printf("BEST %lld\n", bestE);
    return 0;
}
