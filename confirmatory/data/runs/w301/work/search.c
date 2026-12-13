#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>

#define N 178
static int a[N];
static int C[N];   /* C[k], k=1..N-1 */
static int D[N];
static long long E;
static long long bestE;
static int besta[N];
static uint64_t rngstate = 88172645463325252ULL;
static inline uint64_t xr(void){
    uint64_t x=rngstate;
    x^=x<<13; x^=x>>7; x^=x<<17;
    rngstate=x; return x;
}
static inline int rndint(int n){ return (int)(xr()%(uint64_t)n); }
static inline double rndd(){ return (xr()>>11)*(1.0/9007199254740992.0); }

static double cpu_now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static void compute_all(void){
    for(int k=1;k<N;k++){
        int c=0;
        for(int i=0;i+k<N;i++) c+=a[i]*a[i+k];
        C[k]=c;
    }
    E=0; for(int k=1;k<N;k++) E+=(long long)C[k]*C[k];
}

static inline int kmax_of(int p){ int r=N-1-p; return p>r?p:r; }

static inline int deltaE(int p){
    int ap=a[p];
    int m1=p, m2=N-1-p;
    int m = m1<m2?m1:m2;
    int de=0;
    for(int k=1;k<=m;k++){
        int s=a[p+k]+a[p-k];
        int d=-2*ap*s;
        D[k]=d;
        de += 2*C[k]*d + d*d;
    }
    if(m1<m2){
        for(int k=m1+1;k<=m2;k++){
            int s=a[p+k];
            int d=-2*ap*s;
            D[k]=d;
            de += 2*C[k]*d + d*d;
        }
    } else {
        for(int k=m2+1;k<=m1;k++){
            int s=a[p-k];
            int d=-2*ap*s;
            D[k]=d;
            de += 2*C[k]*d + d*d;
        }
    }
    return de;
}

static inline void apply_flip(int p,int de){
    int km=kmax_of(p);
    for(int k=1;k<=km;k++) C[k]+=D[k];
    a[p]=-a[p];
    E+=de;
}

static void save_best(const char* fn){
    FILE* f=fopen(fn,"w");
    if(!f) return;
    for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
}

/* steepest descent until local min, returns number of flips */
static int steepest(void){
    int flips=0;
    for(;;){
        int bestp=-1,bestde=0;
        for(int p=0;p<N;p++){
            int de=deltaE(p);
            if(de<bestde){ bestde=de; bestp=p; }
        }
        if(bestp<0) break;
        /* recompute D for bestp */
        int de=deltaE(bestp);
        apply_flip(bestp,de);
        flips++;
        if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); save_best("best.txt"); }
    }
    return flips;
}

int main(int argc,char**argv){
    int mode = argc>1?atoi(argv[1]):0;
    double limit = argc>2?atof(argv[2]):60.0;
    unsigned seed = argc>3?(unsigned)strtoul(argv[3],0,10):12345u;
    rngstate = 88172645463325252ULL ^ ((uint64_t)seed*0x9E3779B97F4A7C15ULL + 1);
    if(rngstate==0) rngstate=1;
    bestE = 1000000000000LL;
    double t0=cpu_now();
    long long iters=0;
    if(mode==0){
        /* iterated local search: random start, steepest, kicks */
        while(cpu_now()-t0 < limit){
            for(int i=0;i<N;i++) a[i]= (xr()&1)?1:-1;
            compute_all();
            steepest();
            while(cpu_now()-t0 < limit){
                /* kick: flip k random bits */
                int kk=2+rndint(5);
                for(int j=0;j<kk;j++){
                    int p=rndint(N);
                    int de=deltaE(p);
                    apply_flip(p,de);
                }
                int nf=steepest();
                iters+=nf;
                if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); save_best("best.txt"); }
                /* occasionally restart */
                if((xr()%1000)==0) break;
            }
        }
    } else if(mode==1){
        /* simulated annealing with restarts */
        while(cpu_now()-t0 < limit){
            for(int i=0;i<N;i++) a[i]= (xr()&1)?1:-1;
            compute_all();
            double T=30.0;
            double alpha=0.9997;
            while(cpu_now()-t0 < limit){
                for(int i=0;i<N;i++){
                    int p=rndint(N);
                    int de=deltaE(p);
                    if(de<=0 || rndd() < exp(-(double)de/T)){
                        apply_flip(p,de);
                        if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); save_best("best.txt"); }
                    }
                    iters++;
                }
                T*=alpha;
                if(T<0.02) T=0.02;
                if((xr()%2000)==0) break;
            }
            steepest();
            if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); save_best("best.txt"); }
        }
    } else if(mode==2){
        /* threshold accepting with restarts */
        while(cpu_now()-t0 < limit){
            for(int i=0;i<N;i++) a[i]= (xr()&1)?1:-1;
            compute_all();
            double th=20.0;
            double alpha=0.9995;
            while(cpu_now()-t0 < limit){
                for(int i=0;i<N;i++){
                    int p=rndint(N);
                    int de=deltaE(p);
                    if(de<= (int)th){
                        apply_flip(p,de);
                        if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); save_best("best.txt"); }
                    }
                    iters++;
                }
                th*=alpha;
                if(th<0.0) th=0.0;
                if((xr()%2000)==0) break;
            }
            steepest();
            if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); save_best("best.txt"); }
        }
    }
    printf("BEST %lld iters %lld\n",bestE,iters);
    return 0;
}
