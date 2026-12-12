#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 200
static int n;
static int a[MAXN];
static int c[MAXN];
static long long E;
static int bestA[MAXN];
static long long bestE;
static const char *outfile = "/work/best.txt";

static inline double rnd01(void){ return (double)rand()/((double)RAND_MAX+1.0); }
static inline int rndi(int m){ return (int)(rnd01()*m); }

static void save_best(void){
    FILE *f=fopen(outfile,"w");
    for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}

static void recompute(void){
    E=0;
    for(int k=1;k<n;k++){ int s=0; for(int i=0;i+k<n;i++) s+=a[i]*a[i+k]; c[k]=s; E+=(long long)s*s; }
}

/* delta energy for flipping j ; also fills dk[] */
static inline long long flipdelta(int j, int *dk){
    int aj=a[j];
    long long s=0;
    for(int k=1;k<n;k++){
        int x=0;
        if(j+k<n) x+=a[j+k];
        if(j-k>=0) x+=a[j-k];
        int d = -2*aj*x;
        dk[k]=d;
        s += 2*(long long)c[k]*d + (long long)d*d;
    }
    return s;
}
static inline void apply_flip(int j, int *dk){
    for(int k=1;k<n;k++) c[k]+=dk[k];
    a[j]=-a[j];
    E=0; for(int k=1;k<n;k++) E+=(long long)c[k]*c[k];
}

static double cpu_now(void){ return (double)clock()/CLOCKS_PER_SEC; }

/* ---------- tabu search from current state; returns best E found ---------- */
static long long tabu_run(long long maxIter, int tenureBase, int tenureRange, double deadline, int *stopFlag){
    static int dk[MAXN]; static long long delta[MAXN];
    int tabu[MAXN];
    for(int i=0;i<n;i++) tabu[i]=0;
    long long locBest=E; int locA[MAXN]; memcpy(locA,a,sizeof(int)*n);
    long long it=0;
    while(it<maxIter){
        if((it&255)==0){ if(cpu_now()>deadline){*stopFlag=1;break;} }
        /* compute deltas */
        for(int j=0;j<n;j++){ delta[j]=flipdelta(j,dk); }
        int bj=-1; long long bd=0;
        for(int j=0;j<n;j++){
            int allowed = (tabu[j]<=it) || (E+delta[j]<bestE);
            if(!allowed) continue;
            if(bj<0 || delta[j]<bd){ bd=delta[j]; bj=j; }
        }
        if(bj<0){ bj=rndi(n); }
        flipdelta(bj,dk); apply_flip(bj,dk);
        tabu[bj] = it + tenureBase + rndi(tenureRange);
        it++;
        if(E<locBest){ locBest=E; memcpy(locA,a,sizeof(int)*n);
            if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(int)*n); save_best();
                fprintf(stderr,"[%.1fs] new best E=%lld score=%lld\n",cpu_now(),bestE,15842000000LL/bestE); }
        }
    }
    memcpy(a,locA,sizeof(int)*n); recompute();
    return locBest;
}

int main(int argc,char**argv){
    n=178;
    double tlimit = argc>1? atof(argv[1]) : 10.0;
    int mode = argc>2? atoi(argv[2]) : 0;
    unsigned seed = argc>3? (unsigned)atoi(argv[3]) : 12345u;
    srand(seed);
    double t0=cpu_now();
    bestE = (long long)1<<62;
    /* random init */
    for(int i=0;i<n;i++) a[i] = (rand()&1)?1:-1;
    recompute();
    if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(int)*n);save_best();}
    int stop=0;
    long long runs=0;
    if(mode==0){
        /* iterated tabu search with restarts and perturbations */
        while(!stop){
            /* random restart */
            for(int i=0;i<n;i++) a[i] = (rand()&1)?1:-1;
            recompute();
            int tenureBase = 5 + rndi(20);
            int tenureRange = 5 + rndi(20);
            tabu_run(2000000, tenureBase, tenureRange, t0+tlimit, &stop);
            /* perturb from global best and re-run */
            for(int r=0;r<3 && !stop;r++){
                memcpy(a,bestA,sizeof(int)*n); recompute();
                int k = 2 + rndi(8);
                for(int q=0;q<k;q++){ int j=rndi(n); a[j]=-a[j]; }
                recompute();
                tabu_run(2000000, tenureBase, tenureRange, t0+tlimit, &stop);
            }
            runs++;
        }
    } else if(mode==1){
        /* simulated annealing */
        double T0 = argc>4? atof(argv[4]) : 6.0;
        double alpha = argc>5? atof(argv[5]) : 0.99999;
        static int dk[MAXN];
        while(!stop){
            for(int i=0;i<n;i++) a[i]=(rand()&1)?1:-1;
            recompute();
            double T=T0;
            long long iter=0;
            while(T>0.05){
                for(int s=0;s<2000;s++){
                    int j=rndi(n);
                    long long d=flipdelta(j,dk);
                    if(d<=0 || rnd01()<exp(-(double)d/T)) { apply_flip(j,dk);
                        if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(int)*n);save_best();
                            fprintf(stderr,"[%.1fs] new best E=%lld\n",cpu_now(),bestE);}
                    }
                }
                iter+=2000;
                T*=pow(alpha,2000);
                if((iter&65535)==0){ if(cpu_now()>t0+tlimit){stop=1;break;} }
                if(cpu_now()>t0+tlimit){stop=1;break;}
            }
            runs++;
        }
    }
    printf("bestE=%lld score=%lld runs=%lld\n",bestE,15842000000LL/bestE,runs);
    memcpy(a,bestA,sizeof(int)*n); recompute(); save_best();
    return 0;
}
