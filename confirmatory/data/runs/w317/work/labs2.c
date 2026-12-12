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
static long long itersTotal=0;

static inline double rnd01(void){ return (double)rand()/((double)RAND_MAX+1.0); }
static inline int rndi(int m){ return (int)(rnd01()*m); }
static double cpu_now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static void save_best(const char*out){
    FILE *f=fopen(out,"w");
    for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void recompute(void){
    E=0;
    for(int k=1;k<n;k++){ int s=0; for(int i=0;i+k<n;i++) s+=a[i]*a[i+k]; c[k]=s; E+=(long long)s*s; }
}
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

/* tabu run: maxIter iterations, stops early if no improvement for stallIters (if stallIters>0),
   or past deadline */
static long long tabu_run(long long maxIter, long long stallIters, int t1, int t2, double deadline, int *stopFlag){
    static int dk[MAXN]; static long long delta[MAXN];
    static int tabu[MAXN];
    for(int i=0;i<n;i++) tabu[i]=0;
    long long locBest=E; int locA[MAXN]; memcpy(locA,a,sizeof(int)*n);
    long long lastImp=0;
    long long it=0;
    while(it<maxIter){
        if((it&127)==0){ if(cpu_now()>deadline){*stopFlag=1;break;} }
        for(int j=0;j<n;j++){ delta[j]=flipdelta(j,dk); }
        int bj=-1; long long bd=0;
        for(int j=0;j<n;j++){
            if(!( (tabu[j]<=it) || (E+delta[j]<bestE) )) continue;
            if(bj<0 || delta[j]<bd){ bd=delta[j]; bj=j; }
        }
        if(bj<0) bj=rndi(n);
        flipdelta(bj,dk); apply_flip(bj,dk);
        tabu[bj] = it + t1 + rndi(t2);
        it++;
        if(E<locBest){ locBest=E; memcpy(locA,a,sizeof(int)*n); lastImp=it;
            if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(int)*n); save_best("/work/best.txt"); }
        }
        if(stallIters>0 && it-lastImp>stallIters) break;
    }
    itersTotal+=it;
    memcpy(a,locA,sizeof(int)*n); recompute();
    return locBest;
}

int main(int argc,char**argv){
    n=178;
    double tlimit = argc>1? atof(argv[1]) : 10.0;
    int mode = argc>2? atoi(argv[2]) : 0;
    unsigned seed = argc>3? (unsigned)atoi(argv[3]) : 12345u;
    int p1 = argc>4? atoi(argv[4]) : 10;
    int p2 = argc>5? atoi(argv[5]) : 10;
    int popsize = argc>6? atoi(argv[6]) : 20;
    long long stall = argc>7? atoll(argv[7]) : 2000;
    srand(seed);
    double t0=cpu_now();
    bestE = (long long)1<<62;
    for(int i=0;i<n;i++) a[i]=(rand()&1)?1:-1;
    recompute();
    bestE=E; memcpy(bestA,a,sizeof(int)*n); save_best("/work/best.txt");
    int stop=0;

    if(mode==0){ /* pure iterated tabu with random restarts + perturbation of best */
        long long runs=0;
        while(!stop){
            for(int i=0;i<n;i++) a[i]=(rand()&1)?1:-1;
            recompute();
            tabu_run(100000000LL, stall, p1, p2, t0+tlimit, &stop);
            for(int r=0;r<4 && !stop;r++){
                memcpy(a,bestA,sizeof(int)*n); recompute();
                int k=2+rndi(6);
                for(int q=0;q<k;q++){int j=rndi(n); a[j]=-a[j];}
                recompute();
                tabu_run(100000000LL, stall, p1, p2, t0+tlimit, &stop);
            }
            runs++;
        }
        printf("runs=%lld iters=%lld ",runs,itersTotal);
    } else if(mode==1){ /* memetic */
        int P=popsize;
        int (*pop)[MAXN]=malloc(sizeof(int)*MAXN*P);
        long long *pe=malloc(sizeof(long long)*P);
        for(int i=0;i<P;i++){
            for(int j=0;j<n;j++) a[j]=(rand()&1)?1:-1;
            recompute();
            tabu_run(100000000LL, stall, p1, p2, t0+tlimit, &stop);
            memcpy(pop[i],a,sizeof(int)*n); pe[i]=E;
            if(stop) break;
        }
        /* sort ascending */
        for(int i=0;i<P;i++)for(int j=i+1;j<P;j++) if(pe[j]<pe[i]){long long t=pe[i];pe[i]=pe[j];pe[j]=t; for(int q=0;q<n;q++){int x=pop[i][q];pop[i][q]=pop[j][q];pop[j][q]=x;}}
        while(!stop){
            int i1=rndi(P), i2=rndi(P); if(pe[i2]<pe[i1]) i1=i2;
            int i3=rndi(P), i4=rndi(P); if(pe[i4]<pe[i3]) i3=i4;
            /* uniform crossover */
            for(int j=0;j<n;j++){
                if(pop[i1][j]==pop[i3][j]) a[j]=pop[i1][j];
                else a[j]=(rand()&1)?1:-1;
            }
            /* mutation: flip a few */
            if(rnd01()<0.5){ int m=1+rndi(4); for(int q=0;q<m;q++){int j=rndi(n); a[j]=-a[j];} }
            recompute();
            tabu_run(100000000LL, stall, p1, p2, t0+tlimit, &stop);
            if(E<pe[P-1]){
                memcpy(pop[P-1],a,sizeof(int)*n); pe[P-1]=E;
                for(int i=P-1;i>0 && pe[i]<pe[i-1];i--){long long t=pe[i];pe[i]=pe[i-1];pe[i-1]=t; for(int q=0;q<n;q++){int x=pop[i][q];pop[i][q]=pop[i-1][q];pop[i-1][q]=x;}}
            }
        }
        printf("popbest=%lld ",pe[0]);
    }
    printf("bestE=%lld score=%lld iters=%lld time=%.1f\n",bestE,15842000000LL/bestE,itersTotal,cpu_now()-t0);
    memcpy(a,bestA,sizeof(int)*n); recompute(); save_best("/work/best.txt");
    return 0;
}
