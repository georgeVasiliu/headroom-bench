#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>

#define N 178

static int a[N];
static int C[N];      /* C[k] = sum_i a[i]*a[i+k], k=1..N-1 */
static int E;         /* sum C[k]^2 */
static unsigned long long rs;

static inline unsigned long long xr(void){
    unsigned long long x = rs;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rs = x;
    return x * 2685821657736338717ULL;
}
static inline double rnd01(void){ return (double)(xr() >> 11) * (1.0/9007199254740992.0); }
static inline int rndint(int n){ return (int)((xr() >> 33) % (unsigned)n); }

static inline void recompute(void){
    for(int k=1;k<N;k++){
        int s=0;
        for(int i=0;i+k<N;i++) s += a[i]*a[i+k];
        C[k]=s;
    }
    int e=0;
    for(int k=1;k<N;k++) e += C[k]*C[k];
    E=e;
}

/* change in E if a[j] is flipped; dc_k = -2*a[j]*(a[j+k]+a[j-k]) */
static inline int deltaE(int j){
    const int aj = a[j];
    int d = 0;
    const int m = N-1-j;
    const int mn = (m<j)?m:j;
    for(int k=1;k<=mn;k++){
        int s = a[j+k]+a[j-k];
        d += 4*(s*s - aj*C[k]*s);
    }
    for(int k=mn+1;k<=m;k++){
        int s = a[j+k];
        d += 4*(1 - aj*C[k]*s);
    }
    for(int k=mn+1;k<=j;k++){
        int s = a[j-k];
        d += 4*(1 - aj*C[k]*s);
    }
    return d;
}

static inline void applyFlip(int j){
    const int aj = a[j];
    const int m = N-1-j;
    const int mn = (m<j)?m:j;
    for(int k=1;k<=mn;k++) C[k] += -2*aj*(a[j+k]+a[j-k]);
    for(int k=mn+1;k<=m;k++) C[k] += -2*aj*a[j+k];
    for(int k=mn+1;k<=j;k++) C[k] += -2*aj*a[j-k];
    a[j] = -aj;
}

static int gbestE;
static int bestA[N];

static void saveBest(const char *path){
    FILE *f=fopen(path,"w");
    if(!f) return;
    for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
}

static double now(void){
    struct timespec ts;
    clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&ts);
    return ts.tv_sec + 1e-9*ts.tv_nsec;
}

static void randomInit(void){
    for(int i=0;i<N;i++) a[i] = (xr()&1)?1:-1;
}

static void perturbFrom(int *src,int strength){
    memcpy(a,src,sizeof(int)*N);
    for(int t=0;t<strength;t++){
        int j=rndint(N);
        a[j]=-a[j];
    }
}

int main(int argc,char**argv){
    double tlimit = (argc>1)?atof(argv[1]):10.0;
    rs = (argc>2)?strtoull(argv[2],0,10):88172645463325252ULL;
    if(rs==0) rs=12345;
    const char *out = (argc>3)?argv[3]:"best.txt";
    int mode = (argc>4)?atoi(argv[4]):0;   /* 0=tabu, 1=sa */
    int seedfile = (argc>5)?1:0;

    if(seedfile){
        FILE *f=fopen(argv[5],"r");
        if(f){
            int i=0,c;
            while((c=fgetc(f))!=EOF && i<N){
                if(c=='+') a[i++]=1;
                else if(c=='-') a[i++]=-1;
            }
            fclose(f);
            if(i<N) seedfile=0;
        } else seedfile=0;
    }
    if(!seedfile) randomInit();
    recompute();
    gbestE=E; memcpy(bestA,a,sizeof(int)*N);
    saveBest(out);

    double t0=now();
    long long iter=0;
    int stall = 20000;
    if(mode==0){
        int tabu[N];
        memset(tabu,0,sizeof(tabu));
        long long lastImp=0;
        int tenureLo=6, tenureHi=16;
        while(1){
            if((iter & 511)==0 && now()-t0 > tlimit) break;
            int bj=-1,bd=INT_MAX;
            for(int j=0;j<N;j++){
                int d=deltaE(j);
                if(tabu[j]>iter && E+d>=gbestE) continue;
                if(d<bd){bd=d;bj=j;}
            }
            if(bj<0){ /* everything tabu: pick best ignoring tabu */
                for(int j=0;j<N;j++){int d=deltaE(j); if(d<bd){bd=d;bj=j;}}
            }
            applyFlip(bj);
            E+=bd;
            tabu[bj] = (int)(iter + tenureLo + (int)(xr()%((unsigned)(tenureHi-tenureLo+1))));
            iter++;
            if(E<gbestE){
                gbestE=E; memcpy(bestA,a,sizeof(int)*N); saveBest(out);
                lastImp=iter;
            }
            if(iter-lastImp > stall){
                /* restart: half random, half perturb global best */
                if(xr()&1){
                    perturbFrom(bestA, 10+(int)(xr()%30));
                } else {
                    randomInit();
                }
                recompute();
                memset(tabu,0,sizeof(tabu));
                lastImp=iter;
                stall = 20000 + (int)(xr()%40000);
                tenureLo = 4 + (int)(xr()%8);
                tenureHi = tenureLo + 6 + (int)(xr()%14);
            }
        }
    } else {
        /* simulated annealing, random single flips */
        double T = 6.0, Tf = 0.30;
        long long perRun = 4000000LL;
        while(1){
            if(now()-t0 > tlimit) break;
            randomInit(); recompute();
            int runBest=E;
            long long steps = perRun;
            double alpha = pow(Tf/T, 1.0/(double)steps);
            double temp = T;
            for(long long s=0;s<steps;s++){
                if((s&1023)==0 && now()-t0>tlimit) break;
                int j=rndint(N);
                int d=deltaE(j);
                if(d<=0 || rnd01() < exp(-(double)d/temp)){
                    applyFlip(j); E+=d;
                    if(E<gbestE){ gbestE=E; memcpy(bestA,a,sizeof(int)*N); saveBest(out);}
                }
                temp*=alpha;
            }
            (void)runBest;
        }
    }
    memcpy(a,bestA,sizeof(int)*N);
    recompute();
    saveBest(out);
    fprintf(stderr,"best E=%d  iters=%lld  time=%.2f  score=%lld\n",gbestE,iter,now()-t0,(long long)(15842000000LL/gbestE));
    return 0;
}
